"""Varredura de parâmetro e veredito de precursor de mudança de regime.

Para cada ponto de uma grade do parâmetro de controle de um sistema de
referência (ρ do Lorenz, a do Hénon, r do logístico) gera-se uma série e
calculam-se indicadores clássicos e de visibilidade. Dada uma transição
informada, cada indicador é classificado como precursor (afastou-se da linha de
base em pontos consecutivos bem antes da transição), simultâneo (só uma posição
antes), ausente (não estava afastado imediatamente antes) ou indisponível (sem
escala na linha de base). O veredito é descritivo: o lead e a curva são
reportados, não há p-valor.
"""

import math
from dataclasses import dataclass
from typing import Mapping

import numpy as np

from chaosgraph.embedding import delay_embed
from chaosgraph.errors import AnalysisError, InputError
from chaosgraph.network import build_network, partition_grid, spectrum
from chaosgraph.systems import henon, logistic, lorenz
from chaosgraph.visibility import irreversibility, motif_excess, motif_profile

SYSTEMS = {
    "lorenz": ("rho", lorenz),
    "henon": ("a", henon),
    "logistic": ("r", logistic),
}

DEFAULT_TRANSIENT = {"lorenz": 100.0, "henon": 1000.0, "logistic": 0.0}

INDICATORS = (
    "variance",
    "autocorrelation_lag1",
    "motif_entropy",
    "motif_excess",
    "irreversibility",
    "spectral_gap",
)

FAMILIES = {
    "visibility": ("motif_entropy", "motif_excess", "irreversibility", "spectral_gap"),
    "classical": ("variance", "autocorrelation_lag1"),
}

_STRENGTH = {"ausente": 1, "simultâneo": 2, "precursor": 3}


def _positive_int(value, name, label) -> int:
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or int(value) <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro positivo; recebeu {value!r}.")
    return int(value)


def _finite_float(value, name, label) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError) as error:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número finito; recebeu {value!r}.") from error
    if not math.isfinite(number):
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número finito; recebeu {value!r}.")
    return number


def _validated_initial(initial):
    if initial is None:
        return None
    message = f"O parâmetro initial (condição inicial do Lorenz) deve conter três números finitos; recebeu {initial!r}."
    try:
        values = np.asarray(initial, dtype=float)
    except (TypeError, ValueError) as error:
        raise InputError(message) from error
    if values.shape != (3,) or not np.all(np.isfinite(values)):
        raise InputError(message)
    return (float(values[0]), float(values[1]), float(values[2]))


@dataclass(frozen=True)
class Sweep:
    """Família de séries de um sistema de referência indexada pelo parâmetro."""

    system: str
    parameter: str
    grid: np.ndarray
    series: list
    length: int
    dt: float
    transient: float
    seed: int | None
    initial: tuple[float, float, float] | None


@dataclass(frozen=True)
class Verdict:
    """Classificação de um indicador quanto à antecipação da transição."""

    verdict: str
    lead_steps: int | None
    baseline_median: float | None
    baseline_scale: float | None
    threshold: float | None


def generate_sweep(
    system: str,
    start: float,
    stop: float,
    steps: int,
    *,
    length: int = 5000,
    dt: float = 0.01,
    transient: float | None = None,
    seed: int | None = 0,
    initial=None,
) -> Sweep:
    """Gera a grade uniforme do parâmetro de controle e uma série por ponto."""
    if system not in SYSTEMS:
        raise InputError(f"O sistema deve ser um de {sorted(SYSTEMS)}; recebeu {system!r}.")
    if isinstance(steps, bool) or not isinstance(steps, (int, np.integer)) or int(steps) < 2:
        raise InputError(f"O parâmetro steps (número de pontos) deve ser um inteiro maior ou igual a 2; recebeu {steps!r}.")
    start = _finite_float(start, "from", "extremo inicial da grade")
    stop = _finite_float(stop, "to", "extremo final da grade")
    if not start < stop:
        raise InputError(f"O extremo inicial (from) deve ser menor que o final (to); recebeu from={start!r} e to={stop!r}.")
    if initial is not None and system != "lorenz":
        raise InputError(f"O parâmetro initial (condição inicial) só se aplica ao sistema de Lorenz; recebeu system={system!r}.")
    initial = _validated_initial(initial)
    length = _positive_int(length, "length", "comprimento da série")
    dt = _finite_float(dt, "dt", "intervalo de amostragem")
    effective_transient = DEFAULT_TRANSIENT[system] if transient is None else transient

    grid = np.linspace(start, stop, int(steps))
    parameter, generator = SYSTEMS[system]
    series = []
    for value in grid:
        if system == "lorenz":
            generated = generator(length, dt=dt, seed=seed, transient=effective_transient, rho=float(value), initial=initial)
            series.append(np.asarray(generated[:, 0], dtype=float))
        elif system == "henon":
            generated = generator(length, a=float(value), seed=seed, transient=effective_transient)
            series.append(np.asarray(generated[:, 0], dtype=float))
        else:
            generated = generator(length, r=float(value), seed=seed, transient=effective_transient)
            series.append(np.asarray(generated, dtype=float))
    return Sweep(
        system=system,
        parameter=parameter,
        grid=grid,
        series=series,
        length=length,
        dt=dt,
        transient=float(effective_transient),
        seed=seed,
        initial=initial,
    )


def point_indicators(
    series,
    *,
    delay: int = 1,
    dim: int = 2,
    divisions: int = 10,
    lag: int | None = None,
    surrogates: int = 19,
    surrogate_seed: int | None = 0,
) -> dict[str, float | None]:
    """Indicadores clássicos e de visibilidade de uma série escalar.

    Indicadores indefinidos (série constante ou curta, autocorrelação com
    variância nula, ausência de autovalor real em (0, 1)) são devolvidos como
    ``None``, sem interromper o cálculo dos demais.
    """
    delay = _positive_int(delay, "delay", "atraso")
    dim = _positive_int(dim, "dim", "dimensão de imersão")
    divisions = _positive_int(divisions, "divisions", "divisões por eixo")
    effective_lag = delay if lag is None else _positive_int(lag, "lag", "defasagem")
    surrogates = _positive_int(surrogates, "surrogates", "número de permutações")
    values = np.asarray(series, dtype=float).reshape(-1)
    if values.size == 0:
        raise InputError("A série está vazia.")
    if not np.all(np.isfinite(values)):
        raise InputError("A série contém valores não finitos.")

    result: dict[str, float | None] = {name: None for name in INDICATORS}
    result["variance"] = float(np.var(values))

    if values.size >= 2:
        previous, following = values[:-1], values[1:]
        if np.ptp(previous) > 0 and np.ptp(following) > 0:
            result["autocorrelation_lag1"] = float(np.corrcoef(previous, following)[0, 1])

    varying = np.ptp(values) > 0
    if values.size >= 4 and varying:
        profile = motif_profile(values, kind="hvg")
        result["motif_entropy"] = float(-sum(p * math.log(p) for p in profile.values() if p > 0))
        result["motif_excess"] = float(motif_excess(values, kind="hvg", n_surrogates=surrogates, seed=surrogate_seed))
    if values.size >= 2 and varying:
        result["irreversibility"] = float(irreversibility(values))

    try:
        points = delay_embed(values, delay=delay, dim=dim)
        network = build_network(partition_grid(points, divisions=divisions), lag=effective_lag, dt=1.0)
        modes = spectrum(network)
        if modes.slow_values.size > 0:
            result["spectral_gap"] = float(1.0 - modes.slow_values[0])
    except (InputError, AnalysisError):
        pass
    return result


def precursor_verdict(values, transition_index: int, *, z: float = 3.0, min_lead: int = 2) -> Verdict:
    """Classifica uma série de indicador quanto a se afastar antes da transição.

    A linha de base são os primeiros ``B = max(3, ⌊j/2⌋)`` pontos; marcam-se
    como desviados os pontos com ``|v − mediana| > z·s``, com
    ``s = max(1.4826·MAD, desvio padrão)``; o lead é o número de pontos
    desviados consecutivos imediatamente antes do índice ``j`` da transição.
    """
    if isinstance(transition_index, bool) or not isinstance(transition_index, (int, np.integer)):
        raise InputError(f"O índice da transição deve ser um inteiro; recebeu {transition_index!r}.")
    j = int(transition_index)
    z = _finite_float(z, "z", "limiar em múltiplos da escala")
    if z <= 0:
        raise InputError(f"O parâmetro z (limiar em múltiplos da escala) deve ser positivo; recebeu {z!r}.")
    min_lead = _positive_int(min_lead, "min_lead", "lead mínimo")

    array = np.array([np.nan if value is None else float(value) for value in values], dtype=float)
    if j < 0 or j > array.size:
        raise InputError(f"O índice da transição ({j}) está fora da série de {array.size} pontos.")
    baseline_points = max(3, j // 2)
    if baseline_points >= j:
        raise InputError(
            f"Faltam pontos para a linha de base: a transição está no índice {j} e a linha de base exige "
            f"{baseline_points} pontos antes dela."
        )
    baseline = array[:baseline_points]
    if not np.all(np.isfinite(baseline)):
        return Verdict("indisponível", None, None, None, None)
    median = float(np.median(baseline))
    mad = float(np.median(np.abs(baseline - median)))
    scale = max(1.4826 * mad, float(np.std(baseline)))
    if not np.isfinite(scale) or scale <= 0:
        return Verdict("indisponível", None, median, None, None)
    threshold = z * scale
    lead = 0
    position = j - 1
    while position >= 0 and np.isfinite(array[position]) and abs(array[position] - median) > threshold:
        lead += 1
        position -= 1
    if lead >= min_lead:
        verdict = "precursor"
    elif lead >= 1:
        verdict = "simultâneo"
    else:
        verdict = "ausente"
    return Verdict(verdict, lead, median, scale, threshold)


def summarize_families(verdicts: Mapping[str, str]) -> dict[str, str]:
    """Resume os vereditos por família (visibilidade e clássica).

    O veredito da família é o mais forte entre seus indicadores disponíveis, na
    ordem precursor > simultâneo > ausente; sem nenhum disponível, é
    ``indisponível``.
    """
    summary = {}
    for family, names in FAMILIES.items():
        available = [verdicts[name] for name in names if verdicts.get(name) in _STRENGTH]
        if not available:
            summary[family] = "indisponível"
        else:
            summary[family] = max(available, key=lambda verdict: _STRENGTH[verdict])
    return summary


def run_sweep(
    system: str,
    start: float,
    stop: float,
    steps: int,
    *,
    length: int = 5000,
    dt: float = 0.01,
    transient: float | None = None,
    seed: int | None = 0,
    initial=None,
    transition: float | None = None,
    z: float = 3.0,
    min_lead: int = 2,
    delay: int = 1,
    dim: int = 2,
    divisions: int = 10,
    lag: int | None = None,
    surrogates: int = 19,
    surrogate_seed: int | None = None,
) -> dict:
    """Executa a varredura completa e devolve o dicionário de resultados."""
    sweep = generate_sweep(
        system,
        start,
        stop,
        steps,
        length=length,
        dt=dt,
        transient=transient,
        seed=seed,
        initial=initial,
    )
    effective_lag = delay if lag is None else lag
    shuffle_seed = seed if surrogate_seed is None else surrogate_seed
    indicators: dict[str, list] = {name: [] for name in INDICATORS}
    for series in sweep.series:
        values = point_indicators(
            series,
            delay=delay,
            dim=dim,
            divisions=divisions,
            lag=lag,
            surrogates=surrogates,
            surrogate_seed=shuffle_seed,
        )
        for name in INDICATORS:
            indicators[name].append(values[name])

    results = {
        "sweep": {
            "system": sweep.system,
            "parameter": sweep.parameter,
            "from": float(sweep.grid[0]),
            "to": float(sweep.grid[-1]),
            "steps": int(sweep.grid.size),
            "grid": [float(value) for value in sweep.grid],
            "length": sweep.length,
            "dt": sweep.dt,
            "transient": sweep.transient,
            "seed": sweep.seed,
            "initial": None if sweep.initial is None else [float(item) for item in sweep.initial],
            "indicator_settings": {
                "delay": delay,
                "dim": dim,
                "divisions": divisions,
                "lag": effective_lag,
                "surrogates": surrogates,
                "surrogate_seed": shuffle_seed,
            },
        },
        "indicators": indicators,
        "transition": None,
        "verdicts": None,
        "summary": None,
    }
    if transition is not None:
        transition_value = _finite_float(transition, "transition", "valor da transição")
        index = int(np.searchsorted(sweep.grid, transition_value, side="left"))
        if index >= sweep.grid.size:
            raise InputError(
                f"O valor de transição {transition_value!r} está fora da grade: o maior parâmetro é {float(sweep.grid[-1])!r}."
            )
        results["transition"] = {
            "value": transition_value,
            "index": index,
            "grid_value": float(sweep.grid[index]),
        }
        verdicts = {}
        for name in INDICATORS:
            verdict = precursor_verdict(indicators[name], index, z=z, min_lead=min_lead)
            verdicts[name] = {
                "verdict": verdict.verdict,
                "lead_steps": verdict.lead_steps,
                "baseline_median": verdict.baseline_median,
                "baseline_scale": verdict.baseline_scale,
                "threshold": verdict.threshold,
            }
        results["verdicts"] = verdicts
        results["summary"] = summarize_families({name: item["verdict"] for name, item in verdicts.items()})
    return results
