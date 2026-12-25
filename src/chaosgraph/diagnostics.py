"""Diagnósticos de caos: expoente de Lyapunov e séries substitutas.

O expoente é estimado pelo método de Rosenstein sobre a série incorporada por
atraso: cada ponto é pareado com seu vizinho mais próximo fora de uma janela
temporal, a divergência média em logaritmo é acompanhada passo a passo e uma
reta é ajustada na região em que essa média fica entre 25% e 75% do caminho
entre o nível inicial e o patamar. As séries substitutas — embaralhada e de
fase aleatória (IAAFT) — servem de referência para julgar se um padrão medido
ultrapassa o que a aleatoriedade produz.
"""

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from chaosgraph.embedding import delay_embed, validate_series
from chaosgraph.errors import AnalysisError, InputError

MAX_STEPS_LIMIT = 2000
PAIR_CAP = 6_000
GROWTH_LIMIT = 2.0
MIN_FIT_POINTS = 5
MIN_FIT_R2 = 0.98


def _positive_int(value, name, label) -> int:
    if isinstance(value, bool) or int(value) != value or int(value) <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro positivo; recebeu {value!r}.")
    return int(value)


def _nonnegative_int(value, name, label) -> int:
    if isinstance(value, bool) or int(value) != value or int(value) < 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro não negativo; recebeu {value!r}.")
    return int(value)


def _positive_float(value, name, label) -> float:
    try:
        value = float(value)
    except (TypeError, ValueError) as error:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.") from error
    if not np.isfinite(value) or value <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.")
    return value


def _positive_int_tuple(values, name, label) -> tuple[int, ...]:
    try:
        items = tuple(values)
    except TypeError as error:
        raise InputError(
            f"O parâmetro {name} ({label}) deve ser uma sequência de inteiros positivos; recebeu {values!r}."
        ) from error
    if not items:
        raise InputError(f"O parâmetro {name} ({label}) não pode ser vazio.")
    return tuple(_positive_int(item, name, label) for item in items)


@dataclass(frozen=True)
class LyapunovEstimate:
    """Resultado da estimativa do expoente de Lyapunov pelo método de Rosenstein.

    ``exponent`` é a inclinação da reta ajustada dividida por ``dt`` (por unidade
    de tempo); ``r2`` é o coeficiente de determinação do ajuste, sem valor quando
    não há reta ajustada; ``fit_range`` dá o primeiro e o último passo da região
    de ajuste; ``mean_log_divergence`` guarda a média do logaritmo da divergência
    em cada passo ``k = 1, ..., max_steps``.
    """

    exponent: float
    r2: float | None
    status: str
    reliable: bool
    fit_range: tuple[int, int] | None
    mean_log_divergence: np.ndarray


def _mean_log_divergence(emb: np.ndarray, window: int, max_steps: int) -> np.ndarray:
    """Média do logaritmo da divergência entre pares de vizinhos em cada passo."""
    n_vectors = emb.shape[0]
    last_start = n_vectors - max_steps
    stride = max(1, last_start // PAIR_CAP)
    starts = np.arange(0, last_start, stride)
    tree = cKDTree(emb)
    _, neighbours = tree.query(emb[starts], k=2 * window + 2, workers=-1)
    outside = np.abs(neighbours - starts[:, None]) > window
    found = outside.any(axis=1)
    nearest = neighbours[np.arange(starts.size), np.argmax(outside, axis=1)]
    keep = found & (nearest < last_start)
    starts, nearest = starts[keep], nearest[keep]
    if starts.size == 0:
        raise InputError(
            "Nenhum par de vizinhos pôde ser acompanhado nessa janela temporal; "
            "informe uma janela menor ou uma série mais longa."
        )
    curve = np.empty(max_steps)
    for k in range(1, max_steps + 1):
        gap = emb[starts + k] - emb[nearest + k]
        curve[k - 1] = np.mean(np.log(np.linalg.norm(gap, axis=1)))
    if not np.all(np.isfinite(curve)):
        raise InputError(
            "A série tem valores repetidos que zeram a divergência entre pares; o expoente não está definido."
        )
    return curve


def lyapunov_exponent(series, dt=1.0, delay=1, dim=1, max_steps=None, window=None) -> LyapunovEstimate:
    """Estima o maior expoente de Lyapunov pelo método de Rosenstein.

    A série é incorporada por atraso e cada ponto é pareado com seu vizinho mais
    próximo fora de uma janela temporal de ``(dim - 1) * delay`` amostras. A
    divergência média em logaritmo cresce enquanto os pares se separam e satura
    no tamanho do atrator. A curva cobre os passos ``k = 1, ..., max_steps``: a
    separação inicial do vizinho mais próxima (k = 0) é um mínimo por construção
    e não faz parte da tendência de divergência. O nível inicial ``y0`` é o
    primeiro ponto da curva e o patamar é a mediana dos últimos 20% dos passos;
    a reta é ajustada nos passos em que a média fica entre 25% e 75% do caminho
    entre os dois.

    O resultado é sinalizado como não confiável quando o crescimento total é
    menor que 2 nats (``"sem crescimento"``), quando a região de ajuste tem
    menos de 5 pontos (``"região curta"``) ou quando o ajuste tem R² abaixo de
    0.98 (``"não linear"``). Sem região de ajuste, não há reta e o expoente
    reportado é 0.0.
    """
    values = validate_series(series)
    dt = _positive_float(dt, "dt", "intervalo de amostragem")
    delay = _positive_int(delay, "delay", "atraso")
    dim = _positive_int(dim, "dim", "dimensão de imersão")
    emb = delay_embed(values, delay, dim)
    n_vectors = emb.shape[0]
    if window is None:
        window = (dim - 1) * delay
    else:
        window = _nonnegative_int(window, "window", "janela temporal")
    if n_vectors <= 2 * window + 1:
        raise InputError(
            f"A janela temporal ({window}) não deixa vizinhos possíveis em uma série incorporada com "
            f"{n_vectors} vetores; informe uma janela menor ou uma série mais longa."
        )
    if max_steps is None:
        max_steps = max(1, min(n_vectors // 10, MAX_STEPS_LIMIT))
    else:
        max_steps = _positive_int(max_steps, "max_steps", "número de passos")
    if max_steps > n_vectors - 2:
        raise InputError(
            f"O parâmetro max_steps ({max_steps}) excede a série incorporada: são {n_vectors} vetores e o "
            f"acompanhamento exige pelo menos 2; use no máximo {n_vectors - 2}."
        )
    curve = _mean_log_divergence(emb, window, max_steps)
    y0 = float(curve[0])
    plateau = float(np.median(curve[-max(1, max_steps // 5) :]))
    growth = plateau - y0
    low, high = y0 + 0.25 * growth, y0 + 0.75 * growth
    in_band = (curve >= low) & (curve <= high)
    fit_steps = np.nonzero(in_band)[0] + 1
    exponent = 0.0
    r2 = None
    fit_range = None
    if fit_steps.size >= 2:
        fit_values = curve[in_band]
        slope, intercept = np.polyfit(fit_steps, fit_values, 1)
        residual = fit_values - (slope * fit_steps + intercept)
        ss_res = float(np.sum(residual**2))
        ss_tot = float(np.sum((fit_values - np.mean(fit_values)) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
        fit_range = (int(fit_steps[0]), int(fit_steps[-1]))
        exponent = float(slope) / dt
    if growth < GROWTH_LIMIT:
        status = "sem crescimento"
    elif fit_steps.size < MIN_FIT_POINTS:
        status = "região curta"
    elif r2 < MIN_FIT_R2:
        status = "não linear"
    else:
        status = "ok"
    return LyapunovEstimate(
        exponent=exponent,
        r2=r2,
        status=status,
        reliable=status == "ok",
        fit_range=fit_range,
        mean_log_divergence=curve,
    )


@dataclass(frozen=True)
class StabilityReport:
    """Dispersão do expoente de Lyapunov sobre uma grade de atrasos e dimensões.

    ``values[a, b]`` é o expoente estimado para ``delays[a]`` e ``dims[b]``;
    ``relative_spread`` é máximo menos mínimo dividido pela média.
    """

    values: np.ndarray
    delays: tuple[int, ...]
    dims: tuple[int, ...]
    minimum: float
    maximum: float
    mean: float
    relative_spread: float
    stable: bool


def lyapunov_stability(series, dt, delays, dims, limit=0.2) -> StabilityReport:
    """Reavalia o expoente em cada par (atraso, dimensão) e mede a dispersão.

    O expoente é considerado estável quando a dispersão relativa — máximo menos
    mínimo dividido pela média — fica abaixo do ``limit``.
    """
    values = validate_series(series)
    dt = _positive_float(dt, "dt", "intervalo de amostragem")
    delays = _positive_int_tuple(delays, "delays", "atrasos")
    dims = _positive_int_tuple(dims, "dims", "dimensões de imersão")
    limit = _positive_float(limit, "limit", "limiar de estabilidade")
    table = np.array(
        [[lyapunov_exponent(values, dt=dt, delay=delay, dim=dim).exponent for dim in dims] for delay in delays]
    )
    minimum = float(table.min())
    maximum = float(table.max())
    mean = float(table.mean())
    if mean == 0.0:
        raise AnalysisError("A média dos expoentes é zero; a dispersão relativa não está definida.")
    relative_spread = (maximum - minimum) / mean
    return StabilityReport(
        values=table,
        delays=delays,
        dims=dims,
        minimum=minimum,
        maximum=maximum,
        mean=mean,
        relative_spread=relative_spread,
        stable=relative_spread < limit,
    )


def shuffled_surrogate(series, seed=0) -> np.ndarray:
    """Substituta embaralhada: permutação aleatória dos valores da série."""
    values = validate_series(series)
    seed = _nonnegative_int(seed, "seed", "semente")
    rng = np.random.default_rng(seed)
    return values[rng.permutation(values.size)]


def phase_surrogate(series, seed=0, n_iter=100) -> np.ndarray:
    """Substituta de fase aleatória pelo método IAAFT.

    A série embaralhada é alternadamente ajustada ao espectro de potência da
    série original (mantendo as fases correntes) e à sua distribuição de
    amplitudes (mantendo a ordem dos ranks); a última operação é sempre o
    ajuste de amplitudes, então os valores ordenados são idênticos aos da série
    original.
    """
    values = validate_series(series)
    seed = _nonnegative_int(seed, "seed", "semente")
    n_iter = _positive_int(n_iter, "n_iter", "número de iterações")
    rng = np.random.default_rng(seed)
    surrogate = values[rng.permutation(values.size)]
    target = np.abs(np.fft.rfft(values))
    ordered = np.sort(values)
    for _ in range(n_iter):
        phase = np.exp(1j * np.angle(np.fft.rfft(surrogate)))
        surrogate = np.fft.irfft(target * phase, n=values.size)
        ranks = np.argsort(surrogate, kind="stable")
        adjusted = np.empty_like(surrogate)
        adjusted[ranks] = ordered
        surrogate = adjusted
    return surrogate


@dataclass(frozen=True)
class Significance:
    """Significância de uma estatística contra séries substitutas."""

    z_score: float
    p_value: float


def surrogate_significance(statistic, series, kind="phase", n_surrogates=199, seed=0) -> Significance:
    """Compara a estatística da série com a das substitutas de um tipo escolhido.

    O escore padrão é o valor observado menos a média das substitutas dividido
    pelo desvio padrão; o valor p unilateral é (1 + número de substitutas com
    estatística maior ou igual à observada) / (M + 1).
    """
    if not callable(statistic):
        raise InputError(f"O parâmetro statistic (estatística) deve ser chamável; recebeu {statistic!r}.")
    values = validate_series(series)
    if kind not in ("phase", "shuffled"):
        raise InputError(f"O tipo de substituta {kind!r} não existe; use \"phase\" ou \"shuffled\".")
    n_surrogates = _positive_int(n_surrogates, "n_surrogates", "número de substitutas")
    seed = _nonnegative_int(seed, "seed", "semente")
    generator = phase_surrogate if kind == "phase" else shuffled_surrogate
    rng = np.random.default_rng(seed)
    observed = float(statistic(values))
    sample = np.empty(n_surrogates)
    for i in range(n_surrogates):
        surrogate = generator(values, seed=int(rng.integers(0, 2**63 - 1)))
        sample[i] = statistic(surrogate)
    mean = float(sample.mean())
    std = float(sample.std())
    if std == 0.0:
        raise AnalysisError("O desvio padrão das substitutas é zero; o escore padrão não está definido.")
    p_value = (1.0 + float(np.count_nonzero(sample >= observed))) / (n_surrogates + 1)
    return Significance(z_score=(observed - mean) / std, p_value=p_value)
