"""Estudo da lei de ação entre a taxa reativa e o caminho mais provável.

Para um par de conjuntos A e B de uma rede de transição, mede-se a ação S* (o
custo do caminho mais provável, soma de ``-ln P_ij``), o fluxo reativo da TPT,
a taxa normalizada ``k = fluxo / pi(A)`` e a lacuna ``g = ln k + S*``. A lei
testada é ``ln k = -S* + b`` (inclinação 1 e prefator estável), que corresponde
a ``k ~ exp(-S*)``. O veredito é uma triagem descritiva pré-registrada
(compatível, refutada ou inconclusiva), não um teste de hipótese formal.
"""

import heapq
import math
from dataclasses import dataclass

import numpy as np

from chaosgraph.embedding import delay_embed
from chaosgraph.errors import AnalysisError, InputError
from chaosgraph.network import TransitionNetwork, build_network, partition_grid
from chaosgraph.paths import _endpoint_sets, most_probable_path
from chaosgraph.systems import henon, logistic, lorenz
from chaosgraph.tpt import reactive_flux
from chaosgraph.validation import chapman_kolmogorov

SYSTEMS = ("lorenz", "henon", "logistic")
FAMILIES = ("targets", "neighborhoods", "resolutions")
DEFAULT_TRANSIENT = {"lorenz": 100.0, "henon": 1000.0, "logistic": 0.0}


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


def load_points(system: str, *, length: int = 20000, dt: float = 0.01, transient=None, seed: int | None = 0, delay: int = 1, dim: int = 2) -> np.ndarray:
    """Pontos no espaço de estados: trajetória bruta (Lorenz, Hénon) ou incorporação do logístico."""
    if system not in SYSTEMS:
        raise InputError(f"O sistema deve ser um de {sorted(SYSTEMS)}; recebeu {system!r}.")
    length = _positive_int(length, "length", "comprimento")
    dt = _finite_float(dt, "dt", "intervalo de amostragem")
    if dt <= 0:
        raise InputError(f"O parâmetro dt (intervalo de amostragem) deve ser positivo; recebeu {dt!r}.")
    delay = _positive_int(delay, "delay", "atraso")
    dim = _positive_int(dim, "dim", "dimensão de imersão")
    effective = DEFAULT_TRANSIENT[system] if transient is None else transient
    if system == "lorenz":
        points = lorenz(length, dt=dt, seed=seed, transient=effective)
    elif system == "henon":
        points = henon(length, seed=seed, transient=effective)
    else:
        points = delay_embed(logistic(length, seed=seed, transient=effective), delay=delay, dim=dim)
    return np.asarray(points, dtype=float)


def build_study_network(
    system: str,
    *,
    length: int = 20000,
    dt: float = 0.01,
    transient=None,
    seed: int | None = 0,
    divisions: int = 20,
    lag: int = 1,
    delay: int = 1,
    dim: int = 2,
    order: int = 1,
) -> TransitionNetwork:
    """Rede de transição do sistema de referência sobre a partição em grade."""
    order = _positive_int(order, "order", "ordem da rede")
    points = load_points(system, length=length, dt=dt, transient=transient, seed=seed, delay=delay, dim=dim)
    partition = partition_grid(points, divisions=divisions)
    return build_network(partition, lag=lag, order=order, dt=dt)


def nearest_states(network: TransitionNetwork, anchor, k: int) -> list[int]:
    """Os ``k`` estados cujos centróides estão mais próximos da ancoragem."""
    k = _positive_int(k, "k", "número de estados")
    if k > network.n_states:
        raise InputError(
            f"O parâmetro k (número de estados) não pode exceder o número de estados da rede "
            f"({network.n_states}); recebeu {k}."
        )
    dimension = network.centroids.shape[1]
    try:
        coordinates = np.asarray(anchor, dtype=float)
    except (TypeError, ValueError) as error:
        raise InputError(f"O parâmetro anchor (ancoragem) deve conter {dimension} coordenadas numéricas.") from error
    if coordinates.ndim != 1 or coordinates.size != dimension or not np.all(np.isfinite(coordinates)):
        raise InputError(
            f"O parâmetro anchor (ancoragem) deve conter {dimension} coordenadas numéricas; recebeu {anchor!r}."
        )
    distances = np.linalg.norm(network.centroids - coordinates, axis=1)
    order = np.argsort(distances, kind="stable")
    return [int(index) for index in order[:k]]


@dataclass(frozen=True)
class PairMetrics:
    """Ação, fluxo reativo e taxa normalizada de um par (A, B)."""

    sources: tuple[int, ...]
    targets: tuple[int, ...]
    action: float | None
    steps: int | None
    rate: float | None
    normalized_rate: float | None
    gap: float | None
    valid: bool
    reason: str | None = None
    quasipotential_barrier: float | None = None
    dirichlet_energy: float | None = None


def quasipotential_barrier(network: TransitionNetwork, sources, targets) -> float | None:
    """Barreira de quase-potencial: minimax de V = -ln(pi) ao longo dos caminhos A -> B.

    O potencial por estado é minus o logaritmo da probabilidade estacionária;
    estados com pi nulo são evitados. A barreira é o menor, entre os caminhos
    direcionados (arestas com P > 0), do máximo de V ao longo do caminho, menos
    o menor V em A. Sem caminho alcançável, devolve None.
    """
    A, B = _endpoint_sets(network.n_states, sources, targets)
    stationary = network.stationary
    safe = np.where(stationary > 0.0, stationary, 1.0)
    potential = np.where(stationary > 0.0, -np.log(safe), np.inf)
    reference = float(np.min(potential[A]))
    if not math.isfinite(reference):
        return None
    adjacency = [[] for _ in range(network.n_states)]
    coo = network.transition.tocoo()
    for row, column in zip(coo.row, coo.col):
        if row != column:
            adjacency[int(row)].append(int(column))
    best = {int(state): float(potential[int(state)]) for state in A if math.isfinite(float(potential[int(state)]))}
    heap = [(cost, state) for state, cost in best.items()]
    heapq.heapify(heap)
    while heap:
        cost, node = heapq.heappop(heap)
        if cost > best.get(node, math.inf):
            continue
        for nxt in adjacency[node]:
            height = float(potential[nxt])
            if not math.isfinite(height):
                continue
            candidate = max(cost, height)
            if candidate < best.get(nxt, math.inf):
                best[nxt] = candidate
                heapq.heappush(heap, (candidate, nxt))
    reachable = [best[int(state)] for state in B if int(state) in best]
    if not reachable:
        return None
    return float(min(reachable) - reference)


def dirichlet_energy(network: TransitionNetwork, committor) -> float:
    """Energia de Dirichlet 1/2 sum pi_i P_ij (q_i - q_j)^2 sobre as arestas nao nulas."""
    values = np.asarray(committor, dtype=float)
    coo = network.transition.tocoo()
    difference = values[coo.row] - values[coo.col]
    return 0.5 * float(np.sum(network.stationary[coo.row] * coo.data * difference * difference))


def _markov_record(network: TransitionNetwork, max_multiple: int, tolerance: float) -> dict:
    """Registro do teste de Chapman-Kolmogorov; série curta vira veredito indisponível."""
    try:
        result = chapman_kolmogorov(network, max_multiple=max_multiple, tolerance=tolerance)
    except InputError as error:
        return {"verdict": "indisponível", "errors": None, "lags": [], "reason": str(error)}
    return {
        "verdict": result.verdict,
        "errors": [float(value) for value in result.errors],
        "lags": [int(value) for value in result.lags],
        "total_variation": float(result.total_variation),
        "tolerance": float(tolerance),
        "first_failed_lag": result.first_failed_lag,
    }


def pair_metrics(network: TransitionNetwork, sources, targets) -> PairMetrics:
    """Métricas do par (A, B); entradas inválidas e degenerescências viram par inválido."""
    try:
        source_ids = tuple(int(item) for item in sources)
        target_ids = tuple(int(item) for item in targets)
    except (TypeError, ValueError) as error:
        raise InputError("Os conjuntos de origem e destino devem conter identificadores inteiros.") from error

    def invalid(reason: str) -> PairMetrics:
        return PairMetrics(source_ids, target_ids, None, None, None, None, None, False, reason)

    try:
        path = most_probable_path(network, source_ids, target_ids)
    except (InputError, AnalysisError) as error:
        return invalid(str(error))
    try:
        flux = reactive_flux(network, source_ids, target_ids)
    except (InputError, AnalysisError) as error:
        return invalid(str(error))
    if not math.isfinite(flux.rate) or flux.rate <= 0.0:
        return invalid("Fluxo reativo nulo ou não finito entre os conjuntos.")
    stationary_mass = float(np.sum(network.stationary[list(source_ids)]))
    if stationary_mass <= 0.0:
        return invalid("Probabilidade estacionária nula no conjunto de origem A.")
    normalized = float(flux.rate / stationary_mass)
    gap = math.log(normalized) + float(path.cost)
    barrier = quasipotential_barrier(network, source_ids, target_ids)
    energy = dirichlet_energy(network, flux.forward_committor)
    return PairMetrics(
        sources=source_ids,
        targets=target_ids,
        action=float(path.cost),
        steps=len(path.states) - 1,
        rate=float(flux.rate),
        normalized_rate=normalized,
        gap=float(gap),
        valid=True,
        reason=None,
        quasipotential_barrier=None if barrier is None else float(barrier),
        dirichlet_energy=float(energy),
    )


def targets_family(network: TransitionNetwork, source_state: int, n_targets: int, seed: int | None = 0):
    """Pares de fonte única com alvos amostrados sem reposição (determinístico pela semente)."""
    if isinstance(source_state, bool) or not isinstance(source_state, (int, np.integer)):
        raise InputError(f"O parâmetro source_state (estado de origem) deve ser um inteiro; recebeu {source_state!r}.")
    source_state = int(source_state)
    if not 0 <= source_state < network.n_states:
        raise InputError(
            f"O parâmetro source_state (estado de origem) deve estar entre 0 e {network.n_states - 1}; "
            f"recebeu {source_state}."
        )
    n_targets = _positive_int(n_targets, "n_targets", "número de alvos")
    candidates = [state for state in range(network.n_states) if state != source_state]
    if n_targets > len(candidates):
        raise InputError(
            f"O parâmetro n_targets (número de alvos) não pode exceder {len(candidates)} estados disponíveis; "
            f"recebeu {n_targets}."
        )
    rng = np.random.default_rng(seed)
    picked = rng.choice(len(candidates), size=n_targets, replace=False)
    chosen = sorted(candidates[int(index)] for index in picked)
    return [([source_state], [target]) for target in chosen]


def neighborhoods_family(network: TransitionNetwork, anchor_a, anchor_b, sizes):
    """Para cada tamanho k, os k estados mais próximos de cada ancoragem."""
    return [
        (nearest_states(network, anchor_a, k), nearest_states(network, anchor_b, k))
        for k in sizes
    ]


@dataclass(frozen=True)
class Regression:
    """Ajuste de ln k contra -S* e veredito do princípio de mínima ação."""

    n: int
    slope: float | None
    intercept: float | None
    slope_standard_error: float | None
    residual_rms: float | None
    r2: float | None
    verdict: str
    reason: str


def regress_pairs(metrics, value: str = "action") -> Regression:
    """Ajusta ln k = a·(-valor) + b e classifica o veredito."""
    valid = []
    for metric in metrics:
        magnitude = getattr(metric, value, None)
        if (
            metric.valid
            and magnitude is not None
            and metric.normalized_rate is not None
            and math.isfinite(magnitude)
            and metric.normalized_rate > 0.0
            and math.isfinite(metric.normalized_rate)
        ):
            valid.append(metric)
    n = len(valid)
    xs = np.array([-getattr(metric, value) for metric in valid], dtype=float)
    ys = np.array([math.log(metric.normalized_rate) for metric in valid], dtype=float)
    slope = intercept = slope_se = residual_rms = r2 = None
    if n >= 2:
        xbar, ybar = float(xs.mean()), float(ys.mean())
        sxx = float(np.sum((xs - xbar) ** 2))
        if sxx > 0.0:
            slope = float(np.sum((xs - xbar) * (ys - ybar)) / sxx)
            intercept = ybar - slope * xbar
            residuals = ys - (slope * xs + intercept)
            sse = float(np.sum(residuals ** 2))
            residual_rms = float(math.sqrt(sse / n))
            sst = float(np.sum((ys - ybar) ** 2))
            r2 = 1.0 - sse / sst if sst > 0.0 else None
            slope_se = math.sqrt(sse / (n - 2) / sxx) if n > 2 else None
    amplitude = float(xs.max() - xs.min()) if n >= 2 else 0.0
    if n < 5:
        return Regression(n, slope, intercept, slope_se, residual_rms, r2, "inconclusivo", "pares válidos insuficientes (mínimo 5)")
    if amplitude < 1.0:
        label = "S*" if value == "action" else "B"
        return Regression(n, slope, intercept, slope_se, residual_rms, r2, "inconclusivo", f"amplitude de {label} menor que 1")
    if (
        slope is not None
        and slope_se is not None
        and abs(1.0 - slope) <= 2.0 * slope_se + 1e-9
        and residual_rms is not None
        and residual_rms <= 0.5
    ):
        return Regression(
            n,
            slope,
            intercept,
            slope_se,
            residual_rms,
            r2,
            "compatível",
            "inclinação dentro de 2 erros-padrão de 1 e resíduo RMS <= 0,5",
        )
    reasons = []
    if slope is None or slope_se is None:
        reasons.append("ajuste indefinido")
    elif abs(1.0 - slope) > 2.0 * slope_se + 1e-9:
        reasons.append("inclinação fora de 2 erros-padrão de 1")
    if residual_rms is None or residual_rms > 0.5:
        reasons.append("resíduo RMS acima de 0,5")
    return Regression(n, slope, intercept, slope_se, residual_rms, r2, "refutada", "; ".join(reasons))


def _require_anchors(anchor_a, anchor_b, family: str):
    if anchor_a is None or anchor_b is None:
        raise InputError(f"A família {family} exige os parâmetros anchor_a e anchor_b (--anchor-a, --anchor-b).")


def run_action_study(
    system: str,
    family: str,
    *,
    length: int = 20000,
    dt: float = 0.01,
    transient=None,
    seed: int | None = 0,
    lag: int = 1,
    divisions: int = 20,
    delay: int = 1,
    dim: int = 2,
    order: int = 1,
    ck_multiples: int = 5,
    ck_tolerance: float = 1.5,
    source_state=None,
    targets: int = 40,
    anchor_a=None,
    anchor_b=None,
    sizes=(1, 2, 3, 5, 10, 20),
    neighborhood: int = 5,
    resolutions=(10, 15, 20, 25),
) -> dict:
    """Executa o estudo completo e devolve o dicionário de resultados."""
    if system not in SYSTEMS:
        raise InputError(f"O sistema deve ser um de {sorted(SYSTEMS)}; recebeu {system!r}.")
    if family not in FAMILIES:
        raise InputError(f"O parâmetro family (família) deve ser um de {list(FAMILIES)}; recebeu {family!r}.")
    order = _positive_int(order, "order", "ordem da rede")
    ck_multiples = _positive_int(ck_multiples, "ck_multiples", "maior múltiplo de Chapman-Kolmogorov")
    if ck_multiples < 2:
        raise InputError(
            f"O parâmetro ck_multiples (maior múltiplo de Chapman-Kolmogorov) deve ser um inteiro maior ou igual a 2; "
            f"recebeu {ck_multiples!r}."
        )
    ck_tolerance = _finite_float(ck_tolerance, "ck_tolerance", "tolerância do teste de Chapman-Kolmogorov")
    if ck_tolerance <= 0.0:
        raise InputError(
            f"O parâmetro ck_tolerance (tolerância do teste de Chapman-Kolmogorov) deve ser positiva; recebeu {ck_tolerance!r}."
        )
    effective_transient = DEFAULT_TRANSIENT[system] if transient is None else float(transient)
    entries = []

    if family == "targets":
        if source_state is None:
            raise InputError("A família targets exige o parâmetro source_state (--source-state).")
        network = build_study_network(
            system, length=length, dt=dt, transient=transient, seed=seed, divisions=divisions, lag=lag, delay=delay, dim=dim, order=order
        )
        markov = _markov_record(network, ck_multiples, ck_tolerance)
        for source, target in targets_family(network, source_state, targets, seed=seed):
            entries.append((pair_metrics(network, source, target), int(divisions), network.n_states))
    elif family == "neighborhoods":
        _require_anchors(anchor_a, anchor_b, family)
        network = build_study_network(
            system, length=length, dt=dt, transient=transient, seed=seed, divisions=divisions, lag=lag, delay=delay, dim=dim, order=order
        )
        markov = _markov_record(network, ck_multiples, ck_tolerance)
        for source, target in neighborhoods_family(network, anchor_a, anchor_b, sizes):
            entries.append((pair_metrics(network, source, target), int(divisions), network.n_states))
    else:
        _require_anchors(anchor_a, anchor_b, family)
        neighborhood = _positive_int(neighborhood, "neighborhood", "tamanho do bairro")
        resolution_list = []
        for value in resolutions:
            resolution_list.append(_positive_int(value, "resolutions", "número de divisões"))
        if not resolution_list:
            raise InputError("O parâmetro resolutions (lista de divisões) não pode ser vazio.")
        points = load_points(system, length=length, dt=dt, transient=transient, seed=seed, delay=delay, dim=dim)
        markov = []
        for value in resolution_list:
            network = build_network(partition_grid(points, divisions=value), lag=lag, dt=dt, order=order)
            record = {"divisions": int(value)}
            record.update(_markov_record(network, ck_multiples, ck_tolerance))
            markov.append(record)
            for source, target in neighborhoods_family(network, anchor_a, anchor_b, [neighborhood]):
                entries.append((pair_metrics(network, source, target), int(value), network.n_states))

    metrics = [entry[0] for entry in entries]
    regression = regress_pairs(metrics)
    quasipotential_regression = regress_pairs(metrics, value="quasipotential_barrier")
    pairs_out = []
    for metric, pair_divisions, states in entries:
        pairs_out.append(
            {
                "sources": list(metric.sources),
                "targets": list(metric.targets),
                "divisions": int(pair_divisions),
                "network_states": int(states),
                "action": metric.action,
                "steps": metric.steps,
                "rate": metric.rate,
                "normalized_rate": metric.normalized_rate,
                "gap": metric.gap,
                "quasipotential_barrier": metric.quasipotential_barrier,
                "dirichlet_energy": metric.dirichlet_energy,
                "valid": metric.valid,
                "reason": metric.reason,
            }
        )
    return {
        "study": {
            "system": system,
            "family": family,
            "length": int(length),
            "dt": float(dt),
            "transient": float(effective_transient),
            "seed": seed,
            "lag": int(lag),
            "divisions": int(divisions),
            "delay": int(delay),
            "dim": int(dim),
            "order": int(order),
            "ck_multiples": int(ck_multiples),
            "ck_tolerance": float(ck_tolerance),
            "settings": {
                "source_state": None if source_state is None else int(source_state),
                "targets": int(targets),
                "anchor_a": None if anchor_a is None else [float(value) for value in anchor_a],
                "anchor_b": None if anchor_b is None else [float(value) for value in anchor_b],
                "sizes": [int(value) for value in sizes],
                "neighborhood": int(neighborhood),
                "resolutions": [int(value) for value in resolutions],
            },
        },
        "pairs": pairs_out,
        "regression": {
            "n": regression.n,
            "slope": regression.slope,
            "intercept": regression.intercept,
            "slope_standard_error": regression.slope_standard_error,
            "residual_rms": regression.residual_rms,
            "r2": regression.r2,
            "verdict": regression.verdict,
            "reason": regression.reason,
        },
        "quasipotential_regression": {
            "n": quasipotential_regression.n,
            "slope": quasipotential_regression.slope,
            "intercept": quasipotential_regression.intercept,
            "slope_standard_error": quasipotential_regression.slope_standard_error,
            "residual_rms": quasipotential_regression.residual_rms,
            "r2": quasipotential_regression.r2,
            "verdict": quasipotential_regression.verdict,
            "reason": quasipotential_regression.reason,
        },
        "markov_validation": markov,
    }
