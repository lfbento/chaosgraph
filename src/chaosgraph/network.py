"""Rede de transições: discretização, contagem, matriz estocástica e espectro.

A rede de transições é o objeto central do pacote. Ela discretiza uma
trajetória em estados, conta as transições entre amostras separadas por uma
defasagem e expõe a matriz estocástica ``P``, a distribuição estacionária e o
espectro. Toda análise seguinte recebe esse objeto.
"""

from dataclasses import dataclass

import networkx as nx
import numpy as np
import scipy.sparse as sp
from scipy.cluster.vq import kmeans2
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import ArpackNoConvergence, eigs
from scipy.spatial import cKDTree

from chaosgraph.errors import AnalysisError, InputError

UNITY_TOLERANCE = 1e-6
DENSE_EIGEN_LIMIT = 2000


def _positive_int(value, name, label) -> int:
    if isinstance(value, bool) or int(value) != value or int(value) <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro positivo; recebeu {value!r}.")
    return int(value)


def _positive_float(value, name, label) -> float:
    try:
        value = float(value)
    except (TypeError, ValueError) as error:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.") from error
    if not np.isfinite(value) or value <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.")
    return value


def as_points(points) -> np.ndarray:
    """Converte a entrada em uma matriz ``(amostras, dimensões)`` finita."""
    try:
        values = np.asarray(points, dtype=float)
    except (TypeError, ValueError) as error:
        raise InputError("Os pontos devem ser numéricos.") from error
    if values.ndim == 1:
        values = values[:, None]
    if values.ndim != 2 or values.shape[0] == 0:
        raise InputError("Os pontos devem formar uma matriz com ao menos uma amostra.")
    if not np.all(np.isfinite(values)):
        raise InputError("Os pontos contêm valores não finitos.")
    return values


@dataclass(frozen=True)
class Partition:
    """Discretização dos pontos: estado de cada amostra e geometria dos estados."""

    labels: np.ndarray
    centroids: np.ndarray | None
    populations: np.ndarray
    bounds: np.ndarray | None
    kind: str

    @property
    def n_states(self) -> int:
        return int(self.populations.size)


def partition_grid(points, divisions: int = 20) -> Partition:
    """Divide a caixa envolvente dos pontos em ``divisions`` por eixo (grade de Ulam)."""
    values = as_points(points)
    divisions = _positive_int(divisions, "divisions", "divisões por eixo")
    dim = values.shape[1]
    if dim > 3:
        raise InputError(
            f"A discretização em grade não suporta mais de 3 dimensões: ela cresce como n^d, e a série tem "
            f"{dim} dimensões. Use a discretização por k-means."
        )
    low = values.min(axis=0)
    high = values.max(axis=0)
    width = np.where(high > low, high - low, 1.0)
    cell = np.floor((values - low) / width * divisions).astype(np.int64)
    cell = np.clip(cell, 0, divisions - 1)
    strides = divisions ** np.arange(dim - 1, -1, -1)
    keys = (cell * strides).sum(axis=1)
    unique, labels = np.unique(keys, return_inverse=True)
    labels = labels.astype(np.int64)
    populations = np.bincount(labels, minlength=unique.size)
    centroids = np.empty((unique.size, dim))
    for axis in range(dim):
        centroids[:, axis] = np.bincount(labels, weights=values[:, axis], minlength=unique.size) / populations
    bounds = np.empty((unique.size, dim, 2))
    for axis in range(dim):
        digits = (unique // strides[axis]) % divisions
        lower = low[axis] + digits * width[axis] / divisions
        bounds[:, axis, 0] = lower
        bounds[:, axis, 1] = lower + width[axis] / divisions
    return Partition(labels=labels, centroids=centroids, populations=populations, bounds=bounds, kind="grid")


def partition_kmeans(points, clusters: int, seed: int = 0) -> Partition:
    """Divide os pontos em ``clusters`` grupos por k-means com semente."""
    values = as_points(points)
    clusters = _positive_int(clusters, "clusters", "número de grupos")
    if clusters > values.shape[0]:
        raise InputError(
            f"O número de grupos ({clusters}) excede o número de pontos ({values.shape[0]})."
        )
    centroids, labels = kmeans2(values, clusters, minit="++", seed=seed)
    labels = np.asarray(labels, dtype=np.int64)
    unique, labels = np.unique(labels, return_inverse=True)
    labels = labels.astype(np.int64)
    populations = np.bincount(labels, minlength=unique.size)
    centroids = np.empty((unique.size, values.shape[1]))
    for axis in range(values.shape[1]):
        centroids[:, axis] = np.bincount(labels, weights=values[:, axis], minlength=unique.size) / populations
    return Partition(labels=labels, centroids=centroids, populations=populations, bounds=None, kind="kmeans")


def partition_labels(labels) -> Partition:
    """Usa uma sequência de estados pronta, sem geometria associada."""
    values = np.asarray(labels)
    if values.ndim != 1 or values.size == 0:
        raise InputError("A sequência de estados está vazia.")
    if not np.issubdtype(values.dtype, np.integer):
        raise InputError("A sequência de estados deve conter inteiros.")
    values = values.astype(np.int64)
    if values.min() < 0:
        raise InputError("Os identificadores de estado devem ser não negativos.")
    populations = np.bincount(values)
    return Partition(labels=values, centroids=None, populations=populations, bounds=None, kind="labels")


@dataclass(frozen=True)
class TransitionNetwork:
    """Rede de transições sobre os estados de uma trajetória discretizada.

    ``labels`` traz o estado compacto de cada posição efetiva (os r-gramas,
    quando a ordem é maior que 1) e ``sample_labels`` o estado de cada amostra
    original; posições cujo estado foi removido recebem -1.
    """

    labels: np.ndarray
    sample_labels: np.ndarray
    components: np.ndarray
    centroids: np.ndarray | None
    populations: np.ndarray
    bounds: np.ndarray | None
    lag: int
    order: int
    dt: float
    counts: sp.csr_matrix
    transition: sp.csr_matrix
    stationary: np.ndarray
    dropped_states: np.ndarray
    dropped_transitions: int

    @property
    def n_states(self) -> int:
        return int(self.transition.shape[0])

    @property
    def step_time(self) -> float:
        return self.lag * self.dt


def build_network(partition: Partition, lag: int = 1, order: int = 1, dt: float = 1.0) -> TransitionNetwork:
    """Conta as transições da sequência de estados e monta a rede estocástica."""
    lag = _positive_int(lag, "lag", "defasagem")
    order = _positive_int(order, "order", "ordem")
    dt = _positive_float(dt, "dt", "intervalo de amostragem")
    labels = np.asarray(partition.labels, dtype=np.int64)
    if labels.ndim != 1 or labels.size == 0:
        raise InputError("A sequência de estados está vazia.")
    if labels.size <= lag + order - 1:
        raise InputError(
            f"A sequência de estados é curta demais para a defasagem {lag} e a ordem {order}: "
            f"são necessárias pelo menos {lag + order} amostras, e ela tem {labels.size}."
        )
    if order == 1:
        grams = labels[:, None]
    else:
        grams = np.lib.stride_tricks.sliding_window_view(labels, order).copy()
    components, gram_ids = np.unique(grams, axis=0, return_inverse=True)
    gram_ids = gram_ids.astype(np.int64)
    total_states = components.shape[0]
    sources, targets = gram_ids[:-lag], gram_ids[lag:]
    counts = sp.coo_matrix(
        (np.ones(sources.size, dtype=float), (sources, targets)), shape=(total_states, total_states)
    ).tocsr()

    keep = np.ones(total_states, dtype=bool)
    while True:
        kept = np.flatnonzero(keep)
        block = counts[kept][:, kept]
        dead = kept[np.asarray(block.sum(axis=1)).ravel() == 0]
        if dead.size == 0:
            break
        keep[dead] = False
    kept = np.flatnonzero(keep)
    if kept.size == 0:
        raise AnalysisError("Todos os estados foram removidos: nenhum tem transição de saída na defasagem escolhida.")
    dropped_states = np.flatnonzero(~keep)
    kept_counts = counts[kept][:, kept].astype(float)
    dropped_transitions = int(counts.sum() - kept_counts.sum())
    row_sum = np.asarray(kept_counts.sum(axis=1)).ravel()
    transition = sp.diags(1.0 / row_sum) @ kept_counts

    compact = np.full(total_states, -1, dtype=np.int64)
    compact[kept] = np.arange(kept.size)
    effective = compact[gram_ids]
    if order == 1:
        sample_labels = effective.copy()
    else:
        sample_labels = np.concatenate([effective, np.repeat(effective[-1], order - 1)])
    populations = np.bincount(effective[effective >= 0], minlength=kept.size)
    centroids = None
    bounds = None
    if partition.centroids is not None:
        centroids = partition.centroids[components].mean(axis=1)
    if partition.bounds is not None and order == 1:
        bounds = partition.bounds[kept]
    return TransitionNetwork(
        labels=effective,
        sample_labels=sample_labels,
        components=components,
        centroids=centroids,
        populations=populations,
        bounds=bounds,
        lag=lag,
        order=order,
        dt=dt,
        counts=kept_counts.tocsr(),
        transition=transition.tocsr(),
        stationary=_stationary(transition.tocsr()),
        dropped_states=dropped_states,
        dropped_transitions=dropped_transitions,
    )


def network_from_labels(labels, lag: int = 1, order: int = 1, dt: float = 1.0) -> TransitionNetwork:
    """Monta a rede diretamente de uma sequência de estados, sem geometria."""
    return build_network(partition_labels(labels), lag=lag, order=order, dt=dt)


def network_from_transition(transition, dt: float = 1.0, lag: int = 1) -> TransitionNetwork:
    """Monta a rede a partir de uma matriz de transição dada, já estocástica.

    É a entrada para quem já tem a cadeia em mãos, por exemplo de outra
    ferramenta de modelos de Markov. As colunas são os estados de destino; as
    linhas somam 1. A população dos estados é desconhecida e vale 1.
    """
    lag = _positive_int(lag, "lag", "defasagem")
    dt = _positive_float(dt, "dt", "intervalo de amostragem")
    matrix = sp.csr_matrix(np.asarray(transition, dtype=float))
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or matrix.shape[0] == 0:
        raise InputError("A matriz de transição deve ser quadrada e não vazia.")
    dense = matrix.toarray()
    if not np.all(np.isfinite(dense)) or np.any(dense < 0):
        raise InputError("A matriz de transição deve conter probabilidades finitas e não negativas.")
    if not np.allclose(dense.sum(axis=1), 1.0, atol=1e-9):
        raise InputError("Cada linha da matriz de transição deve somar 1.")
    size = matrix.shape[0]
    states = np.arange(size)
    return TransitionNetwork(
        labels=states.copy(),
        sample_labels=states.copy(),
        components=states[:, None],
        centroids=None,
        populations=np.ones(size, dtype=int),
        bounds=None,
        lag=lag,
        order=1,
        dt=dt,
        counts=matrix.copy(),
        transition=matrix.copy(),
        stationary=_stationary(matrix),
        dropped_states=np.empty(0, dtype=int),
        dropped_transitions=0,
    )


def _stationary(transition: sp.csr_matrix) -> np.ndarray:
    """Distribuição estacionária: autovetor esquerdo dominante, com soma 1."""
    size = transition.shape[0]
    if size <= DENSE_EIGEN_LIMIT:
        values, vectors = np.linalg.eig(transition.toarray().T)
        vector = np.real(vectors[:, np.argmin(np.abs(values - 1.0))])
    else:
        try:
            values, vectors = eigs(transition.T, k=1, which="LM", v0=np.ones(size))
            vector = np.real(vectors[:, 0])
        except ArpackNoConvergence as error:
            values, vectors = np.linalg.eig(transition.toarray().T)
            vector = np.real(vectors[:, np.argmin(np.abs(values - 1.0))])
            del error
    if vector.sum() < 0:
        vector = -vector
    vector = np.clip(vector, 0.0, None)
    return vector / vector.sum()


@dataclass(frozen=True)
class Spectrum:
    """Espectro da rede: modos lentos reais, escalas de tempo e autovetores."""

    eigenvalues: np.ndarray
    slow_values: np.ndarray
    slow_vectors: np.ndarray
    timescales: np.ndarray
    reducible: bool
    modes: int


def spectrum(network: TransitionNetwork, max_modes: int = 20) -> Spectrum:
    """Calcula os autovalores de P e as escalas de tempo implícitas.

    Só autovalores reais em (0, 1), a menos de ``UNITY_TOLERANCE`` de 1, contam
    como modos lentos: autovalores complexos perto do círculo unitário
    descrevem rotação, não metaestabilidade.
    """
    max_modes = _positive_int(max_modes, "max_modes", "número de modos")
    size = network.n_states
    if size <= DENSE_EIGEN_LIMIT:
        values, vectors = np.linalg.eig(network.transition.toarray())
    else:
        asked = min(size - 2, max(max_modes, 30))
        try:
            values, vectors = eigs(network.transition, k=asked, which="LM", v0=np.ones(size))
        except ArpackNoConvergence:
            values, vectors = np.linalg.eig(network.transition.toarray())
    order = np.argsort(-np.abs(values))
    values = values[order]
    vectors = vectors[:, order]
    near_unity = (np.abs(values.imag) < 1e-9) & (np.abs(values.real - 1.0) < UNITY_TOLERANCE)
    reducible = int(near_unity.sum()) > 1
    real_slow = (
        (np.abs(values.imag) < 1e-9)
        & (values.real > 0)
        & (values.real < 1.0 - UNITY_TOLERANCE)
    )
    slow_indices = np.flatnonzero(real_slow)[:max_modes]
    slow_values = np.real(values[slow_indices])
    slow_vectors = np.real(vectors[:, slow_indices])
    timescales = -network.step_time / np.log(slow_values)
    return Spectrum(
        eigenvalues=values[:max_modes],
        slow_values=slow_values,
        slow_vectors=slow_vectors,
        timescales=timescales,
        reducible=reducible,
        modes=int(slow_indices.size),
    )


def edge_weights(network: TransitionNetwork, objective: str = "probability") -> sp.csr_matrix:
    """Pesos das arestas conforme o objetivo: rota mais provável ou tempo mínimo."""
    rows, cols = network.transition.nonzero()
    data = network.transition[rows, cols].A1
    if objective == "probability":
        values = -np.log(data)
    elif objective == "time":
        values = np.full(data.shape, network.step_time)
    else:
        raise InputError(f"Objetivo de peso desconhecido: {objective!r}; use 'probability' ou 'time'.")
    return sp.csr_matrix((values, (rows, cols)), shape=network.transition.shape)


@dataclass(frozen=True)
class SplitCellReport:
    """Estados que misturam ramos distintos da trajetória e suas arestas de risco."""

    split_states: np.ndarray
    risk_edges: np.ndarray
    groups: np.ndarray
    max_step: float


def split_cells(network: TransitionNetwork, points) -> SplitCellReport:
    """Marca estados cujos pontos formam mais de um grupo não ligado por passos da trajetória.

    Dois pontos de um mesmo estado só são ligados quando estão a uma distância
    no máximo igual ao maior deslocamento observado entre amostras separadas por
    ``lag``. Um estado com mais de um grupo é uma célula bipartida: suas arestas
    são atalhos de risco.
    """
    if network.order != 1:
        raise InputError("O diagnóstico de células bipartidas só se aplica a redes de ordem 1.")
    values = as_points(points)
    labels = network.sample_labels
    if values.shape[0] != labels.size:
        raise InputError(
            f"Os pontos ({values.shape[0]} amostras) não se alinham com a sequência de estados ({labels.size})."
        )
    lag = network.lag
    steps = np.linalg.norm(values[lag:] - values[:-lag], axis=1)
    max_step = float(steps.max()) if steps.size else 0.0
    groups = np.ones(network.n_states, dtype=int)
    for state in range(network.n_states):
        index = np.flatnonzero(labels == state)
        if index.size < 2:
            continue
        pairs = cKDTree(values[index]).query_pairs(r=max_step, output_type="ndarray")
        if pairs.shape[0] == 0:
            groups[state] = index.size
        else:
            graph = sp.coo_matrix(
                (np.ones(pairs.shape[0]), (pairs[:, 0], pairs[:, 1])), shape=(index.size, index.size)
            )
            groups[state] = connected_components(graph, directed=False)[0]
    split_states = np.flatnonzero(groups > 1)
    rows, cols = network.transition.nonzero()
    risk = np.isin(rows, split_states) | np.isin(cols, split_states)
    risk_edges = np.column_stack([rows[risk], cols[risk]])
    return SplitCellReport(split_states=split_states, risk_edges=risk_edges, groups=groups, max_step=max_step)


def to_networkx(network: TransitionNetwork, regimes=None, net_flux=None) -> nx.DiGraph:
    """Converte a rede em um grafo dirigido do networkx, com os atributos de relatório."""
    graph = nx.DiGraph()
    for state in range(network.n_states):
        attributes = {
            "population": int(network.populations[state]),
            "stationary": float(network.stationary[state]),
        }
        if network.centroids is not None:
            for axis, value in enumerate(network.centroids[state]):
                attributes[f"centroid_{axis}"] = float(value)
        if regimes is not None:
            attributes["regime"] = int(regimes[state])
        graph.add_node(state, **attributes)
    rows, cols = network.transition.nonzero()
    for source, target in zip(rows, cols):
        attributes = {"probability": float(network.transition[source, target])}
        if net_flux is not None:
            attributes["flux"] = float(net_flux[source, target])
        graph.add_edge(int(source), int(target), **attributes)
    return graph


def write_graphml(network: TransitionNetwork, path, regimes=None, net_flux=None) -> None:
    """Grava a rede em GraphML: estados com centróide, π e regime; arestas com probabilidade e fluxo."""
    nx.write_graphml(to_networkx(network, regimes=regimes, net_flux=net_flux), path)
