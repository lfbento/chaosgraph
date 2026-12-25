"""Caminhos ótimos entre conjuntos de estados e decodificação de Viterbi.

O caminho mais provável é o de menor custo com pesos ``-ln P_ij`` (Dijkstra,
com desempate lexicográfico pela menor sequência de estados); o de tempo mínimo
é o que usa menos arestas (busca em largura). A decodificação de Viterbi
combina as transições de ``P`` com emissões gaussianas isotrópicas centradas
nos centróides dos estados, em espaço logarítmico.
"""

import heapq
import math
from dataclasses import dataclass

import numpy as np

from chaosgraph.errors import AnalysisError, InputError
from chaosgraph.network import TransitionNetwork


@dataclass(frozen=True)
class Path:
    """Sequência de estados de uma origem até um destino, com custo e probabilidade."""

    states: list[int]
    cost: float
    probability: float
    total_time: float


def _state_ids(values, label: str, empty_message: str, n_states: int) -> np.ndarray:
    """Converte um conjunto de estados em identificadores únicos e validados."""
    array = np.asarray(values)
    if array.ndim == 0:
        array = array.reshape(1)
    if array.ndim != 1:
        raise InputError(f"O conjunto de {label} deve ser uma sequência de identificadores.")
    if array.size == 0:
        raise InputError(empty_message)
    if not np.issubdtype(array.dtype, np.integer):
        raise InputError(f"Os identificadores de estado do conjunto de {label} devem ser inteiros.")
    ids = np.unique(array.astype(np.int64))
    unknown = ids[(ids < 0) | (ids >= n_states)]
    if unknown.size:
        raise InputError(
            f"Identificadores de estado inexistentes no conjunto de {label}: {unknown.tolist()}."
        )
    return ids


def _endpoint_sets(n_states: int, sources, targets) -> tuple[np.ndarray, np.ndarray]:
    """Valida origem e destino: não vazios, existentes e disjuntos."""
    A = _state_ids(sources, "origem", "O conjunto de origem é obrigatório.", n_states)
    B = _state_ids(targets, "destino", "O conjunto de destino é obrigatório.", n_states)
    if np.intersect1d(A, B).size:
        raise InputError("Origem e destino devem ser disjuntos.")
    return A, B


def _successors(network: TransitionNetwork) -> list[list[tuple[int, float]]]:
    """Sucessores de cada estado com o peso ``-ln P_ij`` (arestas com P > 0)."""
    transition = network.transition.tocsr()
    size = network.n_states
    successors: list[list[tuple[int, float]]] = [[] for _ in range(size)]
    for state in range(size):
        start, end = transition.indptr[state], transition.indptr[state + 1]
        for slot in range(start, end):
            probability = float(transition.data[slot])
            if probability > 0.0:
                successors[state].append((int(transition.indices[slot]), -math.log(probability)))
    return successors


def _dijkstra(successors, sources, targets):
    """Menor caminho por custo, com desempate lexicográfico; ``None`` se inalcançável."""
    target_set = {int(target) for target in targets}
    finalized = [False] * len(successors)
    heap = [(0.0, (int(source),), int(source)) for source in sources]
    heapq.heapify(heap)
    while heap:
        cost, path, node = heapq.heappop(heap)
        if finalized[node]:
            continue
        finalized[node] = True
        if node in target_set:
            return path, cost
        for nxt, weight in successors[node]:
            if not finalized[nxt]:
                heapq.heappush(heap, (cost + weight, path + (nxt,), nxt))
    return None


def _bfs(successors, sources, targets):
    """Menor caminho em número de arestas, com desempate lexicográfico."""
    target_set = {int(target) for target in targets}
    visited = {int(source) for source in sources}
    frontier = {int(source): ((int(source),), 0.0) for source in sources}
    while frontier:
        reached = []
        next_frontier = {}
        for node in sorted(frontier, key=lambda item: frontier[item][0]):
            path, cost = frontier[node]
            for nxt, weight in successors[node]:
                if nxt in visited or nxt in next_frontier:
                    continue
                candidate = (path + (nxt,), cost + weight)
                next_frontier[nxt] = candidate
                if nxt in target_set:
                    reached.append(candidate)
        if reached:
            return min(reached, key=lambda item: item[0])
        visited.update(next_frontier)
        frontier = next_frontier
    return None


def _path_record(network: TransitionNetwork, states, cost: float) -> Path:
    return Path(
        states=[int(state) for state in states],
        cost=cost,
        probability=math.exp(-cost),
        total_time=(len(states) - 1) * network.step_time,
    )


def most_probable_path(network: TransitionNetwork, sources, targets) -> Path:
    """Caminho de A até B que maximiza o produto das probabilidades de transição.

    É o caminho de menor custo com pesos ``-ln P_ij``; empates ficam com a menor
    sequência de identificadores. Levanta ``AnalysisError`` quando o destino é
    inalcançável a partir da origem.
    """
    A, B = _endpoint_sets(network.n_states, sources, targets)
    result = _dijkstra(_successors(network), A, B)
    if result is None:
        raise AnalysisError("O destino é inalcançável a partir da origem.")
    states, cost = result
    return _path_record(network, states, cost)


def shortest_time_path(network: TransitionNetwork, sources, targets) -> Path:
    """Caminho de A até B com o menor número de arestas, com desempate lexicográfico."""
    A, B = _endpoint_sets(network.n_states, sources, targets)
    result = _bfs(_successors(network), A, B)
    if result is None:
        raise AnalysisError("O destino é inalcançável a partir da origem.")
    states, cost = result
    return _path_record(network, states, cost)


def _emission_costs(observations: np.ndarray, centroids: np.ndarray, variances: np.ndarray) -> np.ndarray:
    """Custo negativo da emissão gaussiana de cada estado para uma observação."""
    offsets = centroids - observations
    squared = np.einsum("ij,ij->i", offsets, offsets)
    return -0.5 * (centroids.shape[1] * np.log(2.0 * math.pi * variances) + squared / variances)


def viterbi_decode(network: TransitionNetwork, observations, noise_variance: float = 0.0, state_variances=None) -> np.ndarray:
    """Decodifica observações ruidosas nos estados ocultos mais prováveis.

    Trabalha em logaritmos: soma das emissões gaussianas isotrópicas (média no
    centróide de cada estado, variância ``state_variances[s] + noise_variance``)
    e dos logaritmos das transições de ``P``. Levanta ``InputError`` quando a
    variância total de algum estado não é positiva.
    """
    centroids = network.centroids
    if centroids is None:
        raise InputError(
            "A rede não tem centróides de estado: monte-a a partir de uma partição com geometria."
        )
    observations = np.asarray(observations, dtype=float)
    dim = centroids.shape[1]
    if observations.ndim == 1 and dim == 1:
        observations = observations[:, None]
    if observations.ndim != 2 or observations.shape[1] != dim:
        raise InputError(
            f"As observações devem ter {dim} dimensões, como os centróides dos estados."
        )
    if observations.shape[0] == 0:
        raise InputError("A sequência de observações está vazia.")
    if not np.all(np.isfinite(observations)):
        raise InputError("As observações devem ser finitas.")

    noise_variance = float(noise_variance)
    if not math.isfinite(noise_variance) or noise_variance < 0.0:
        raise InputError(f"A variância do ruído deve ser não negativa; recebeu {noise_variance!r}.")
    size = network.n_states
    if state_variances is None:
        variances = np.full(size, noise_variance)
    else:
        variances = np.asarray(state_variances, dtype=float)
        if variances.ndim != 1 or variances.size != size:
            raise InputError(f"As variâncias de estado devem ter um valor por estado ({size}).")
        if not np.all(np.isfinite(variances)) or np.any(variances < 0.0):
            raise InputError("As variâncias de estado devem ser finitas e não negativas.")
        variances = variances + noise_variance
    if np.any(variances <= 0.0):
        raise InputError("A variância total de emissão (estado + ruído) deve ser maior que zero.")

    transition = network.transition.tocsr()
    log_transition = np.full((size, size), -np.inf)
    nonzero = transition.tocoo()
    positive = nonzero.data > 0.0
    log_transition[nonzero.row[positive], nonzero.col[positive]] = np.log(nonzero.data[positive])

    steps = observations.shape[0]
    back = np.empty((steps, size), dtype=np.int64)
    states_range = np.arange(size)
    logp = _emission_costs(observations[0], centroids, variances)
    for step in range(1, steps):
        scores = logp[:, None] + log_transition
        best = np.argmax(scores, axis=0)
        back[step] = best
        logp = scores[best, states_range] + _emission_costs(observations[step], centroids, variances)

    decoded = np.empty(steps, dtype=np.int64)
    decoded[-1] = int(np.argmax(logp))
    for step in range(steps - 1, 0, -1):
        decoded[step - 1] = back[step, decoded[step]]
    return decoded
