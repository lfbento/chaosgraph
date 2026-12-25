"""Teoria de Caminhos de Transição: committors, fluxo reativo e corredores.

O committor progressivo q⁺ é a probabilidade de alcançar B antes de voltar a A;
o regressivo q⁻ é o mesmo na cadeia invertida no tempo ``π_j P_ji / π_i``. O
fluxo reativo ``f_ij = π_i q⁻_i P_ij q⁺_j`` (sem auto-transições) se decompõe
em corredores de gargalo máximo entre A e B.
"""

import heapq
from collections import deque
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

from chaosgraph.errors import AnalysisError
from chaosgraph.network import TransitionNetwork
from chaosgraph.paths import _endpoint_sets


@dataclass(frozen=True)
class Committors:
    """Committors progressivo e regressivo entre os conjuntos A e B."""

    forward: np.ndarray
    backward: np.ndarray


@dataclass(frozen=True)
class ReactiveFlux:
    """Fluxo de trajetórias reativas por aresta e taxa reativa."""

    forward_committor: np.ndarray
    backward_committor: np.ndarray
    flux: sp.csr_matrix
    net_flux: sp.csr_matrix
    rate: float


@dataclass(frozen=True)
class Corridor:
    """Um corredor A→B com sua capacidade (menor fluxo líquido ao longo dele)."""

    states: list[int]
    capacity: float


@dataclass(frozen=True)
class CorridorDecomposition:
    """Corredores dominantes do fluxo reativo, em ordem decrescente de capacidade."""

    corridors: list[Corridor]
    coverage: float
    rate: float


def _can_reach(transition: sp.csr_matrix, targets: np.ndarray) -> np.ndarray:
    """Estados que conseguem alcançar algum destino seguindo as arestas de P."""
    size = transition.shape[0]
    reverse = transition.T.tocsr()
    visited = np.zeros(size, dtype=bool)
    visited[targets] = True
    queue = deque(int(target) for target in targets)
    while queue:
        node = queue.popleft()
        for slot in range(reverse.indptr[node], reverse.indptr[node + 1]):
            pred = int(reverse.indices[slot])
            if not visited[pred]:
                visited[pred] = True
                queue.append(pred)
    return visited


def committors(network: TransitionNetwork, sources, targets) -> Committors:
    """Committors progressivo e regressivo entre A (valores 0/1) e B (1/0).

    O progressivo resolve ``q⁺ = P q⁺`` fora de A ∪ B com q⁺ = 0 em A e 1 em B;
    o regressivo faz o mesmo na cadeia invertida ``π_j P_ji / π_i`` com q⁻ = 1
    em A e 0 em B. Se algum estado fora de A e B não alcançar B, a análise
    falha listando esses estados.
    """
    A, B = _endpoint_sets(network.n_states, sources, targets)
    transition = network.transition.tocsr()
    size = network.n_states
    boundary = np.zeros(size, dtype=bool)
    boundary[A] = True
    boundary[B] = True
    intermediate = np.flatnonzero(~boundary)
    blocked = intermediate[~_can_reach(transition, B)[intermediate]]
    if blocked.size:
        raise AnalysisError(
            f"Os estados {blocked.tolist()} ficam fora de A e B e não conseguem alcançar o destino."
        )

    forward = np.zeros(size)
    forward[B] = 1.0
    backward = np.zeros(size)
    backward[A] = 1.0
    if intermediate.size:
        stationary = network.stationary
        weak = intermediate[stationary[intermediate] <= 0.0]
        if weak.size:
            raise AnalysisError(
                f"Os estados {weak.tolist()} ficam fora de A e B e têm probabilidade "
                "estacionária nula: o committor regressivo fica indefinido neles."
            )
        block = transition[intermediate][:, intermediate]
        rhs = np.asarray(transition[intermediate][:, B].sum(axis=1)).ravel()
        forward[intermediate] = spsolve(sp.eye(intermediate.size, format="csr") - block, rhs)

        weighted = transition.T @ sp.diags(stationary)
        block_backward = sp.diags(stationary[intermediate]) - weighted[intermediate][:, intermediate]
        rhs_backward = np.asarray(weighted[intermediate][:, A].sum(axis=1)).ravel()
        backward[intermediate] = spsolve(block_backward, rhs_backward)
    return Committors(forward=forward, backward=backward)


def reactive_flux(network: TransitionNetwork, sources, targets) -> ReactiveFlux:
    """Fluxo reativo ``f_ij = π_i q⁻_i P_ij q⁺_j`` sem auto-transições.

    O fluxo líquido é ``max(f_ij − f_ji, 0)`` e a taxa reativa é a soma dos
    fluxos que saem de A.
    """
    A, B = _endpoint_sets(network.n_states, sources, targets)
    result = committors(network, A, B)
    transition = network.transition.tocsr()
    flux = (
        sp.diags(network.stationary * result.backward)
        @ transition
        @ sp.diags(result.forward)
    ).tocsr()
    flux.setdiag(0.0)
    flux.eliminate_zeros()
    difference = flux - flux.T
    difference.data = np.maximum(difference.data, 0.0)
    difference.setdiag(0.0)
    difference.eliminate_zeros()
    leaving = flux[A].sum() - flux[A][:, A].sum()
    return ReactiveFlux(
        forward_committor=result.forward,
        backward_committor=result.backward,
        flux=flux,
        net_flux=difference.tocsr(),
        rate=float(leaving),
    )


def _widest_path(successors, sources, targets):
    """Caminho de A até B de maior gargalo; ``None`` quando não resta caminho."""
    target_set = {int(target) for target in targets}
    finalized = set()
    best = {}
    heap = [(float("-inf"), (int(source),), int(source)) for source in sources]
    heapq.heapify(heap)
    while heap:
        negated, path, node = heapq.heappop(heap)
        if node in finalized:
            continue
        finalized.add(node)
        if node in target_set:
            return path, -negated
        for nxt, capacity in successors.get(node, ()):
            if nxt in finalized:
                continue
            bottleneck = min(-negated, capacity)
            candidate = (path + (nxt,), bottleneck)
            previous = best.get(nxt)
            if previous is None or bottleneck > previous[1] or (bottleneck == previous[1] and candidate[0] < previous[0]):
                best[nxt] = candidate
                heapq.heappush(heap, (-bottleneck, candidate[0], nxt))
    return None


def corridors(flux: ReactiveFlux, sources, targets) -> CorridorDecomposition:
    """Decompõe o fluxo líquido em corredores de gargalo máximo.

    Extrai repetidamente o caminho A→B com o menor fluxo líquido máximo
    (capacidade), subtrai essa capacidade das arestas do caminho e remove as
    esgotadas, até não restar caminho com fluxo positivo. A cobertura é a
    fração da taxa reativa somada das capacidades.
    """
    net_flux = flux.net_flux.tocsr()
    A, B = _endpoint_sets(net_flux.shape[0], sources, targets)
    remaining = {}
    rows, cols = net_flux.nonzero()
    for row, col in zip(rows, cols):
        if row != col:
            remaining[(int(row), int(col))] = float(net_flux[row, col])

    found = []
    total = 0.0
    while True:
        successors = {}
        for (source, target), weight in remaining.items():
            successors.setdefault(source, []).append((target, weight))
        result = _widest_path(successors, A, B)
        if result is None:
            break
        path, capacity = result
        found.append(Corridor(states=[int(state) for state in path], capacity=capacity))
        total += capacity
        for source, target in zip(path[:-1], path[1:]):
            remaining[(source, target)] -= capacity
            if remaining[(source, target)] <= 0.0:
                del remaining[(source, target)]

    coverage = total / flux.rate if flux.rate > 0.0 else 0.0
    return CorridorDecomposition(corridors=found, coverage=coverage, rate=flux.rate)
