"""Órbitas sombra: grafo de recorrências e caminho emendado até um alvo.

Uma órbita sombra emenda trechos da própria trajetória em pontos de
recorrência: para passar de um trecho ao seguinte o sistema é perturbado pela
distância entre o fim de um trecho e o início do outro. O grafo de
recorrências tem uma aresta ``i -> j`` quando, um passo após a amostra ``i``
(ou seja, na amostra ``i + 1``), o estado fica a uma distância no máximo
``epsilon`` da amostra ``j``; o peso da aresta é essa distância, isto é, a
perturbação necessária para passar de ``i`` a ``j``. A órbita sombra é o
caminho com o menor número de arestas do vértice mais próximo da partida até
qualquer vértice do alvo, desempatado pela menor perturbação total.
"""

from dataclasses import dataclass
from itertools import product

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra

from chaosgraph.errors import AnalysisError, InputError
from chaosgraph.network import as_points


def _positive_float(value, name, label) -> float:
    try:
        value = float(value)
    except (TypeError, ValueError) as error:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.") from error
    if not np.isfinite(value) or value <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.")
    return value


@dataclass(frozen=True)
class RecurrenceGraph:
    """Grafo dirigido de recorrências: vértices são amostras e os pesos são as perturbações.

    As arestas estão em ordem lexicográfica por (origem, destino); os pesos
    nunca excedem ``epsilon`` e a última amostra não tem arestas de saída,
    porque não há passo seguinte após ela.
    """

    n_vertices: int
    sources: np.ndarray
    targets: np.ndarray
    weights: np.ndarray
    epsilon: float


@dataclass(frozen=True)
class ShadowOrbit:
    """Órbita sombra: sequência de vértices emendados com o salto de cada emenda."""

    vertices: list[int]
    jumps: list[float]
    steps: int
    total_perturbation: float
    end_distance: float


def recurrence_graph(trajectory, epsilon: float) -> RecurrenceGraph:
    """Constrói o grafo de recorrências da trajetória para o raio ``epsilon``.

    A aresta ``i -> j`` existe quando a amostra ``i + 1`` fica a uma distância
    no máximo ``epsilon`` da amostra ``j``, e seu peso é essa distância. As
    arestas são encontradas por um hash espacial de células de lado
    ``epsilon``, e não por todas as distâncias.
    """
    points = as_points(trajectory)
    if points.shape[0] < 2:
        raise InputError(f"A trajetória deve ter pelo menos 2 amostras; recebeu {points.shape[0]}.")
    eps = _positive_float(epsilon, "epsilon", "raio de recorrência")
    n, dim = points.shape

    # Spatial hash with cells of side epsilon: two points within epsilon of
    # each other lie in cells at most one apart per coordinate, so each query
    # (the sample i + 1 of a source i) searches its 3**dim neighboring cells.
    offsets = np.array(list(product((-1, 0, 1), repeat=dim)), dtype=np.int64)
    cells = np.floor(points / eps).astype(np.int64)
    query_cells = np.floor(points[1:] / eps).astype(np.int64)
    m = n - 1
    n_offsets = offsets.shape[0]
    combined = np.vstack([cells, (query_cells[:, None, :] + offsets[None, :, :]).reshape(-1, dim)])
    _, inverse = np.unique(combined, axis=0, return_inverse=True)
    inverse = np.asarray(inverse).ravel()
    cell_of_point = inverse[:n]
    cell_of_query = inverse[n:].reshape(m, n_offsets)

    counts = np.bincount(cell_of_point, minlength=int(inverse.max()) + 1)
    starts = np.empty(counts.size + 1, dtype=np.int64)
    starts[0] = 0
    np.cumsum(counts, out=starts[1:])
    order = np.argsort(cell_of_point, kind="stable")

    source_parts = []
    target_parts = []
    weight_parts = []
    for offset in range(n_offsets):
        cell_ids = cell_of_query[:, offset]
        filled = counts[cell_ids] > 0
        if not filled.any():
            continue
        sources = np.flatnonzero(filled)
        cells_hit = cell_ids[filled]
        degree = counts[cells_hit]
        cursor = np.cumsum(degree) - degree
        slot = np.arange(int(degree.sum())) - np.repeat(cursor, degree) + np.repeat(starts[cells_hit], degree)
        found = order[slot]
        src = np.repeat(sources, degree)
        dist = np.linalg.norm(points[found] - points[src + 1], axis=1)
        keep = dist <= eps
        source_parts.append(src[keep])
        target_parts.append(found[keep])
        weight_parts.append(dist[keep])

    sources = np.concatenate(source_parts)
    targets = np.concatenate(target_parts)
    weights = np.concatenate(weight_parts)
    rank = np.lexsort((targets, sources))
    return RecurrenceGraph(
        n_vertices=n,
        sources=sources[rank],
        targets=targets[rank],
        weights=weights[rank],
        epsilon=eps,
    )


def _as_point(points, value, name, label) -> np.ndarray:
    """Resolve ``value`` como ponto ou como índice de amostra da trajetória."""
    if isinstance(value, (int, np.integer)) and not isinstance(value, bool):
        index = int(value)
        if not 0 <= index < points.shape[0]:
            raise InputError(f"O índice {index} do {label} está fora da trajetória (0 a {points.shape[0] - 1}).")
        return points[index]
    try:
        point = np.asarray(value, dtype=float)
    except (TypeError, ValueError) as error:
        raise InputError(f"O {label} deve ser um ponto numérico; recebeu {value!r}.") from error
    if point.ndim == 0:
        point = point.reshape(1)
    elif point.ndim > 1:
        point = point.reshape(-1)
    if point.ndim != 1 or point.size != points.shape[1]:
        raise InputError(f"O {label} deve ter {points.shape[1]} coordenadas; recebeu {value!r}.")
    if not np.all(np.isfinite(point)):
        raise InputError(f"O {label} contém valores não finitos.")
    return point


def shadow_orbit(graph: RecurrenceGraph, trajectory, start, target, target_radius: float) -> ShadowOrbit:
    """Devolve a órbita sombra da partida até a vizinhança do alvo.

    O caminho tem o menor número de arestas do vértice mais próximo de
    ``start`` até qualquer vértice a uma distância no máximo
    ``target_radius`` de ``target``; empates no número de passos são
    desempatados pela menor perturbação total. ``start`` e ``target`` são
    pontos da trajetória (um inteiro é lido como índice da amostra).
    """
    points = as_points(trajectory)
    if points.shape[0] != graph.n_vertices:
        raise InputError(
            f"A trajetória deve ter as mesmas {graph.n_vertices} amostras do grafo; recebeu {points.shape[0]}."
        )
    radius = _positive_float(target_radius, "target_radius", "raio do alvo")
    start_point = _as_point(points, start, "start", "ponto de partida")
    target_point = _as_point(points, target, "target", "ponto-alvo")

    in_ball = np.linalg.norm(points - target_point, axis=1) <= radius
    if not in_ball.any():
        raise InputError("Nenhuma amostra da trajetória está no raio do alvo: o alvo está fora da região amostrada.")
    start_vertex = int(np.argmin(np.linalg.norm(points - start_point, axis=1)))

    # Lexicographic (steps, perturbation) search: adding a constant larger than
    # any path's total perturbation to every edge makes the cheapest path the
    # one with the fewest edges first and the smallest perturbation as tie-break.
    n = graph.n_vertices
    shift = float(graph.weights.max()) * n + 1.0
    adjacency = sp.csr_matrix((graph.weights + shift, (graph.sources, graph.targets)), shape=(n, n))
    dist, pred = dijkstra(adjacency, directed=True, indices=start_vertex, return_predecessors=True)

    reachable = in_ball & np.isfinite(dist)
    if not reachable.any():
        raise AnalysisError(
            "Nenhum vértice da vizinhança do alvo é alcançável a partir da partida: o alvo não é alcançável."
        )
    end_vertex = int(np.argmin(np.where(reachable, dist, np.inf)))
    vertices = [end_vertex]
    while vertices[-1] != start_vertex:
        vertices.append(int(pred[vertices[-1]]))
    vertices.reverse()

    keys = graph.sources.astype(np.int64) * n + graph.targets.astype(np.int64)
    rank = np.argsort(keys, kind="stable")
    sorted_keys = keys[rank]
    jumps = []
    for source, dest in zip(vertices[:-1], vertices[1:]):
        pos = int(np.searchsorted(sorted_keys, int(source) * n + int(dest)))
        jumps.append(float(graph.weights[rank[pos]]))
    end_distance = float(np.linalg.norm(points[end_vertex] - target_point))
    return ShadowOrbit(
        vertices=vertices,
        jumps=jumps,
        steps=len(vertices) - 1,
        total_perturbation=float(sum(jumps)),
        end_distance=end_distance,
    )
