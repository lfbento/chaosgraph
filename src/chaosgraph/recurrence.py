"""Rede de recorrência de uma trajetória no espaço de fase.

Cada ponto da trajetória é um vértice e dois vértices são vizinhos quando sua
distância não excede ``epsilon`` e seus instantes de tempo diferem mais do que
a janela de Theiler. O perfil de agrupamento resume a geometria fina do
atrator: para cada vértice, a fração de pares de vizinhos que também são
vizinhos entre si.
"""

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist

from chaosgraph.errors import InputError
from chaosgraph.network import as_points

DEFAULT_MAX_VERTICES = 20_000
DEFAULT_TARGET_DENSITY = 0.02
MAX_EPSILON_SAMPLE = 5_000
TOP_COUNT = 20


def _positive_int(value, name, label) -> int:
    try:
        converted = int(value)
    except (TypeError, ValueError) as error:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro positivo; recebeu {value!r}.") from error
    if isinstance(value, bool) or converted != value or converted <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro positivo; recebeu {value!r}.")
    return converted


def _non_negative_int(value, name, label) -> int:
    try:
        converted = int(value)
    except (TypeError, ValueError) as error:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro maior ou igual a zero; recebeu {value!r}.") from error
    if isinstance(value, bool) or converted != value or converted < 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro maior ou igual a zero; recebeu {value!r}.")
    return converted


def _positive_float(value, name, label) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError) as error:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.") from error
    if not np.isfinite(number) or number <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.")
    return number


def _unit_float(value, name, label) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError) as error:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número estritamente entre 0 e 1; recebeu {value!r}.") from error
    if not np.isfinite(number) or not 0.0 < number < 1.0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número estritamente entre 0 e 1; recebeu {value!r}.")
    return number


@dataclass(frozen=True)
class RecurrenceNetwork:
    """Rede de recorrência: vizinhança espacial dos pontos da trajetória."""

    adjacency: sp.csr_matrix
    epsilon: float
    density: float
    stride: int
    times: np.ndarray
    theiler_window: int


@dataclass(frozen=True)
class ClusteringProfile:
    """Perfil de agrupamento da rede de recorrência."""

    coefficients: np.ndarray
    transitivity: float
    top: list[tuple[int, float]]


def _automatic_epsilon(points: np.ndarray, target_density: float) -> float:
    """Menor ε cuja densidade de arestas atinge o alvo (quantil das distâncias)."""
    sample = points
    if points.shape[0] > MAX_EPSILON_SAMPLE:
        indices = np.linspace(0, points.shape[0] - 1, MAX_EPSILON_SAMPLE).astype(np.int64)
        sample = points[indices]
    distances = pdist(sample)
    return float(np.quantile(distances, target_density, method="inverted_cdf"))


def recurrence_network(
    points,
    epsilon: float | None = None,
    theiler_window: int | None = None,
    max_vertices: int = DEFAULT_MAX_VERTICES,
    target_density: float = DEFAULT_TARGET_DENSITY,
    stride: int = 1,
) -> RecurrenceNetwork:
    """Constrói a rede de recorrência da trajetória ``points``.

    Dois vértices são vizinhos quando sua distância é no máximo ``epsilon`` e
    seus instantes de tempo (índices originais da amostra) diferem mais do que
    ``theiler_window`` (padrão 0). Sem ``epsilon``, ele é o quantil das
    distâncias entre os pontos usados que produz a densidade de arestas
    ``target_density``, sem descontar a janela de Theiler. Os vértices são os
    pontos subamostrados por ``stride``, elevado automaticamente se necessário
    para usar no máximo ``max_vertices`` pontos.
    """
    values = as_points(points)
    stride = _positive_int(stride, "stride", "passo de subamostragem")
    max_vertices = _positive_int(max_vertices, "max_vertices", "número máximo de vértices")
    target_density = _unit_float(target_density, "target_density", "densidade alvo")
    window = 0 if theiler_window is None else _non_negative_int(theiler_window, "theiler_window", "janela de Theiler")
    radius = None if epsilon is None else _positive_float(epsilon, "epsilon", "raio de recorrência")

    n_points = values.shape[0]
    if n_points < 2:
        raise InputError(f"A rede de recorrência exige pelo menos 2 pontos; recebeu {n_points}.")
    effective_stride = max(stride, -(-n_points // max_vertices))
    times = np.arange(0, n_points, effective_stride, dtype=np.int64)
    if times.size < 2:
        raise InputError(
            f"O passo de subamostragem ({stride}) deixa menos de 2 pontos; use um valor menor."
        )
    used = values[times]
    if radius is None:
        radius = _automatic_epsilon(used, target_density)

    pairs = cKDTree(used).query_pairs(r=radius, output_type="ndarray")
    if pairs.size:
        gap = np.abs(times[pairs[:, 0]] - times[pairs[:, 1]])
        pairs = pairs[gap > window]
    n_vertices = times.size
    if pairs.size:
        rows = np.concatenate((pairs[:, 0], pairs[:, 1]))
        cols = np.concatenate((pairs[:, 1], pairs[:, 0]))
        adjacency = sp.csr_matrix(
            (np.ones(rows.size, dtype=np.int8), (rows, cols)), shape=(n_vertices, n_vertices)
        )
    else:
        adjacency = sp.csr_matrix((n_vertices, n_vertices), dtype=np.int8)

    possible_pairs = n_vertices * (n_vertices - 1) / 2
    density = adjacency.nnz / 2 / possible_pairs if possible_pairs else 0.0
    return RecurrenceNetwork(
        adjacency=adjacency,
        epsilon=float(radius),
        density=float(density),
        stride=effective_stride,
        times=times,
        theiler_window=window,
    )


def _top_coefficients(coefficients: np.ndarray) -> list[tuple[int, float]]:
    valid = np.flatnonzero(np.isfinite(coefficients))
    if valid.size == 0:
        return []
    order = np.lexsort((valid, -coefficients[valid]))[:TOP_COUNT]
    return [(int(index), float(coefficients[index])) for index in valid[order]]


def clustering_profile(network: RecurrenceNetwork) -> ClusteringProfile:
    """Coeficiente de agrupamento local, transitividade e os vértices de maior agrupamento.

    O coeficiente local é a fração dos pares de vizinhos que também são vizinhos
    entre si; fica indefinido (NaN) quando o vértice tem menos de dois vizinhos.
    A transitividade global é ``3 * triângulos / tríades conectadas``. Os
    produtos são feitos sobre matrizes esparsas.
    """
    adjacency = network.adjacency.astype(np.float64)
    degrees = np.asarray(adjacency.sum(axis=1)).ravel()
    # (A^3)_vv = sum_j (A^2)_vj A_jv counts each triangle through v twice.
    diagonal = np.asarray((adjacency @ adjacency).multiply(adjacency).sum(axis=1)).ravel()
    triangles = 0.5 * diagonal

    coefficients = np.full(degrees.size, np.nan)
    pair_counts = degrees * (degrees - 1.0) / 2.0
    defined = degrees >= 2
    coefficients[defined] = triangles[defined] / pair_counts[defined]

    triples = float(pair_counts.sum())
    transitivity = float(3.0 * (triangles.sum() / 3.0) / triples) if triples else 0.0
    return ClusteringProfile(
        coefficients=coefficients,
        transitivity=transitivity,
        top=_top_coefficients(coefficients),
    )
