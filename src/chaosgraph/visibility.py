"""Grafos de visibilidade de uma série temporal univariada.

Cada amostra é um vértice e duas amostras ``i < j`` são vizinhas quando nenhuma
intermediária bloqueia a visão: por ficar estritamente acima do segmento de reta
que liga ``(i, x_i)`` a ``(j, x_j)`` no grafo natural (NVG), ou por ficar
estritamente acima de ambos os valores no grafo horizontal (HVG). Amostras
consecutivas são sempre vizinhas. A construção varre para a direita a partir de
cada ponto, com poda pelo máximo do sufixo, em vez de comparar todos os pares.
"""

import math
from itertools import permutations

import numpy as np
from scipy.sparse import csr_matrix, issparse

from chaosgraph.embedding import validate_series
from chaosgraph.errors import InputError

KINDS = ("nvg", "hvg")

# Upper triangle of the 4x4 adjacency matrix in row-major order.
_MOTIF_PAIRS = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
_MOTIF_PERMUTATIONS = tuple(permutations(range(4)))


def _check_kind(kind) -> str:
    if kind not in KINDS:
        raise InputError(f"O tipo de grafo deve ser 'nvg' ou 'hvg'; recebeu {kind!r}.")
    return kind


def _suffix_maxima(x):
    """Suffix maximums: element k is the maximum of x[k:]."""
    suffix = [0.0] * len(x)
    running = -math.inf
    for index in range(len(x) - 1, -1, -1):
        value = x[index]
        if value > running:
            running = value
        suffix[index] = running
    return suffix


def _hvg_right_edges(x):
    """Pairs (i, j), i < j, joined by horizontal visibility.

    A candidate j is visible while it exceeds the running maximum of the
    intermediates and that maximum stays below the origin value. The scan stops
    when the running maximum reaches the origin value, or when the suffix
    maximum shows no remaining candidate can exceed the running maximum.
    """
    suffix = _suffix_maxima(x)
    n = len(x)
    left, right = [], []
    for i in range(n - 1):
        origin = x[i]
        maximum = -math.inf
        for j in range(i + 1, n):
            value = x[j]
            if value > maximum and maximum < origin:
                left.append(i)
                right.append(j)
            if value > maximum:
                maximum = value
            if maximum >= origin or suffix[j] <= maximum:
                break
    return left, right


def _nvg_right_edges(x):
    """Pairs (i, j), i < j, joined by natural visibility.

    A candidate j is visible while the slope from i to j exceeds the running
    maximum slope. The scan stops when the best slope any remaining point could
    offer no longer exceeds that maximum.
    """
    suffix = _suffix_maxima(x)
    n = len(x)
    left, right = [], []
    for i in range(n - 1):
        origin = x[i]
        slope_max = -math.inf
        for j in range(i + 1, n):
            distance = j - i
            slope = (x[j] - origin) / distance
            if slope > slope_max:
                left.append(i)
                right.append(j)
                slope_max = slope
            # Best slope a point at j + 1 or later could offer; a negative
            # numerator makes the bound approach zero from below.
            best = max(suffix[j] - origin, 0.0) / (distance + 1)
            if slope_max >= best:
                break
    return left, right


def _right_edges(x, kind):
    return _nvg_right_edges(x) if kind == "nvg" else _hvg_right_edges(x)


def visibility_graph(series, kind: str = "nvg") -> csr_matrix:
    """Grafo de visibilidade da série, como matriz esparsa simétrica 0/1.

    ``kind="nvg"`` constrói o grafo de visibilidade natural e ``kind="hvg"`` o
    grafo de visibilidade horizontal. Não há laços e o peso de cada aresta é 1.
    """
    values = validate_series(series)
    kind = _check_kind(kind)
    left, right = _right_edges(values.tolist(), kind)
    n = values.size
    rows = np.fromiter(left + right, dtype=np.int64, count=2 * len(left))
    cols = np.fromiter(right + left, dtype=np.int64, count=2 * len(left))
    data = np.ones(rows.size, dtype=np.int8)
    return csr_matrix((data, (rows, cols)), shape=(n, n))


def directed_degrees(series, kind: str = "hvg") -> tuple[np.ndarray, np.ndarray]:
    """Graus de saída e de entrada do grafo de visibilidade dirigido.

    O grau de saída conta os vizinhos posteriores de cada amostra e o de entrada
    os vizinhos anteriores; os dois somados dão o grau no grafo não dirigido.
    """
    values = validate_series(series)
    kind = _check_kind(kind)
    left, right = _right_edges(values.tolist(), kind)
    n = values.size
    sources = np.fromiter(left, dtype=np.int64, count=len(left))
    targets = np.fromiter(right, dtype=np.int64, count=len(right))
    out_degrees = np.bincount(sources, minlength=n).astype(np.int64)
    in_degrees = np.bincount(targets, minlength=n).astype(np.int64)
    return out_degrees, in_degrees


def degree_distribution(graph: csr_matrix) -> tuple[np.ndarray, np.ndarray]:
    """Distribuição dos graus: valores de grau e frequência de cada um."""
    if not issparse(graph) or graph.shape[0] != graph.shape[1] or graph.shape[0] == 0:
        raise InputError("O grafo deve ser uma matriz esparsa quadrada e não vazia.")
    degrees = np.asarray(graph.sum(axis=1)).ravel().astype(np.int64)
    values, counts = np.unique(degrees, return_counts=True)
    return values, counts / degrees.size


def irreversibility(series) -> float:
    """Divergência de Kullback-Leibler entre os graus de saída e de entrada.

    Calculada sobre o HVG dirigido: soma de ``p_out(d) * log(p_out(d) /
    p_in(d))`` nos graus presentes nas duas distribuições; graus com contagem
    zero numa delas são ignorados.
    """
    out_degrees, in_degrees = directed_degrees(series, kind="hvg")
    out_values, out_counts = np.unique(out_degrees, return_counts=True)
    in_values, in_counts = np.unique(in_degrees, return_counts=True)
    in_frequency = {int(d): c for d, c in zip(in_values, in_counts)}
    total = float(out_degrees.size)
    divergence = 0.0
    for degree, count in zip(out_values, out_counts):
        other = in_frequency.get(int(degree))
        if other is None:
            continue
        p_out = count / total
        p_in = other / total
        divergence += p_out * math.log(p_out / p_in)
    return divergence


def _window_motif(window, kind) -> str:
    """Canonical class of the visibility graph induced by four samples.

    The canonical form is the lexicographically smallest upper-triangular
    adjacency string over the 24 relabelings of the window vertices.
    """
    adjacency = [[False] * 4 for _ in range(4)]
    for a in range(3):
        for b in range(a + 1, 4):
            visible = True
            for k in range(a + 1, b):
                if kind == "hvg":
                    blocked = window[k] >= min(window[a], window[b])
                else:
                    line = window[a] + (window[b] - window[a]) * (k - a) / (b - a)
                    blocked = window[k] >= line
                if blocked:
                    visible = False
                    break
            if visible:
                adjacency[a][b] = adjacency[b][a] = True
    canonical = None
    for perm in _MOTIF_PERMUTATIONS:
        bits = "".join("1" if adjacency[perm[a]][perm[b]] else "0" for a, b in _MOTIF_PAIRS)
        if canonical is None or bits < canonical:
            canonical = bits
    return canonical


def motif_profile(series, kind: str = "hvg") -> dict[str, float]:
    """Frequência de cada classe de isomorfismo nas janelas de 4 amostras.

    Para cada janela de 4 amostras consecutivas, computa-se o grafo de
    visibilidade induzido pelos 4 pontos e leva-se à classe canônica (string de
    adjacência sobre as 24 permutações). O resultado mapeia cada classe à sua
    frequência, que soma 1.
    """
    values = validate_series(series)
    kind = _check_kind(kind)
    if values.size < 4:
        raise InputError(
            f"A série deve ter pelo menos 4 valores para o perfil de motifs; recebeu {values.size}."
        )
    x = values.tolist()
    counts: dict[str, int] = {}
    windows = values.size - 3
    for start in range(windows):
        key = _window_motif(x[start : start + 4], kind)
        counts[key] = counts.get(key, 0) + 1
    return {key: count / windows for key, count in sorted(counts.items())}

def motif_excess(series, kind: str = "hvg", n_surrogates: int = 19, seed: int | None = 0) -> float:
    """Excesso de motifs sobre séries embaralhadas.

    Metade da soma das diferenças absolutas entre o perfil de motifs observado
    e o perfil médio de ``n_surrogates`` permutações aleatórias dos valores da
    mesma série. Fica em [0, 1] e é zero quando o perfil observado coincide com
    a média das permutações. As permutações usam ``seed`` para reprodutibilidade.
    """
    values = validate_series(series)
    kind = _check_kind(kind)
    if isinstance(n_surrogates, bool) or not isinstance(n_surrogates, (int, np.integer)) or int(n_surrogates) <= 0:
        raise InputError(
            f"O parâmetro n_surrogates (número de permutações) deve ser um inteiro positivo; recebeu {n_surrogates!r}."
        )
    n_surrogates = int(n_surrogates)
    observed = motif_profile(values, kind)
    keys = set(observed)
    totals: dict[str, float] = {}
    rng = np.random.default_rng(seed)
    for _ in range(n_surrogates):
        profile = motif_profile(values[rng.permutation(values.size)], kind)
        for key, frequency in profile.items():
            keys.add(key)
            totals[key] = totals.get(key, 0.0) + frequency
    return 0.5 * sum(abs(observed.get(key, 0.0) - totals.get(key, 0.0) / n_surrogates) for key in keys)
