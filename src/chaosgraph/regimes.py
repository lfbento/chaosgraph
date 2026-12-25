"""Regimes metaestáveis: contagem sugerida, PCCA+, Infomap e Leiden.

A contagem sugerida vem da lacuna entre escalas de tempo implícitas; os
regimes vêm do PCCA+ sobre os modos lentos ou da detecção de comunidades
(Infomap, Leiden) sobre as contagens de transição.

Os modos lentos do PCCA+ são os autovetores à esquerda de ``P`` (colunas de
``P.T``): é o segundo autovetor de ``P.T`` que separa os dois lados do atrator
de Lorenz com 82% de concordância com o sinal de x, contra 56% do autovetor à
direita — abaixo dos 70% exigidos pela spec. Para cadeias reversíveis as duas
famílias diferem apenas pela ponderação por π e produzem a mesma partição.
"""

from dataclasses import dataclass
import random

import igraph
import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize
from scipy.sparse.linalg import ArpackNoConvergence, eigs

from chaosgraph.errors import InputError
from chaosgraph.network import DENSE_EIGEN_LIMIT, UNITY_TOLERANCE, TransitionNetwork, spectrum


def _positive_int(value, name, label) -> int:
    if isinstance(value, bool) or int(value) != value or int(value) <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro positivo; recebeu {value!r}.")
    return int(value)


def _non_negative_int(value, name, label) -> int:
    if isinstance(value, bool) or int(value) != value or int(value) < 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro não negativo; recebeu {value!r}.")
    return int(value)


def _validate_count(count, network: TransitionNetwork) -> int:
    limit = network.n_states
    if isinstance(count, bool) or int(count) != count or not 2 <= int(count) <= limit:
        raise InputError(
            f"O número de regimes pedido ({count!r}) está fora do intervalo suportado: são necessários "
            f"pelo menos 2 regimes e no máximo um por estado, ou seja, de 2 a {limit}."
        )
    return int(count)


@dataclass(frozen=True)
class RegimeResult:
    """Regimes detectados: rótulo de cada estado, pertencimentos e metaestabilidade."""

    method: str
    count: int
    labels: np.ndarray
    memberships: np.ndarray
    metastability: float


def suggest_regime_count(network: TransitionNetwork, max_regimes: int = 10) -> int:
    """Sugere o número de regimes pela maior lacuna entre escalas de tempo.

    A sugestão é 1 mais a posição (1-based, em ordem decrescente de escala de
    tempo) da maior razão entre escalas consecutivas. Modos que decaem em
    menos de um passo da rede não sustentam regimes e são descartados; sem
    modos lentos a sugestão é 1, e com um único modo é 2.
    """
    max_regimes = _positive_int(max_regimes, "max_regimes", "máximo de regimes")
    if max_regimes < 2:
        raise InputError(
            f"O parâmetro max_regimes (máximo de regimes) deve ser um inteiro maior ou igual a 2; "
            f"recebeu {max_regimes!r}."
        )
    timescales = spectrum(network).timescales
    timescales = timescales[timescales > network.step_time]
    if timescales.size < 2:
        return 1 + int(timescales.size)
    ratios = timescales[:-1] / timescales[1:]
    position = int(np.argmax(ratios[:max_regimes - 1])) + 1
    return 1 + position


def _slow_modes(network: TransitionNetwork, wanted: int):
    """Modos lentos de ``P`` como autovetores à esquerda, na ordem de ``spectrum``."""
    size = network.n_states
    if size <= DENSE_EIGEN_LIMIT:
        values, vectors = np.linalg.eig(network.transition.toarray().T)
    else:
        asked = min(size - 2, max(wanted, 30))
        try:
            values, vectors = eigs(network.transition.T, k=asked, which="LM", v0=np.ones(size))
        except ArpackNoConvergence:
            values, vectors = np.linalg.eig(network.transition.toarray().T)
    order = np.argsort(-np.abs(values))
    values = values[order]
    vectors = vectors[:, order]
    real_slow = (
        (np.abs(values.imag) < 1e-9)
        & (values.real > 0)
        & (values.real < 1.0 - UNITY_TOLERANCE)
    )
    indices = np.flatnonzero(real_slow)
    available = int(indices.size)
    indices = indices[:wanted]
    return np.real(vectors[:, indices]), available


def _metastability(network: TransitionNetwork, memberships: np.ndarray) -> float:
    """Σ_c ⟨y_c, P y_c⟩_π / ⟨y_c, e⟩_π sobre as colunas de ``memberships``."""
    pi = network.stationary
    drift = network.transition @ memberships
    num = (pi[:, None] * memberships * drift).sum(axis=0)
    den = (pi[:, None] * memberships).sum(axis=0)
    return float(np.divide(num, den, out=np.zeros_like(num), where=den > 0).sum())


def _simplex_start(basis: np.ndarray, count: int) -> np.ndarray:
    """Simplexo inicial factível: âncoras mais distantes da nuvem de estados."""
    coords = basis[:, 1:]
    n = basis.shape[0]
    anchors = [int(np.argmax(np.einsum("ij,ij->i", coords, coords)))]
    dist = np.linalg.norm(coords - coords[anchors[0]], axis=1)
    for _ in range(count - 1):
        nxt = int(np.argmax(dist))
        anchors.append(nxt)
        dist = np.minimum(dist, np.linalg.norm(coords - coords[nxt], axis=1))
    target = np.zeros((n, count - 1))
    for column in range(count - 1):
        target[anchors[column], column] = 1.0
    free, *_ = np.linalg.lstsq(basis, target, rcond=None)
    return free


def _optimized_memberships(network: TransitionNetwork, basis: np.ndarray, count: int) -> np.ndarray:
    """Maximiza a metaestabilidade sobre as combinações lineares da base, com χ ≥ 0 e linhas em 1."""
    pi = network.stationary
    transition = network.transition

    def unpack(free):
        # Last column of the transform keeps every membership row summing to 1.
        transform = np.zeros((count, count))
        transform[:, :count - 1] = free.reshape(count, count - 1)
        transform[0, count - 1] = 1.0
        transform[:, count - 1] -= transform[:, :count - 1].sum(axis=1)
        return transform

    def objective(free):
        chi = basis @ unpack(free)
        drift = transition @ chi
        num = (pi[:, None] * chi * drift).sum(axis=0)
        den = (pi[:, None] * chi).sum(axis=0)
        with np.errstate(divide="ignore", invalid="ignore"):
            terms = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
        return -float(terms.sum())

    def feasible(free):
        return (basis @ unpack(free)).ravel()

    result = minimize(
        objective,
        _simplex_start(basis, count).ravel(),
        method="SLSQP",
        constraints=[{"type": "ineq", "fun": feasible}],
        options={"maxiter": 200, "ftol": 1e-10},
    )
    chi = basis @ unpack(result.x)
    chi = np.clip(chi, 0.0, None)
    chi /= chi.sum(axis=1, keepdims=True)
    return chi


def pcca_plus(network: TransitionNetwork, count: int) -> RegimeResult:
    """Regimes por PCCA+: pertencimentos na combinação dos modos lentos de ``P``.

    Com k = 2 usa a solução fechada do segundo modo lento; com k maior
    maximiza a metaestabilidade por SLSQP a partir de um simplex inicial. Os
    modos lentos são os autovetores à esquerda de ``P`` (ver docstring do
    módulo): só eles separam os lados do atrator de Lorenz acima de 70%.
    """
    count = _validate_count(count, network)
    modes, available = _slow_modes(network, count - 1)
    if count - 1 > available:
        raise InputError(
            f"O PCCA+ combina 1 mais os modos lentos da rede: com {available} modos lentos, o maior número "
            f"possível de regimes é {available + 1}; foi pedido {count}."
        )
    if count == 2:
        psi = modes[:, 0]
        chi = (psi.max() - psi) / (psi.max() - psi.min())
        memberships = np.column_stack([chi, 1.0 - chi])
    else:
        basis = np.column_stack([np.ones(network.n_states), modes])
        memberships = _optimized_memberships(network, basis, count)
    labels = np.argmax(memberships, axis=1).astype(np.int64)
    return RegimeResult(
        method="pcca",
        count=count,
        labels=labels,
        memberships=memberships,
        metastability=_metastability(network, memberships),
    )


def _community_graph(network: TransitionNetwork):
    """Grafo dirigido do igraph com as contagens de transição sem auto-transições."""
    rows, cols = network.counts.nonzero()
    keep = rows != cols
    rows, cols = rows[keep], cols[keep]
    weights = np.asarray(network.counts[rows, cols]).ravel()
    graph = igraph.Graph(
        n=network.n_states, edges=list(zip(rows.tolist(), cols.tolist())), directed=True
    )
    return graph, weights


def _community_result(network: TransitionNetwork, method: str, labels: np.ndarray) -> RegimeResult:
    count = int(labels.max()) + 1
    memberships = np.zeros((labels.size, count))
    memberships[np.arange(labels.size), labels] = 1.0
    return RegimeResult(
        method=method,
        count=count,
        labels=labels,
        memberships=memberships,
        metastability=_metastability(network, memberships),
    )


def infomap_regimes(network: TransitionNetwork, seed: int = 0) -> RegimeResult:
    """Regimes por Infomap: compressão de caminhadas aleatórias dirigidas pelo fluxo."""
    seed = _non_negative_int(seed, "seed", "semente")
    graph, weights = _community_graph(network)
    igraph.set_random_number_generator(random.Random(seed))
    partition = graph.community_infomap(edge_weights=weights)
    labels = np.asarray(partition.membership, dtype=np.int64)
    return _community_result(network, "infomap", labels)


def leiden_regimes(network: TransitionNetwork, seed: int = 0) -> RegimeResult:
    """Regimes por Leiden: modularidade dirigida sobre as contagens de transição."""
    seed = _non_negative_int(seed, "seed", "semente")
    graph, weights = _community_graph(network)
    igraph.set_random_number_generator(random.Random(seed))
    partition = graph.community_leiden(objective_function="modularity", weights=weights)
    labels = np.asarray(partition.membership, dtype=np.int64)
    return _community_result(network, "leiden", labels)


def detect_regimes(network: TransitionNetwork, method: str = "pcca", count=None, seed: int = 0) -> RegimeResult:
    """Detecta os regimes pelo método escolhido; sem ``count``, sugere a contagem."""
    if method == "pcca":
        if count is None:
            count = suggest_regime_count(network)
        return pcca_plus(network, count)
    if method == "infomap":
        if count is not None:
            _validate_count(count, network)
        return infomap_regimes(network, seed=seed)
    if method == "leiden":
        if count is not None:
            _validate_count(count, network)
        return leiden_regimes(network, seed=seed)
    raise InputError(f"Método de detecção desconhecido: {method!r}; use 'pcca', 'infomap' ou 'leiden'.")
