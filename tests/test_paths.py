"""Testes dos caminhos ótimos e da decodificação de Viterbi."""

import dataclasses
import math

import numpy as np
import pytest
from helpers import scenario

from chaosgraph.errors import AnalysisError, InputError
from chaosgraph.network import network_from_transition
from chaosgraph.paths import most_probable_path, shortest_time_path, viterbi_decode


def chain_with_loops(rows):
    """Completa cada linha da matriz com auto-transições para somar 1."""
    matrix = np.asarray(rows, dtype=float)
    for state in range(matrix.shape[0]):
        matrix[state, state] += 1.0 - matrix[state].sum()
    return matrix


def four_state_network(dt: float = 1.0):
    """Cadeia do cenário de rota ótima: P(0→1)=0.5, P(0→2)=0.5, P(1→3)=0.9, P(2→3)=0.8."""
    matrix = chain_with_loops(
        [
            [0.0, 0.5, 0.5, 0.0],
            [0.0, 0.0, 0.0, 0.9],
            [0.0, 0.0, 0.0, 0.8],
            [0.0, 0.0, 0.0, 0.0],
        ]
    )
    matrix[3, 3] = 1.0
    return network_from_transition(matrix, dt=dt)


@scenario("Rota ótima em uma cadeia de quatro estados")
def test_most_probable_route():
    result = most_probable_path(four_state_network(), [0], [3])
    assert result.states == [0, 1, 3]
    assert abs(result.probability - 0.45) < 1e-12
    assert abs(result.cost - (-math.log(0.45))) < 1e-12
    assert result.total_time == 2.0


@scenario("Destino inalcançável")
def test_unreachable_target():
    matrix = chain_with_loops([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    network = network_from_transition(matrix)
    with pytest.raises(AnalysisError, match="inalcançável a partir da origem"):
        most_probable_path(network, [0], [2])
    with pytest.raises(AnalysisError, match="inalcançável a partir da origem"):
        shortest_time_path(network, [0], [2])


@scenario("Atalho de baixa probabilidade")
def test_shortest_time_route():
    matrix = chain_with_loops(
        [
            [0.0, 0.9, 0.0, 0.1],
            [0.0, 0.0, 0.9, 0.0],
            [0.0, 0.0, 0.0, 0.9],
            [0.0, 0.0, 0.0, 0.0],
        ]
    )
    matrix[3, 3] = 1.0
    network = network_from_transition(matrix, dt=0.01, lag=1)
    fast = shortest_time_path(network, [0], [3])
    assert fast.states == [0, 3]
    assert fast.total_time == pytest.approx(0.01)
    assert abs(fast.probability - 0.1) < 1e-12
    assert most_probable_path(network, [0], [3]).states == [0, 1, 2, 3]


@scenario("Observações sem ruído")
def test_viterbi_without_noise():
    matrix = np.array(
        [
            [0.8, 0.1, 0.1],
            [0.1, 0.8, 0.1],
            [0.1, 0.1, 0.8],
        ]
    )
    network = dataclasses.replace(
        network_from_transition(matrix), centroids=np.array([[0.0], [3.0], [6.0]])
    )
    rng = np.random.default_rng(0)
    steps = 1000
    chain = np.zeros(steps, dtype=np.int64)
    draws = rng.random(steps - 1)
    for step in range(1, steps):
        chain[step] = int(np.searchsorted(np.cumsum(matrix[chain[step - 1]]), draws[step - 1]))
    observations = network.centroids[chain]
    decoded = viterbi_decode(
        network, observations, noise_variance=0.0, state_variances=np.full(3, 0.25)
    )
    assert np.array_equal(decoded, chain)


@scenario("Vantagem sobre a decisão sem memória")
def test_viterbi_beats_memoryless():
    matrix = np.array([[0.95, 0.05], [0.05, 0.95]])
    network = dataclasses.replace(network_from_transition(matrix), centroids=np.array([[0.0], [1.0]]))
    rng = np.random.default_rng(0)
    steps = 100_000
    chain = np.zeros(steps, dtype=np.int64)
    chain[1:] = np.cumsum(rng.random(steps - 1) >= 0.95) % 2
    observations = chain + rng.normal(0.0, 1.0, steps)
    decoded = viterbi_decode(network, observations, noise_variance=1.0)
    memoryless = (observations > 0.5).astype(np.int64)
    viterbi_errors = float(np.mean(decoded != chain))
    memoryless_errors = float(np.mean(memoryless != chain))
    assert viterbi_errors < memoryless_errors


@scenario("Origem e destino sobrepostos")
def test_overlapping_endpoints():
    with pytest.raises(InputError, match="disjuntos"):
        most_probable_path(four_state_network(), [1, 2], [2, 3])


def test_lexicographic_tie_break():
    matrix = chain_with_loops(
        [
            [0.0, 0.5, 0.5, 0.0],
            [0.0, 0.0, 0.0, 0.5],
            [0.0, 0.0, 0.0, 0.5],
            [0.0, 0.0, 0.0, 0.0],
        ]
    )
    matrix[3, 3] = 1.0
    network = network_from_transition(matrix)
    assert most_probable_path(network, [0], [3]).states == [0, 1, 3]
    assert shortest_time_path(network, [0], [3]).states == [0, 1, 3]


def test_endpoint_validation():
    network = four_state_network()
    with pytest.raises(InputError, match="origem é obrigatório"):
        most_probable_path(network, [], [3])
    with pytest.raises(InputError, match="destino é obrigatório"):
        most_probable_path(network, [0], [])
    with pytest.raises(InputError, match="inexistentes"):
        most_probable_path(network, [0], [9])
    with pytest.raises(InputError, match="disjuntos"):
        shortest_time_path(network, [2], [2])


def test_viterbi_validation():
    matrix = np.array([[0.9, 0.1], [0.1, 0.9]])
    network = dataclasses.replace(network_from_transition(matrix), centroids=np.array([[0.0], [1.0]]))
    with pytest.raises(InputError, match="maior que zero"):
        viterbi_decode(network, np.zeros((3, 1)))
    with pytest.raises(InputError, match="dimensões"):
        viterbi_decode(network, np.zeros((3, 2)), noise_variance=1.0)
    with pytest.raises(InputError, match="vazia"):
        viterbi_decode(network, np.zeros((0, 1)), noise_variance=1.0)
    with pytest.raises(InputError, match="por estado"):
        viterbi_decode(network, np.zeros((3, 1)), noise_variance=1.0, state_variances=np.ones(5))
