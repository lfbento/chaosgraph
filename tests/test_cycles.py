"""Testes dos ciclos elementares e dos candidatos a órbitas (spec cycle-detection)."""

import numpy as np
import pytest
from scipy import sparse

from chaosgraph.cycles import Cycle, elementary_cycles
from chaosgraph.errors import InputError
from chaosgraph.network import TransitionNetwork, network_from_labels, network_from_transition
from helpers import scenario


def dag_network() -> TransitionNetwork:
    """Rede cujo grafo tem apenas as arestas 0→1 e 1→2.

    Toda cadeia estocástica finita tem um ciclo, então o grafo acíclico só
    existe como rede com linha nula no estado 2, montada diretamente.
    """
    matrix = sparse.csr_matrix([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0]])
    states = np.arange(3)
    return TransitionNetwork(
        labels=states.copy(),
        sample_labels=states.copy(),
        components=states[:, None],
        centroids=None,
        populations=np.ones(3, dtype=int),
        bounds=None,
        lag=1,
        order=1,
        dt=1.0,
        counts=matrix,
        transition=matrix,
        stationary=np.zeros(3),
        dropped_states=np.empty(0, dtype=int),
        dropped_transitions=0,
    )


@scenario("Grafo completo em dois símbolos")
def test_complete_digraph_on_two_symbols():
    network = network_from_transition([[0.5, 0.5], [0.5, 0.5]])
    cycles = elementary_cycles(network, max_length=3)
    assert [cycle.states for cycle in cycles] == [(0,), (1,), (0, 1), (0, 0, 1), (0, 1, 1)]


@scenario("Grafo acíclico")
def test_digraph_without_cycles():
    assert elementary_cycles(dag_network(), max_length=3) == []


@scenario("Ordem por fluxo esperado")
def test_ranking_by_expected_flux():
    network = network_from_transition(
        [[0.0, 1.0, 0.0, 0.0], [0.1, 0.0, 0.9, 0.0], [0.0, 0.0, 0.0, 1.0], [1.0, 0.0, 0.0, 0.0]]
    )
    cycles = elementary_cycles(network, max_length=4)
    assert [cycle.states for cycle in cycles] == [(0, 1, 2, 3), (0, 1)]
    assert cycles[0].probability == pytest.approx(0.9)
    assert cycles[1].probability == pytest.approx(0.1)
    assert cycles[0].expected_flux == pytest.approx(network.stationary[0] * 0.9)
    assert cycles[1].expected_flux == pytest.approx(network.stationary[0] * 0.1)
    assert cycles[0].expected_flux > cycles[1].expected_flux


@scenario("Órbita de período 2 do mapa logístico")
def test_period_two_candidate_of_logistic_map(logistic_series):
    symbols = (logistic_series >= 0.5).astype(np.int64)
    network = network_from_labels(symbols)
    cycles = elementary_cycles(network, max_length=2, points=logistic_series)
    cycle = next(c for c in cycles if c.states == (0, 1))
    assert cycle.candidate.shape == (2, 1)
    assert cycle.candidate[0, 0] == pytest.approx(0.345492, abs=0.001)
    assert cycle.candidate[1, 0] == pytest.approx(0.904508, abs=0.001)
    assert cycle.return_distance is not None and cycle.return_distance >= 0.0


@scenario("Ciclo sem ocorrência nos dados")
def test_cycle_without_occurrence_has_no_candidate():
    labels = [0, 1, 3, 1, 2, 3, 2, 0, 3, 2, 0, 3]
    points = np.arange(12, dtype=float)
    cycles = elementary_cycles(network_from_labels(labels), max_length=3, points=points)
    by_states = {cycle.states: cycle for cycle in cycles}
    assert by_states[(0, 1, 2)].candidate is None
    assert by_states[(0, 1, 2)].return_distance is None
    other = by_states[(0, 3, 2)]
    assert other.return_distance == pytest.approx(3.0)
    np.testing.assert_allclose(np.sort(other.candidate[:, 0]), [5.0, 6.0, 7.0])


def test_max_length_must_be_a_positive_integer():
    network = network_from_transition([[0.5, 0.5], [0.5, 0.5]])
    for invalid in (0, -1, 2.5, "3", None):
        with pytest.raises(InputError, match="max_length"):
            elementary_cycles(network, invalid)


def test_probability_and_flux_follow_the_canonical_start():
    network = network_from_transition([[0.5, 0.5], [0.5, 0.5]])
    cycle = next(c for c in elementary_cycles(network, max_length=3) if c.states == (0, 0, 1))
    assert cycle.probability == pytest.approx(0.125)
    assert cycle.expected_flux == pytest.approx(network.stationary[0] * 0.125)
    assert isinstance(cycle, Cycle)
