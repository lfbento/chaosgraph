"""Testes da teoria de caminhos de transição: committors, fluxo e corredores."""

import numpy as np
import pytest
from helpers import scenario

from chaosgraph.errors import AnalysisError, InputError
from chaosgraph.network import network_from_transition
from chaosgraph.tpt import committors, corridors, reactive_flux


def four_state_chain():
    """Cadeia do cenário: P(0→1)=1, P(1→2)=0.9, P(1→0)=0.1, P(2→3)=0.9, P(2→1)=0.1, P(3→2)=1."""
    matrix = np.array(
        [
            [0.0, 1.0, 0.0, 0.0],
            [0.1, 0.0, 0.9, 0.0],
            [0.0, 0.1, 0.0, 0.9],
            [0.0, 0.0, 1.0, 0.0],
        ]
    )
    return network_from_transition(matrix)


@scenario("Cadeia de quatro estados")
def test_committors_four_state_chain():
    result = committors(four_state_chain(), [0], [3])
    expected_forward = [0.0, 0.8901099, 0.9890101, 1.0]
    expected_backward = [1.0, 0.1098901, 0.0109890, 0.0]
    assert np.max(np.abs(result.forward - expected_forward)) < 1e-6
    assert np.max(np.abs(result.backward - expected_backward)) < 1e-6


@scenario("Destino inalcançável")
def test_committors_unreachable_target():
    matrix = np.array(
        [
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 0.5, 0.5],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ]
    )
    network = network_from_transition(matrix)
    with pytest.raises(AnalysisError) as error:
        committors(network, [0], [3])
    assert "2" in str(error.value)


@scenario("Conservação do fluxo")
def test_reactive_flux_conservation():
    flux = reactive_flux(four_state_chain(), [0], [3])
    expected = 0.0048912
    values = [float(flux.net_flux[i, j]) for i, j in [(0, 1), (1, 2), (2, 3)]]
    for value in values:
        assert abs(value - expected) < 1e-6
    assert max(values) - min(values) < 1e-12
    assert float(flux.net_flux[1, 0]) == 0.0
    assert float(flux.net_flux[2, 1]) == 0.0
    assert abs(flux.rate - values[0]) < 1e-12


@scenario("Auto-transições excluídas")
def test_reactive_flux_skips_self_loops():
    matrix = np.array(
        [
            [0.2, 0.8, 0.0],
            [0.0, 0.5, 0.5],
            [0.3, 0.0, 0.7],
        ]
    )
    flux = reactive_flux(network_from_transition(matrix), [0], [2])
    assert np.all(flux.flux.diagonal() == 0.0)
    assert np.all(flux.net_flux.diagonal() == 0.0)
    assert flux.rate > 0.0


@scenario("Duas rotas paralelas")
def test_two_parallel_corridors():
    matrix = np.array(
        [
            [0.0, 0.6, 0.4, 0.0],
            [0.0, 0.0, 0.0, 1.0],
            [0.0, 0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0, 0.0],
        ]
    )
    flux = reactive_flux(network_from_transition(matrix), [0], [3])
    result = corridors(flux, [0], [3])
    assert [item.states for item in result.corridors] == [[0, 1, 3], [0, 2, 3]]
    assert abs(result.corridors[0].capacity - 0.2) < 1e-6
    assert abs(result.corridors[1].capacity - 0.133333) < 1e-6
    assert abs(result.coverage - 1.0) < 1e-6
    assert result.rate == flux.rate


@scenario("Fluxo concentrado em um corredor")
def test_single_corridor():
    matrix = np.array(
        [
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        ]
    )
    flux = reactive_flux(network_from_transition(matrix), [0], [2])
    result = corridors(flux, [0], [2])
    assert len(result.corridors) == 1
    assert result.corridors[0].states == [0, 1, 2]
    assert abs(result.corridors[0].capacity - flux.rate) < 1e-12
    assert abs(result.coverage - 1.0) < 1e-12


@scenario("Conjuntos vazios")
def test_empty_target_set():
    network = four_state_chain()
    with pytest.raises(InputError, match="destino é obrigatório"):
        committors(network, [0], [])
    with pytest.raises(InputError, match="destino é obrigatório"):
        corridors(reactive_flux(network, [0], [3]), [0], [])


def test_committor_boundaries_and_fields():
    result = committors(four_state_chain(), [0], [3])
    assert result.forward[0] == 0.0
    assert result.forward[3] == 1.0
    assert result.backward[0] == 1.0
    assert result.backward[3] == 0.0


def test_zero_stationary_state_blocks_backward_committor():
    matrix = np.array(
        [
            [0.2, 0.8, 0.0],
            [0.0, 0.5, 0.5],
            [0.0, 0.0, 1.0],
        ]
    )
    with pytest.raises(AnalysisError, match="estacionária nula"):
        committors(network_from_transition(matrix), [0], [2])


def test_transition_set_validation():
    network = four_state_chain()
    with pytest.raises(InputError, match="disjuntos"):
        committors(network, [1, 2], [2, 3])
    with pytest.raises(InputError, match="inexistentes"):
        reactive_flux(network, [0], [9])
    with pytest.raises(InputError, match="origem é obrigatório"):
        reactive_flux(network, [], [3])
