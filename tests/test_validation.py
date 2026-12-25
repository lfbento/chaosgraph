"""Testes da validação de Markov (spec markov-validation)."""

import numpy as np
import pytest

from chaosgraph.errors import InputError
from chaosgraph.network import build_network, network_from_labels, partition_grid
from chaosgraph.validation import chapman_kolmogorov
from helpers import scenario, two_block_chain


def _periodic_order_one():
    return network_from_labels(np.tile([0, 0, 1, 1], 250_000), lag=1, order=1, dt=1.0)


@scenario("Metades idênticas")
def test_identical_halves_give_equal_cross_validation_errors():
    half = np.tile([0, 1, 2, 1], 3_000)
    network = network_from_labels(np.concatenate([half, half]), lag=1, dt=1.0)
    result = chapman_kolmogorov(network, max_multiple=3)
    assert result.errors_forward == result.errors_backward
    assert any(error > 0 for error in result.errors)


@scenario("Rede de primeira ordem do sistema de Lorenz")
def test_first_order_lorenz_network_is_not_markovian(lorenz_states):
    network = build_network(partition_grid(lorenz_states, divisions=20), lag=20, dt=0.01)
    result = chapman_kolmogorov(network, max_multiple=2)
    assert result.lags == (2,)
    assert result.errors[0] > 2
    assert result.verdict == "não markoviana"


@scenario("Cadeia markoviana")
def test_markov_chain_stays_below_tolerance():
    network = network_from_labels(two_block_chain(1_000_000), lag=1, dt=1.0)
    result = chapman_kolmogorov(network, max_multiple=5)
    assert result.lags == (2, 3, 4, 5)
    assert max(result.errors) <= 1.5
    assert result.verdict == "markoviana"


@scenario("Não markoviana em primeira ordem")
def test_periodic_sequence_fails_at_first_order():
    result = chapman_kolmogorov(_periodic_order_one(), max_multiple=2)
    assert result.lags == (2,)
    assert result.errors[0] > 100
    assert result.total_variation == pytest.approx(0.5, abs=1e-3)


@scenario("Linhas determinísticas")
def test_periodic_sequence_with_order_two_has_deterministic_rows():
    network = network_from_labels(np.tile([0, 0, 1, 1], 250_000), lag=1, order=2, dt=1.0)
    result = chapman_kolmogorov(network, max_multiple=2)
    assert result.errors[0] == 0
    assert result.degrees_of_freedom[0] == 0


@scenario("Veredito em ordem superior")
def test_periodic_sequence_with_order_two_is_markovian():
    network = network_from_labels(np.tile([0, 0, 1, 1], 250_000), lag=1, order=2, dt=1.0)
    result = chapman_kolmogorov(network, max_multiple=5)
    assert result.verdict == "markoviana"
    assert result.first_failed_lag is None
    assert result.recommendation == ""


@scenario("Recomendação de ajuste")
def test_failed_verdict_reports_first_lag_and_recommendation():
    result = chapman_kolmogorov(_periodic_order_one(), max_multiple=2)
    assert result.verdict == "não markoviana"
    assert result.first_failed_lag == 2
    assert "aumentar" in result.recommendation
    assert "Δt" in result.recommendation
    assert "ordem r" in result.recommendation


def test_parameter_validation():
    network = _periodic_order_one()
    with pytest.raises(InputError):
        chapman_kolmogorov(network, max_multiple=1)
    with pytest.raises(InputError):
        chapman_kolmogorov(network, tolerance=0.0)
    with pytest.raises(InputError):
        chapman_kolmogorov(network, min_expected=0.0)
    with pytest.raises(InputError):
        chapman_kolmogorov(np.array([0, 1]))


def test_tolerance_wide_enough_passes():
    result = chapman_kolmogorov(_periodic_order_one(), max_multiple=2, tolerance=1e6)
    assert result.verdict == "markoviana"
    assert result.first_failed_lag is None
