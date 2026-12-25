"""Testes da detecção de regimes (spec regime-detection)."""

import numpy as np
import pytest

from chaosgraph.errors import InputError
from chaosgraph.network import build_network, network_from_labels, network_from_transition, partition_grid
from chaosgraph.regimes import (
    detect_regimes,
    infomap_regimes,
    leiden_regimes,
    pcca_plus,
    suggest_regime_count,
)
from helpers import scenario, two_block_chain


@pytest.fixture(scope="module")
def two_block_network():
    return network_from_labels(two_block_chain(1_000_000), lag=1, dt=1.0)


@pytest.fixture(scope="module")
def lorenz_network(lorenz_states):
    return build_network(partition_grid(lorenz_states, divisions=20), lag=20, dt=0.01)


def _blocks_match(labels, count):
    groups = sorted(frozenset(np.flatnonzero(labels == regime).tolist()) for regime in range(count))
    return groups == [frozenset(range(5)), frozenset(range(5, 10))]


@scenario("Cadeia de dois blocos")
def test_two_block_chain_suggests_two_regimes(two_block_network):
    assert suggest_regime_count(two_block_network) == 2


@scenario("Cadeia de mistura rápida")
def test_fast_mixing_chain_suggests_one_regime():
    network = network_from_transition(np.full((10, 10), 0.1), dt=1.0, lag=1)
    assert suggest_regime_count(network) == 1


@scenario("Sistema de Lorenz")
def test_lorenz_network_suggests_two_regimes(lorenz_network):
    assert suggest_regime_count(lorenz_network) == 2


@scenario("Pertencimentos válidos")
def test_pcca_memberships_are_a_simplex(two_block_network):
    result = pcca_plus(two_block_network, 3)
    assert result.method == "pcca"
    assert result.count == 3
    assert result.memberships.shape == (10, 3)
    assert np.all(result.memberships >= 0.0)
    np.testing.assert_allclose(result.memberships.sum(axis=1), 1.0, atol=1e-9)


@scenario("Dois blocos")
def test_pcca_with_two_regimes_recovers_the_blocks(two_block_network):
    result = pcca_plus(two_block_network, 2)
    assert _blocks_match(result.labels, result.count)


@scenario("Lados do atrator de Lorenz")
def test_pcca_matches_lorenz_attractor_sides(lorenz_network):
    result = pcca_plus(lorenz_network, 2)
    x_sign = (lorenz_network.centroids[:, 0] > 0).astype(int)
    agree = max(np.mean(result.labels == x_sign), np.mean(result.labels != x_sign))
    assert agree >= 0.7


@scenario("Dois blocos")
def test_infomap_with_two_communities_recovers_the_blocks(two_block_network):
    result = infomap_regimes(two_block_network, seed=0)
    assert result.method == "infomap"
    assert result.count == 2
    assert _blocks_match(result.labels, result.count)


@scenario("Reprodutibilidade")
def test_infomap_is_reproducible_with_fixed_seed(two_block_network):
    first = infomap_regimes(two_block_network, seed=7)
    second = infomap_regimes(two_block_network, seed=7)
    np.testing.assert_array_equal(first.labels, second.labels)
    assert first.metastability == second.metastability


@scenario("Dois blocos")
def test_leiden_with_two_communities_recovers_the_blocks(two_block_network):
    result = leiden_regimes(two_block_network, seed=0)
    assert result.method == "leiden"
    assert result.count == 2
    assert _blocks_match(result.labels, result.count)


@scenario("Número de regimes insuficiente")
def test_single_regime_is_rejected(two_block_network):
    with pytest.raises(InputError, match="são necessários pelo menos 2 regimes"):
        pcca_plus(two_block_network, 1)
    with pytest.raises(InputError, match="são necessários pelo menos 2 regimes"):
        detect_regimes(two_block_network, count=1)


@scenario("Mais regimes do que modos lentos")
def test_pcca_rejects_more_regimes_than_slow_modes(two_block_network):
    with pytest.raises(InputError, match="o maior número possível de regimes é 4"):
        pcca_plus(two_block_network, 5)


def test_leiden_is_reproducible_with_fixed_seed(two_block_network):
    first = leiden_regimes(two_block_network, seed=3)
    second = leiden_regimes(two_block_network, seed=3)
    np.testing.assert_array_equal(first.labels, second.labels)


def test_detect_regimes_dispatch(two_block_network):
    suggested = detect_regimes(two_block_network, method="pcca", seed=0)
    direct = pcca_plus(two_block_network, suggest_regime_count(two_block_network))
    np.testing.assert_array_equal(suggested.labels, direct.labels)
    assert suggested.metastability == pytest.approx(direct.metastability)
    assert detect_regimes(two_block_network, method="infomap", seed=0).count == 2
    with pytest.raises(InputError, match="desconhecido"):
        detect_regimes(two_block_network, method="dbscan")


def test_count_cannot_exceed_states(two_block_network):
    with pytest.raises(InputError, match="são necessários pelo menos 2 regimes"):
        pcca_plus(two_block_network, 11)


def test_max_regimes_is_respected(two_block_network):
    assert suggest_regime_count(two_block_network, max_regimes=2) == 2
    with pytest.raises(InputError):
        suggest_regime_count(two_block_network, max_regimes=1)
