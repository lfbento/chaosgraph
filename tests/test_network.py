"""Testes da rede de transições (spec transition-network)."""

import math

import networkx as nx
import numpy as np
import pytest

from chaosgraph.errors import InputError
from chaosgraph.network import (
    build_network,
    edge_weights,
    network_from_labels,
    network_from_transition,
    partition_grid,
    partition_kmeans,
    spectrum,
    split_cells,
    write_graphml,
)
from helpers import scenario, two_block_chain


@scenario("Duas regiões ocupadas")
def test_grid_partition_keeps_occupied_cells():
    points = np.repeat([[0.1, 0.1], [0.9, 0.9]], 100, axis=0)
    partition = partition_grid(points, divisions=2)
    assert partition.n_states == 2
    np.testing.assert_allclose(np.sort(partition.centroids, axis=0), np.array([[0.1, 0.1], [0.9, 0.9]]), atol=1e-12)
    np.testing.assert_array_equal(np.sort(partition.populations), [100, 100])


@scenario("Duas nuvens separadas")
def test_kmeans_partition_recovers_blobs():
    points = np.repeat([[0.0, 0.0], [5.0, 5.0]], 100, axis=0)
    partition = partition_kmeans(points, clusters=2, seed=0)
    assert partition.n_states == 2
    np.testing.assert_allclose(np.sort(partition.centroids, axis=0), np.array([[0.0, 0.0], [5.0, 5.0]]), atol=1e-12)


@scenario("Grade em quatro dimensões")
def test_grid_partition_rejects_high_dimensions():
    with pytest.raises(InputError, match="k-means"):
        partition_grid(np.zeros((10, 4)), divisions=2)


@scenario("Contagem com defasagem 1")
def test_transition_counts_with_lag_one():
    network = network_from_labels([0, 0, 1, 1, 1, 0], lag=1, dt=1.0)
    np.testing.assert_allclose(network.transition.toarray(), [[1 / 2, 1 / 2], [1 / 3, 2 / 3]])


@scenario("Contagem com defasagem 2")
def test_transition_counts_with_lag_two():
    network = network_from_labels([0, 0, 1, 1, 1, 0], lag=2, dt=1.0)
    np.testing.assert_allclose(network.transition.toarray(), [[0.0, 1.0], [0.5, 0.5]])


@scenario("Grafo de De Bruijn de ordem 2")
def test_higher_order_network_uses_grams():
    network = network_from_labels([0, 1, 0, 0, 1], lag=1, order=2, dt=1.0)
    assert network.n_states == 3
    assert sorted(map(tuple, network.components.tolist())) == [(0, 0), (0, 1), (1, 0)]
    transition = network.transition.toarray()
    assert np.all((transition == 0.0) | (transition == 1.0))
    np.testing.assert_allclose(network.transition.sum(axis=1), 1.0)


def test_state_without_outgoing_transitions_is_removed_and_listed():
    network = network_from_labels([0, 1, 0, 2], lag=1, dt=1.0)
    assert network.dropped_states.tolist() == [2]
    assert network.n_states == 2
    np.testing.assert_allclose(network.transition.toarray(), [[0.0, 1.0], [1.0, 0.0]])
    assert network.dropped_transitions == 1


@scenario("Medida invariante do mapa logístico")
def test_stationary_distribution_of_logistic_map(logistic_series):
    network = build_network(partition_grid(logistic_series, divisions=20), lag=1, dt=1.0)
    lower = network.bounds[:, 0, 0]
    upper = network.bounds[:, 0, 1]
    exact = (2.0 / math.pi) * (np.arcsin(np.sqrt(upper)) - np.arcsin(np.sqrt(lower)))
    np.testing.assert_allclose(network.stationary, exact, atol=0.01)


@scenario("Modo lento em cadeia de dois blocos")
def test_slow_mode_of_two_block_chain():
    network = network_from_labels(two_block_chain(), lag=1, dt=1.0)
    modes = spectrum(network)
    assert modes.slow_values[0] > 0.9
    assert modes.timescales[0] > 10


@scenario("Peso logarítmico")
def test_probability_edge_weights():
    network = network_from_labels([0, 0, 1, 1, 0], lag=1, dt=1.0)
    dense = edge_weights(network, "probability").toarray()
    assert dense[0, 1] == pytest.approx(math.log(2.0), abs=1e-12)
    assert dense[1, 0] == pytest.approx(math.log(2.0), abs=1e-12)
    chain = edge_weights(network_from_labels([0, 1, 2, 0, 1, 2], lag=1), "probability")
    assert chain.nnz == 3
    assert chain.toarray()[0, 2] == 0.0  # aresta inexistente nem é armazenada


@scenario("Peso de tempo")
def test_time_edge_weights():
    network = network_from_labels([0] * 6 + [1] * 6, lag=5, dt=0.01)
    weights = edge_weights(network, "time").toarray()
    assert np.all(weights[network.transition.nonzero()] == pytest.approx(0.05))


@scenario("Dois ramos na mesma célula")
def test_split_cell_with_two_branches():
    points = [(0.5, 0.5)]
    points += [(-0.5, y) for y in np.arange(0.5, 9.6, 1.0)]
    points += [(-0.5, 10.5)]
    points += [(x, 10.5) for x in np.arange(0.5, 9.6, 1.0)]
    points += [(9.5, 9.5)]
    points = np.asarray(points)
    labels = np.array([0] + [1] * (len(points) - 2) + [0])
    network = network_from_labels(labels, lag=1, dt=1.0)
    report = split_cells(network, points)
    assert report.split_states.tolist() == [0]
    assert report.max_step == pytest.approx(1.0)
    edges = {tuple(edge) for edge in report.risk_edges}
    assert (0, 1) in edges and (1, 0) in edges


@scenario("Estado compacto")
def test_compact_state_is_not_split():
    points = np.array([[0.0, 0.0], [0.5, 0.0], [1.0, 0.0], [1.5, 0.0]])
    labels = np.zeros(4, dtype=int)
    network = network_from_labels(labels, lag=1, dt=1.0)
    report = split_cells(network, points)
    assert report.split_states.size == 0
    assert report.risk_edges.size == 0


def test_network_from_explicit_matrix():
    network = network_from_transition([[0.9, 0.1], [0.2, 0.8]], dt=2.0, lag=3)
    assert network.n_states == 2
    assert network.step_time == 6.0
    np.testing.assert_allclose(network.stationary, [2 / 3, 1 / 3])
    with pytest.raises(InputError, match="somar 1"):
        network_from_transition([[0.9, 0.2], [0.2, 0.8]])


def test_graphml_export_roundtrip(tmp_path):
    network = network_from_labels([0, 0, 1, 1, 1, 0], lag=1, dt=1.0)
    path = tmp_path / "network.graphml"
    write_graphml(network, path, regimes=np.array([0, 1]))
    graph = nx.read_graphml(path)
    assert graph.nodes["0"]["regime"] == 0
    assert graph.nodes["1"]["stationary"] == pytest.approx(3 / 5)
    assert graph.edges["0", "1"]["probability"] == pytest.approx(1 / 2)
