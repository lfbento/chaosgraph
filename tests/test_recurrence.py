"""Testes da rede de recorrência (spec recurrence-network)."""

import numpy as np
import pytest
import scipy.sparse as sp

from chaosgraph.errors import InputError
from chaosgraph.recurrence import clustering_profile, recurrence_network
from helpers import scenario


def edge_set(adjacency) -> set[tuple[int, int]]:
    upper = sp.triu(adjacency, k=1).tocoo()
    return {(int(i), int(j)) for i, j in zip(upper.row, upper.col)}


@pytest.fixture(scope="module")
def lorenz_recurrence(lorenz_states):
    return recurrence_network(lorenz_states[:4000])


@scenario("Pontos em linha")
def test_line_points_edges():
    network = recurrence_network([0, 1, 5, 6], epsilon=1.5)
    assert edge_set(network.adjacency) == {(0, 1), (2, 3)}
    adjacency = network.adjacency
    assert isinstance(adjacency, sp.csr_matrix)
    assert adjacency.shape == (4, 4)
    assert (adjacency.diagonal() == 0).all()
    np.testing.assert_array_equal(adjacency.toarray(), adjacency.toarray().T)
    assert set(np.unique(adjacency.data)) <= {1}
    assert network.epsilon == 1.5
    assert network.density == pytest.approx(2 / 6)
    assert network.stride == 1
    assert network.theiler_window == 0
    np.testing.assert_array_equal(network.times, [0, 1, 2, 3])


@scenario("Janela de Theiler")
def test_theiler_window_removes_consecutive_pairs():
    network = recurrence_network([0, 1, 5, 6], epsilon=1.5, theiler_window=1)
    # both close pairs are consecutive in time: |Δt| = 1 is not greater than 1
    assert network.adjacency.nnz == 0
    assert network.density == 0.0
    np.testing.assert_array_equal(network.times, [0, 1, 2, 3])


@scenario("Densidade alvo")
def test_automatic_epsilon_hits_target_density(lorenz_recurrence):
    assert 0.015 <= lorenz_recurrence.density <= 0.025
    assert lorenz_recurrence.epsilon > 0


@scenario("Triângulo e caminho")
def test_triangle_and_path_clustering():
    points = [[0.0, 0.0], [1.0, 0.0], [0.5, 1.0], [10.0, 0.0], [11.0, 0.0], [12.0, 0.0]]
    network = recurrence_network(points, epsilon=1.5)
    assert edge_set(network.adjacency) == {(0, 1), (0, 2), (1, 2), (3, 4), (4, 5)}
    profile = clustering_profile(network)
    np.testing.assert_allclose(profile.coefficients[:3], 1.0)
    assert profile.coefficients[4] == 0.0
    # 3 e 5 têm um único vizinho: coeficiente indefinido (valor nulo)
    assert np.isnan(profile.coefficients[3]) and np.isnan(profile.coefficients[5])
    assert [index for index, _ in profile.top] == [0, 1, 2, 4]
    assert profile.transitivity == pytest.approx(0.75)


@scenario("Vértice com um único vizinho")
def test_vertex_with_fewer_than_two_neighbours_is_undefined():
    network = recurrence_network([0, 1, 5, 6, 100], epsilon=1.5)
    assert edge_set(network.adjacency) == {(0, 1), (2, 3)}
    profile = clustering_profile(network)
    # 0 a 3 têm um vizinho só e 4 não tem nenhum: nenhum coeficiente definido
    assert np.all(np.isnan(profile.coefficients))
    assert profile.top == []
    assert profile.transitivity == 0.0


@scenario("Sistema de Lorenz")
def test_lorenz_clustering_profile(lorenz_recurrence):
    profile = clustering_profile(lorenz_recurrence)
    assert profile.coefficients.shape == (4000,)
    assert 0.0 <= profile.transitivity <= 1.0
    assert len(profile.top) == 20
    coefficients = [coefficient for _, coefficient in profile.top]
    assert coefficients == sorted(coefficients, reverse=True)
    for index, coefficient in profile.top:
        assert 0 <= index < 4000
        assert profile.coefficients[index] == coefficient
    sample_times = lorenz_recurrence.times[[index for index, _ in profile.top]]
    assert np.all((sample_times >= 0) & (sample_times < 4000))


def test_max_vertices_subsamples_automatically():
    points = np.linspace(0.0, 10.0, 500)
    network = recurrence_network(points, epsilon=0.5, max_vertices=50)
    assert network.stride == 10
    assert network.times.size == 50
    np.testing.assert_array_equal(network.times, np.arange(0, 500, 10))


def test_invalid_parameters_raise_input_error():
    with pytest.raises(InputError, match="raio de recorrência"):
        recurrence_network([0, 1, 2], epsilon=0)
    with pytest.raises(InputError, match="janela de Theiler"):
        recurrence_network([0, 1, 2], theiler_window=-1)
    with pytest.raises(InputError, match="densidade alvo"):
        recurrence_network([0, 1, 2], target_density=1.5)
    with pytest.raises(InputError, match="passo de subamostragem"):
        recurrence_network([0, 1, 2], stride=0)
    with pytest.raises(InputError, match="pelo menos 2 pontos"):
        recurrence_network([0.0], epsilon=1.0)
    with pytest.raises(InputError, match="menos de 2 pontos"):
        recurrence_network(np.arange(10.0), epsilon=1.0, stride=20)
