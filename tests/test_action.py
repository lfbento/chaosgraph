"""Testes do estudo da lei de ação (spec action-study)."""

import math

import numpy as np
import pytest

from chaosgraph.action import (
    PairMetrics,
    build_study_network,
    nearest_states,
    neighborhoods_family,
    pair_metrics,
    quasipotential_barrier,
    regress_pairs,
    run_action_study,
    targets_family,
)
from chaosgraph.errors import InputError
from chaosgraph.network import build_network, network_from_transition, partition_grid
from helpers import scenario


def make_metric(action, rate):
    return PairMetrics(
        sources=(0,),
        targets=(1,),
        action=action,
        steps=1,
        rate=rate,
        normalized_rate=rate,
        gap=math.log(rate) + action,
        valid=True,
        reason=None,
    )


def cycle_network(size):
    matrix = np.zeros((size, size))
    for index in range(size):
        matrix[index, index] = 0.5
        matrix[index, (index + 1) % size] = 0.5
    return network_from_transition(matrix)


@scenario("Rede do Lorenz")
def test_lorenz_study_network():
    network = build_study_network("lorenz", length=2000, divisions=5, lag=10, seed=0)
    assert network.centroids.shape[1] == 3
    assert network.n_states >= 2
    np.testing.assert_allclose(np.asarray(network.transition.sum(axis=1)).ravel(), 1.0)


@scenario("Vizinhança de um ponto")
def test_nearest_states():
    points = np.concatenate([np.zeros((50, 2)), np.full((50, 2), 5.0)])
    network = build_network(partition_grid(points, divisions=2), lag=1)
    assert nearest_states(network, [5.0, 5.0], 1) == [1]
    with pytest.raises(InputError, match="anchor"):
        nearest_states(network, [5.0], 1)
    with pytest.raises(InputError, match="k"):
        nearest_states(network, [5.0, 5.0], 0)


@scenario("Identificador fora da rede")
def test_pair_with_unknown_state():
    network = network_from_transition([[0.5, 0.5, 0.0], [0.25, 0.5, 0.25], [0.0, 0.5, 0.5]])
    metrics = pair_metrics(network, [0], [99])
    assert not metrics.valid
    assert metrics.reason


@scenario("Par numa cadeia de três estados")
def test_pair_metrics_toy_chain():
    network = network_from_transition([[0.5, 0.5, 0.0], [0.25, 0.5, 0.25], [0.0, 0.5, 0.5]], dt=1.0, lag=1)
    metrics = pair_metrics(network, [0], [2])
    assert metrics.valid and metrics.reason is None
    assert metrics.action == pytest.approx(2.0794415, abs=1e-6)
    assert metrics.steps == 2
    assert metrics.rate == pytest.approx(0.0625, abs=1e-9)
    assert metrics.normalized_rate == pytest.approx(0.25, abs=1e-9)
    assert metrics.gap == pytest.approx(0.6931472, abs=1e-6)


@scenario("Par sem caminho")
def test_pair_without_path():
    network = network_from_transition([[0.5, 0.5, 0, 0], [0.5, 0.5, 0, 0], [0, 0, 0.5, 0.5], [0, 0, 0.5, 0.5]])
    metrics = pair_metrics(network, [0], [3])
    assert not metrics.valid
    assert "inalcançável" in metrics.reason


@scenario("Par sem fluxo reativo")
def test_pair_without_reactive_flux():
    network = network_from_transition([[0, 1, 0], [0, 0.5, 0.5], [0, 0.5, 0.5]])
    metrics = pair_metrics(network, [0], [2])
    assert not metrics.valid
    assert "fluxo reativo" in metrics.reason.lower()


@scenario("Conjuntos sobrepostos")
def test_pair_with_overlapping_sets():
    network = network_from_transition([[0.5, 0.5, 0.0], [0.25, 0.5, 0.25], [0.0, 0.5, 0.5]])
    metrics = pair_metrics(network, [0], [0])
    assert not metrics.valid
    assert "disjuntos" in metrics.reason


@scenario("Família de alvos determinística")
def test_targets_family():
    network = cycle_network(6)
    pairs = targets_family(network, 2, 3, seed=0)
    assert len(pairs) == 3
    assert all(source == [2] and len(target) == 1 for source, target in pairs)
    targets = [target[0] for _, target in pairs]
    assert len(set(targets)) == 3 and 2 not in targets
    assert targets_family(network, 2, 3, seed=0) == pairs
    assert sorted(target[0] for _, target in targets_family(network, 2, 5, seed=0)) == [0, 1, 3, 4, 5]
    with pytest.raises(InputError, match="n_targets"):
        targets_family(network, 2, 6, seed=0)


@scenario("Família de bairros")
def test_neighborhoods_family():
    points = np.concatenate([np.full((50, 1), value) for value in (0.0, 1.0, 2.0, 3.0)])
    network = build_network(partition_grid(points, divisions=4), lag=1)
    pairs = neighborhoods_family(network, [0.0], [3.0], [1, 2])
    assert pairs[0] == ([0], [3])
    assert set(pairs[1][0]) == {0, 1} and set(pairs[1][1]) == {2, 3}


@scenario("Família de resoluções")
def test_resolutions_family():
    results = run_action_study(
        "logistic",
        "resolutions",
        length=5000,
        lag=1,
        divisions=10,
        delay=1,
        dim=2,
        anchor_a=(0.2, 0.6),
        anchor_b=(0.8, 0.4),
        neighborhood=1,
        resolutions=(8, 12),
        seed=0,
    )
    pairs = results["pairs"]
    assert len(pairs) == 2
    assert [pair["divisions"] for pair in pairs] == [8, 12]
    assert all(len(pair["sources"]) == 1 and len(pair["targets"]) == 1 for pair in pairs)


@scenario("Lei exata")
def test_regression_exact_law():
    metrics = [make_metric(s, math.exp(0.7 - s)) for s in range(1, 8)]
    result = regress_pairs(metrics)
    assert result.slope == pytest.approx(1.0, abs=1e-9)
    assert result.intercept == pytest.approx(0.7, abs=1e-9)
    assert result.residual_rms == pytest.approx(0.0, abs=1e-9)
    assert result.verdict == "compatível"


@scenario("Taxa sem relação com a ação")
def test_regression_no_relation():
    metrics = [make_metric(s, 0.4) for s in range(1, 8)]
    result = regress_pairs(metrics)
    assert result.slope == pytest.approx(0.0, abs=1e-9)
    assert result.verdict == "refutada"


@scenario("Inclinação diferente de um")
def test_regression_wrong_slope():
    metrics = [make_metric(s, math.exp(1.0 - 0.5 * s)) for s in range(1, 8)]
    result = regress_pairs(metrics)
    assert result.slope == pytest.approx(0.5, abs=1e-9)
    assert result.verdict == "refutada"


@scenario("Pares insuficientes")
def test_regression_insufficient_pairs():
    metrics = [make_metric(s, math.exp(0.7 - s)) for s in range(1, 5)]
    assert regress_pairs(metrics).verdict == "inconclusivo"


@scenario("Amplitude de ação insuficiente")
def test_regression_small_amplitude():
    metrics = [make_metric(5.0 + 0.1 * index, math.exp(-(5.0 + 0.1 * index))) for index in range(6)]
    assert regress_pairs(metrics).verdict == "inconclusivo"

def barrier_chain():
    target = np.array([1.0, 1.0, 0.1, 1.0, 1.0])
    target = target / target.sum()
    matrix = np.zeros((5, 5))
    for index in range(5):
        for neighbour in (index - 1, index + 1):
            if 0 <= neighbour < 5:
                matrix[index, neighbour] = 0.5 * min(1.0, target[neighbour] / target[index])
        matrix[index, index] = 1.0 - matrix[index].sum()
    return network_from_transition(matrix)


def make_barrier_metric(barrier_value, rate):
    return PairMetrics(
        sources=(0,),
        targets=(1,),
        action=None,
        steps=None,
        rate=rate,
        normalized_rate=rate,
        gap=None,
        valid=True,
        reason=None,
        quasipotential_barrier=barrier_value,
        dirichlet_energy=rate,
    )


@scenario("Rede de ordem 2")
def test_order_two_network():
    one = run_action_study(
        "logistic", "targets", length=5000, lag=1, divisions=6, delay=1, dim=2, source_state=0, targets=2, seed=0
    )
    two = run_action_study(
        "logistic", "targets", length=5000, lag=1, divisions=6, delay=1, dim=2, source_state=0, targets=2, seed=0, order=2
    )
    assert two["study"]["order"] == 2
    assert two["pairs"][0]["network_states"] == 36
    assert one["pairs"][0]["network_states"] == 16
    assert "quasipotential_regression" in two


@scenario("Validação de Markov registrada")
def test_markov_validation_recorded():
    results = run_action_study(
        "logistic", "targets", length=5000, lag=1, divisions=6, delay=1, dim=2, source_state=0, targets=2, seed=0
    )
    markov = results["markov_validation"]
    assert markov["verdict"] == "não markoviana"
    assert markov["lags"] == [2, 3, 4, 5]
    assert len(markov["errors"]) == 4


@scenario("Validação indisponível")
def test_markov_validation_unavailable():
    results = run_action_study(
        "logistic", "targets", length=50, lag=10, divisions=2, delay=1, dim=2, source_state=0, targets=2, seed=0
    )
    assert results["markov_validation"]["verdict"] == "indisponível"
    assert results["markov_validation"]["reason"]
    assert len(results["pairs"]) == 2


@scenario("Ordem inválida")
def test_invalid_order():
    with pytest.raises(InputError, match="order"):
        run_action_study(
            "logistic", "targets", length=5000, lag=1, divisions=6, delay=1, dim=2, source_state=0, targets=2, seed=0, order=0
        )


@scenario("Barreira numa cadeia com obstáculo")
def test_quasipotential_barrier_chain():
    network = barrier_chain()
    assert pair_metrics(network, [0], [1]).quasipotential_barrier == pytest.approx(0.0, abs=1e-9)
    assert pair_metrics(network, [0], [2]).quasipotential_barrier == pytest.approx(math.log(10.0), abs=1e-6)
    assert pair_metrics(network, [0], [4]).quasipotential_barrier == pytest.approx(math.log(10.0), abs=1e-6)


@scenario("Barreira sem caminho")
def test_quasipotential_barrier_without_path():
    network = network_from_transition([[0.5, 0.5, 0, 0], [0.5, 0.5, 0, 0], [0, 0, 0.5, 0.5], [0, 0, 0.5, 0.5]])
    assert quasipotential_barrier(network, [0], [3]) is None
    assert pair_metrics(network, [0], [3]).quasipotential_barrier is None


@scenario("Energia de Dirichlet na cadeia de três estados")
def test_dirichlet_energy_single_pair():
    network = network_from_transition([[0.5, 0.5, 0.0], [0.25, 0.5, 0.25], [0.0, 0.5, 0.5]])
    metrics = pair_metrics(network, [0], [2])
    assert metrics.dirichlet_energy == pytest.approx(0.0625, abs=1e-9)
    assert metrics.dirichlet_energy == pytest.approx(metrics.rate, abs=1e-9)


@scenario("Energia de Dirichlet com conjuntos")
def test_dirichlet_energy_with_sets():
    network = network_from_transition([[0.5, 0.5, 0.0], [0.25, 0.5, 0.25], [0.0, 0.5, 0.5]])
    metrics = pair_metrics(network, [0, 1], [2])
    assert metrics.dirichlet_energy == pytest.approx(0.125, abs=1e-9)
    assert metrics.dirichlet_energy == pytest.approx(metrics.rate, abs=1e-9)


@scenario("Lei do quase-potencial exata")
def test_quasipotential_regression_exact():
    metrics = [make_barrier_metric(b, math.exp(0.4 - b)) for b in range(1, 8)]
    result = regress_pairs(metrics, value="quasipotential_barrier")
    assert result.slope == pytest.approx(1.0, abs=1e-9)
    assert result.intercept == pytest.approx(0.4, abs=1e-9)
    assert result.residual_rms == pytest.approx(0.0, abs=1e-9)
    assert result.verdict == "compatível"


@scenario("Sem relação com o quase-potencial")
def test_quasipotential_regression_no_relation():
    metrics = [make_barrier_metric(b, 0.3) for b in range(1, 8)]
    result = regress_pairs(metrics, value="quasipotential_barrier")
    assert result.slope == pytest.approx(0.0, abs=1e-9)
    assert result.verdict == "refutada"


@scenario("Pares insuficientes para o quase-potencial")
def test_quasipotential_regression_insufficient():
    metrics = [make_barrier_metric(b, math.exp(0.4 - b)) for b in range(1, 5)]
    assert regress_pairs(metrics, value="quasipotential_barrier").verdict == "inconclusivo"


@scenario("Amplitude de barreira insuficiente")
def test_quasipotential_regression_small_amplitude():
    metrics = [make_barrier_metric(2.0 + 0.1 * index, math.exp(0.4 - (2.0 + 0.1 * index))) for index in range(6)]
    assert regress_pairs(metrics, value="quasipotential_barrier").verdict == "inconclusivo"
