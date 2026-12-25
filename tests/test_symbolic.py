"""Testes da dinâmica simbólica (spec symbolic-dynamics)."""

import numpy as np
import pytest

from chaosgraph.cycles import Cycle, elementary_cycles
from chaosgraph.errors import InputError
from chaosgraph.symbolic import cycles_by_minimal_period, symbolic_network, symbolize
from helpers import scenario


def _orbit_image(x: float, steps: int) -> float:
    for _ in range(steps):
        x = 4.0 * x * (1.0 - x)
    return x


def _logistic_orbit_points(period: int) -> np.ndarray:
    """Pontos reais das órbitas de período exato ``period`` do mapa logístico.

    São as raízes reais de f^p(x) - x em [0, 1] cujo período mínimo é exatamente
    ``period``: cada raiz é isolada por troca de sinal em uma grade fina e
    refinada por bissecção.
    """

    def residual(x):
        return _orbit_image(x, period) - x

    grid = np.linspace(0.0, 1.0, 40001)
    values = grid.copy()
    for _ in range(period):
        values = 4.0 * values * (1.0 - values)
    values -= grid
    points = []
    for i in range(grid.size):
        if values[i] == 0.0:
            points.append(float(grid[i]))
            continue
        if i + 1 == grid.size or values[i] * values[i + 1] >= 0:
            continue
        lo, hi, flo = float(grid[i]), float(grid[i + 1]), float(values[i])
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            fmid = residual(mid)
            if fmid == 0.0:
                lo = hi = mid
                break
            if (flo < 0.0) == (fmid < 0.0):
                lo, flo = mid, fmid
            else:
                hi = mid
        points.append(0.5 * (lo + hi))
    kept = []
    for x in points:
        if any(abs(_orbit_image(x, d) - x) < 1e-9 for d in range(1, period) if period % d == 0):
            continue
        if any(abs(x - other) < 1e-9 for other in kept):
            continue
        kept.append(x)
    return np.asarray(kept)


@scenario("Partição binária")
def test_binary_partition():
    np.testing.assert_array_equal(symbolize([0.1, 0.9, 0.4, 0.6], [0.5]), [0, 1, 0, 1])


@scenario("Limiares fora de ordem")
def test_thresholds_out_of_order():
    for thresholds in ([0.5, 0.5], [0.5, 0.3], [0.2, 0.7, 0.7]):
        with pytest.raises(InputError, match="os limiares devem ser estritamente crescentes"):
            symbolize([0.1, 0.9], thresholds)


@scenario("Partição geradora do mapa logístico")
def test_generating_partition_of_logistic_map(logistic_series):
    network = symbolic_network(symbolize(logistic_series, [0.5]))
    assert network.n_states == 2
    transition = network.transition.toarray()
    assert np.count_nonzero(transition) == 4
    np.testing.assert_allclose(transition, 0.5, atol=0.01)


@scenario("Sequência periódica")
def test_periodic_sequence_graph():
    network = symbolic_network(np.tile([0, 0, 1, 1], 10))
    rows, cols = network.transition.nonzero()
    edges = {(int(source), int(target)) for source, target in zip(rows, cols)}
    assert edges == {(0, 0), (0, 1), (1, 0), (1, 1)}


@scenario("Contagem no mapa logístico")
def test_minimal_period_counts_of_logistic_map(logistic_series):
    network = symbolic_network(symbolize(logistic_series, [0.5]))
    cycles = elementary_cycles(network, max_length=4)
    assert cycles_by_minimal_period(cycles) == {1: 2, 2: 1, 3: 2, 4: 3}


@scenario("Órbitas do mapa logístico")
def test_candidates_match_true_orbits(logistic_series):
    network = symbolic_network(symbolize(logistic_series, [0.5]))
    cycles = elementary_cycles(network, max_length=4, points=logistic_series)
    assert cycles
    for cycle in cycles:
        orbit = _logistic_orbit_points(len(cycle.states))
        assert orbit.size > 0
        assert cycle.candidate is not None
        for point in cycle.candidate[:, 0]:
            assert np.min(np.abs(orbit - point)) < 0.001


@scenario("Partição arbitrária")
def test_arbitrary_partition_labels_cycles_as_candidates(logistic_series):
    network = symbolic_network(symbolize(logistic_series, [0.3]))
    cycles = elementary_cycles(network, max_length=4, points=logistic_series)
    assert cycles
    for cycle in cycles:
        assert cycle.candidate is not None
        assert cycle.candidate.shape == (len(cycle.states), 1)
        assert cycle.return_distance is not None and cycle.return_distance >= 0.0
    # The report only offers candidates; no field claims an unstable orbit was found.
    assert set(Cycle.__dataclass_fields__) == {
        "states",
        "probability",
        "expected_flux",
        "candidate",
        "return_distance",
    }


def test_symbolize_boundaries_and_multiple_thresholds():
    np.testing.assert_array_equal(symbolize([0.1, 0.3, 0.5, 0.9], [0.3, 0.5]), [0, 1, 2, 2])
    np.testing.assert_array_equal(symbolize([0.1, 0.9], 0.5), [0, 1])


def test_empty_cycles_give_empty_period_counts():
    assert cycles_by_minimal_period([]) == {}
