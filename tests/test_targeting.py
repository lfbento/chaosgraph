"""Testes do planejamento de órbitas sombra (targeting)."""

import numpy as np
import pytest

from chaosgraph.errors import AnalysisError, InputError
from chaosgraph.targeting import recurrence_graph, shadow_orbit

from helpers import scenario

EDGES_TRAJECTORY = [(0, 0), (1, 0), (2, 0), (1.005, 0)]
SHADOW_TRAJECTORY = [
    (0, 0),
    (0.005, 0),
    (5, 5),
    (6, 6),
    (7, 7),
    (0.004, 0),
    (0.016, 0),
    (0.010, 0),
    (0.029, 0),
    (8, 8),
    (0.020, 0),
]


@scenario("Arestas por vizinhança")
def test_edges_by_neighborhood():
    graph = recurrence_graph(EDGES_TRAJECTORY, 0.01)
    edges = sorted(zip(graph.sources.tolist(), graph.targets.tolist(), graph.weights.tolist()))
    assert [(source, target) for source, target, _ in edges] == [(0, 1), (0, 3), (1, 2), (2, 1), (2, 3)]
    assert [weight for _, _, weight in edges] == pytest.approx([0, 0.005, 0, 0.005, 0])
    assert graph.n_vertices == 4
    assert graph.epsilon == 0.01


@scenario("Última amostra")
def test_last_sample_has_no_outgoing_edges():
    graph = recurrence_graph(EDGES_TRAJECTORY, 0.01)
    assert not np.any(graph.sources == graph.n_vertices - 1)


@scenario("Desempate pela perturbação")
def test_tie_broken_by_perturbation():
    trajectory = np.array(SHADOW_TRAJECTORY, dtype=float)
    graph = recurrence_graph(trajectory, 0.01)
    orbit = shadow_orbit(graph, trajectory, trajectory[0], (0.020, 0), 0.001)
    assert orbit.vertices == [0, 5, 10]
    assert orbit.jumps == pytest.approx([0.001, 0.004])
    assert orbit.steps == 2
    assert orbit.total_perturbation == pytest.approx(0.005)
    assert orbit.end_distance == pytest.approx(0.0)


@scenario("Atalho no mapa de Hénon")
def test_henon_shortcut(henon_trajectory):
    trajectory = henon_trajectory
    target = trajectory[len(trajectory) // 2]
    radius = 0.01
    graph = recurrence_graph(trajectory, 0.002)
    orbit = shadow_orbit(graph, trajectory, trajectory[0], target, radius)
    assert orbit.end_distance <= radius
    assert 0 < orbit.steps < 40
    assert len(orbit.jumps) == orbit.steps
    assert all(jump <= 0.002 for jump in orbit.jumps)
    first_passage = int(np.flatnonzero(np.linalg.norm(trajectory - target, axis=1) <= radius)[0])
    assert orbit.steps <= first_passage


@scenario("Alvo inalcançável")
def test_unreachable_target():
    trajectory = np.array([(0, 0), (0, 0), (10, 10), (10, 10), (10, 10), (10, 10)], dtype=float)
    graph = recurrence_graph(trajectory, 0.01)
    with pytest.raises(AnalysisError, match="o alvo não é alcançável"):
        shadow_orbit(graph, trajectory, (10, 10), (0, 0), 0.5)


@scenario("Alvo fora da trajetória")
def test_target_outside_sampled_region():
    trajectory = np.array(EDGES_TRAJECTORY, dtype=float)
    graph = recurrence_graph(trajectory, 0.01)
    with pytest.raises(InputError, match="o alvo está fora da região amostrada"):
        shadow_orbit(graph, trajectory, (0, 0), (50, 50), 0.1)


def test_natural_path_has_zero_jumps():
    trajectory = np.array([(0, 0), (1, 0), (2, 0)], dtype=float)
    graph = recurrence_graph(trajectory, 0.5)
    orbit = shadow_orbit(graph, trajectory, (0, 0), (2, 0), 0.5)
    assert orbit.vertices == [0, 1, 2]
    assert orbit.jumps == [0.0, 0.0]
    assert orbit.steps == 2
    assert orbit.total_perturbation == 0.0
    assert orbit.end_distance == 0.0


def test_sample_indices_resolve_to_points():
    trajectory = np.array(SHADOW_TRAJECTORY, dtype=float)
    graph = recurrence_graph(trajectory, 0.01)
    orbit = shadow_orbit(graph, trajectory, 0, 10, 0.001)
    assert orbit.vertices == [0, 5, 10]
    assert orbit.jumps == pytest.approx([0.001, 0.004])


def test_non_positive_radii_are_rejected():
    trajectory = np.array(EDGES_TRAJECTORY, dtype=float)
    for bad in (0, -0.01):
        with pytest.raises(InputError):
            recurrence_graph(trajectory, bad)
        with pytest.raises(InputError):
            shadow_orbit(recurrence_graph(trajectory, 0.01), trajectory, (0, 0), (1, 0), bad)


def test_short_trajectory_is_rejected():
    with pytest.raises(InputError):
        recurrence_graph([(0, 0)], 0.01)
