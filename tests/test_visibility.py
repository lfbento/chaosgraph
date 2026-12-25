"""Testes dos grafos de visibilidade (spec visibility-graph)."""

import itertools

import numpy as np
import pytest
from scipy.sparse import issparse

from chaosgraph.errors import InputError
from chaosgraph.systems import logistic, lorenz
from chaosgraph.visibility import (
    degree_distribution,
    directed_degrees,
    irreversibility,
    motif_excess,
    motif_profile,
    visibility_graph,
)
from helpers import scenario


def brute_force_edges(values, kind):
    """Reference definition: every pair checked against all intermediates."""
    x = np.asarray(values, dtype=float)
    edges = set()
    for i in range(x.size - 1):
        edges.add((i, i + 1))
        after = x[i + 1 :]
        if after.size < 2:
            continue
        if kind == "hvg":
            running = np.maximum.accumulate(after)
            visible = running[:-1] < np.minimum(x[i], after[1:])
        else:
            slopes = (after - x[i]) / np.arange(1, after.size + 1, dtype=float)
            running = np.maximum.accumulate(slopes)
            visible = slopes[1:] > running[:-1]
        for offset in np.nonzero(visible)[0]:
            edges.add((i, i + 2 + int(offset)))
    return edges


def upper_edges(graph):
    rows, cols = graph.nonzero()
    return {(int(r), int(c)) for r, c in zip(rows, cols) if r < c}


def canonical_path_class():
    """Canonical string of the path motif, computed by brute force."""
    edges = {(0, 1), (1, 2), (2, 3)}
    pairs = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    best = None
    for perm in itertools.permutations(range(4)):
        bits = "".join(
            "1" if tuple(sorted((perm[a], perm[b]))) in edges else "0" for a, b in pairs
        )
        if best is None or bits < best:
            best = bits
    return best


@scenario("Série que distingue NVG de HVG")
def test_series_distinguishing_nvg_from_hvg():
    series = [0, 0.3, 0.35, 1]
    nvg = upper_edges(visibility_graph(series, "nvg"))
    hvg = upper_edges(visibility_graph(series, "hvg"))
    assert nvg == {(0, 1), (1, 2), (2, 3), (1, 3), (0, 3)}
    assert hvg == {(0, 1), (1, 2), (2, 3)}


@scenario("Amostras consecutivas")
def test_consecutive_samples_are_neighbours():
    rng = np.random.default_rng(0)
    series = rng.random(500)
    for kind in ("nvg", "hvg"):
        edges = upper_edges(visibility_graph(series, kind))
        assert all((i, i + 1) in edges for i in range(series.size - 1))
        graph = visibility_graph(series, kind)
        dense = graph.toarray()
        np.testing.assert_array_equal(dense, dense.T)
        assert np.all(np.diag(dense) == 0)
        assert set(np.unique(dense)) <= {0, 1}


@scenario("HVG de uma série aleatória")
def test_hvg_degree_distribution_for_random_series():
    rng = np.random.default_rng(0)
    series = rng.random(400_000)
    degrees, frequencies = degree_distribution(visibility_graph(series, "hvg"))
    empirical = dict(zip(degrees.tolist(), frequencies.tolist()))
    for k in range(2, 7):
        assert abs(empirical.get(k, 0.0) - (1 / 3) * (2 / 3) ** (k - 2)) < 0.01


@scenario("Série reversível")
def test_irreversibility_of_iid_uniform_series():
    rng = np.random.default_rng(0)
    series = rng.random(400_000)
    assert irreversibility(series) < 0.001


@scenario("Mapa logístico")
def test_irreversibility_of_logistic_map(logistic_series):
    series = logistic_series[:400_000]
    out_degrees, in_degrees = directed_degrees(series, "hvg")
    assert irreversibility(series) > 0.3
    assert abs(float(np.mean(out_degrees == 1)) - 0.667) < 0.01
    assert abs(float(np.mean(in_degrees == 1)) - 0.333) < 0.01


@scenario("Série monotônica")
def test_motif_profile_of_monotonic_series():
    series = np.arange(1000, dtype=float)
    profile = motif_profile(series, "hvg")
    assert profile == {canonical_path_class(): 1.0}
    reversed_profile = motif_profile(series[::-1], "hvg")
    assert reversed_profile == profile
    # A linear window is also a path in the natural graph.
    assert motif_profile(series, "nvg") == profile


def test_motif_profile_counts_frequencies():
    rng = np.random.default_rng(4)
    series = rng.random(500)
    for kind in ("nvg", "hvg"):
        profile = motif_profile(series, kind)
        assert all(set(key) <= {"0", "1"} and len(key) == 6 for key in profile)
        assert abs(sum(profile.values()) - 1.0) < 1e-12


def test_hvg_scan_matches_brute_force():
    rng = np.random.default_rng(1)
    for _ in range(200):
        series = rng.random(300)
        scanned = upper_edges(visibility_graph(series, "hvg"))
        assert scanned == brute_force_edges(series, "hvg")


def test_nvg_scan_matches_brute_force():
    rng = np.random.default_rng(2)
    for _ in range(200):
        series = rng.random(300)
        scanned = upper_edges(visibility_graph(series, "nvg"))
        assert scanned == brute_force_edges(series, "nvg")


def test_directed_degrees_match_undirected_graph():
    rng = np.random.default_rng(3)
    series = rng.random(2000)
    for kind in ("nvg", "hvg"):
        out_degrees, in_degrees = directed_degrees(series, kind)
        graph = visibility_graph(series, kind)
        degrees, frequencies = degree_distribution(graph)
        np.testing.assert_array_equal(out_degrees + in_degrees, np.asarray(graph.sum(axis=1)).ravel())
        assert abs(float(frequencies.sum()) - 1.0) < 1e-12
        assert degrees.min() >= 1


def test_invalid_inputs_raise_input_error():
    with pytest.raises(InputError, match="'nvg' ou 'hvg'"):
        visibility_graph([1.0, 2.0, 3.0], "vg")
    with pytest.raises(InputError, match="'nvg' ou 'hvg'"):
        directed_degrees([1.0, 2.0, 3.0], "vg")
    with pytest.raises(InputError, match="matriz esparsa"):
        degree_distribution(np.ones((3, 3)))
    with pytest.raises(InputError, match="pelo menos 4 valores"):
        motif_profile([1.0, 2.0, 3.0])
    with pytest.raises(InputError, match="constante"):
        visibility_graph([1.0, 1.0, 1.0])
    assert issparse(visibility_graph([1.0, 2.0, 3.0]))

@scenario("Excesso de uma órbita periódica")
def test_motif_excess_periodic_orbit():
    series = logistic(2000, r=3.4, x0=0.3, transient=2000)
    assert motif_excess(series, n_surrogates=19, seed=0) > 0.5


@scenario("Excesso do mapa logístico caótico")
def test_motif_excess_chaotic_logistic():
    series = logistic(2000, r=4.0, x0=0.3, transient=2000)
    assert motif_excess(series, n_surrogates=19, seed=0) < 0.02


@scenario("Excesso de valores independentes")
def test_motif_excess_independent_values():
    series = np.random.default_rng(0).random(2000)
    assert motif_excess(series, n_surrogates=19, seed=0) < 0.03


@scenario("Excesso de uma série suave")
def test_motif_excess_smooth_series():
    series = lorenz(2000, seed=0)[:, 0]
    assert motif_excess(series, n_surrogates=19, seed=0) > 0.5
