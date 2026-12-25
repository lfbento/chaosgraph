"""Testes de desempenho das construções mais custosas."""

import time

import numpy as np

from chaosgraph.visibility import visibility_graph


def test_visibility_graphs_of_one_million_points_under_60_seconds():
    rng = np.random.default_rng(0)
    series = rng.random(1_000_000)
    start = time.perf_counter()
    nvg = visibility_graph(series, kind="nvg")
    hvg = visibility_graph(series, kind="hvg")
    elapsed = time.perf_counter() - start
    assert nvg.nnz > 0 and hvg.nnz > 0
    assert elapsed < 60.0
