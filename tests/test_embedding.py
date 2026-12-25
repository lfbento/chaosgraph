"""Testes da reconstrução do espaço de fase (spec phase-space-reconstruction)."""

import numpy as np
import pytest

from chaosgraph.embedding import (
    delay_embed,
    estimate_delay,
    estimate_dimension,
    validate_series,
)
from chaosgraph.errors import EstimationError, InputError
from helpers import scenario


@scenario("Incorporação exata")
def test_exact_delay_embedding():
    vectors = delay_embed([1, 2, 3, 4, 5, 6], delay=2, dim=3)
    np.testing.assert_array_equal(vectors, [[1, 3, 5], [2, 4, 6]])


@scenario("Série curta demais")
def test_too_short_series_reports_minimum_length():
    with pytest.raises(InputError, match="pelo menos 5 valores"):
        delay_embed([1, 2, 3, 4], delay=2, dim=3)


@scenario("Atraso no sistema de Lorenz")
def test_delay_estimate_for_lorenz(lorenz_series):
    estimate = estimate_delay(lorenz_series)
    assert estimate.found
    assert 5 <= estimate.delay <= 40


@scenario("Ausência de mínimo local")
def test_delay_estimate_without_local_minimum():
    series = np.linspace(0.0, 1.0, 500) ** 3
    estimate = estimate_delay(series, max_lag=20)
    assert not estimate.found
    assert estimate.delay is None
    with pytest.raises(EstimationError, match="τ explicitamente"):
        estimate.require()


@scenario("Dimensão no sistema de Lorenz")
def test_dimension_estimate_for_lorenz(lorenz_series):
    delay = estimate_delay(lorenz_series).require()
    estimate = estimate_dimension(lorenz_series, delay)
    assert estimate.converged
    assert 3 <= estimate.dim <= 5
    assert estimate.fraction < 0.01


@scenario("Teto de dimensão insuficiente")
def test_dimension_estimate_with_low_ceiling(lorenz_series):
    delay = estimate_delay(lorenz_series).require()
    estimate = estimate_dimension(lorenz_series, delay, max_dim=1)
    assert not estimate.converged
    with pytest.raises(EstimationError, match="dimensão de imersão"):
        estimate.require(max_dim=1)


@scenario("Série constante")
def test_constant_series_is_rejected():
    with pytest.raises(InputError, match="constante"):
        validate_series([2, 2, 2])
