"""Testes dos diagnósticos de caos (spec chaos-diagnostics)."""

import numpy as np
import pytest

from chaosgraph.diagnostics import (
    lyapunov_exponent,
    lyapunov_stability,
    phase_surrogate,
    shuffled_surrogate,
    surrogate_significance,
)
from chaosgraph.embedding import estimate_delay, estimate_dimension
from chaosgraph.errors import InputError
from helpers import scenario


def autocorrelation_lag1(series) -> float:
    return float(np.corrcoef(series[:-1], series[1:])[0, 1])


@scenario("Sistema de Lorenz")
def test_lyapunov_exponent_for_lorenz(lorenz_series):
    delay = estimate_delay(lorenz_series).require()
    dim = estimate_dimension(lorenz_series, delay).require()
    estimate = lyapunov_exponent(lorenz_series, dt=0.01, delay=delay, dim=dim)
    assert 0.75 <= estimate.exponent <= 1.0
    assert estimate.status == "ok"
    assert estimate.reliable
    assert estimate.r2 > 0.98
    assert 0 < estimate.fit_range[0] <= estimate.fit_range[1] <= estimate.mean_log_divergence.size


@scenario("Mapa logístico")
def test_lyapunov_exponent_for_logistic_map(logistic_series):
    estimate = lyapunov_exponent(logistic_series[:40_000], dt=1.0, delay=1, dim=1)
    assert 0.62 <= estimate.exponent <= 0.78


@scenario("Mapa de Hénon")
def test_lyapunov_exponent_for_henon_map(henon_trajectory):
    estimate = lyapunov_exponent(henon_trajectory[:40_000, 0], dt=1.0, delay=1, dim=2)
    assert 0.35 <= estimate.exponent <= 0.48


@scenario("Ruído independente")
def test_lyapunov_exponent_for_independent_noise():
    values = np.random.default_rng(0).random(20_000)
    estimate = lyapunov_exponent(values)
    assert estimate.status == "sem crescimento"
    assert not estimate.reliable
    assert estimate.exponent < 0.15


@scenario("Sinal periódico com ruído")
def test_lyapunov_exponent_for_periodic_signal():
    t = np.arange(20_000)
    series = np.sin(2 * np.pi * t / 50) + 1e-3 * np.random.default_rng(1).standard_normal(20_000)
    estimate = lyapunov_exponent(series)
    assert estimate.status == "sem crescimento"
    assert not estimate.reliable
    assert estimate.exponent < 0.15


@scenario("Grade no sistema de Lorenz")
def test_lyapunov_stability_grid_for_lorenz(lorenz_series):
    report = lyapunov_stability(lorenz_series, dt=0.01, delays=[8, 17, 34], dims=[3, 4, 5])
    assert report.values.shape == (3, 3)
    assert report.delays == (8, 17, 34)
    assert report.dims == (3, 4, 5)
    assert report.minimum == pytest.approx(report.values.min())
    assert report.maximum == pytest.approx(report.values.max())
    assert report.relative_spread < 0.2
    assert report.stable


@scenario("Substituta embaralhada")
def test_shuffled_surrogate_preserves_values_and_changes_order():
    series = np.random.default_rng(2).standard_normal(500)
    surrogate = shuffled_surrogate(series, seed=0)
    np.testing.assert_array_equal(np.sort(surrogate), np.sort(series))
    assert not np.array_equal(surrogate, series)
    np.testing.assert_array_equal(shuffled_surrogate(series, seed=0), surrogate)


@scenario("Substituta de fase aleatória")
def test_phase_surrogate_preserves_values_and_autocorrelation():
    rng = np.random.default_rng(3)
    innovations = rng.standard_normal(20_000)
    series = np.empty(20_000)
    series[0] = innovations[0]
    for t in range(1, 20_000):
        series[t] = 0.8 * series[t - 1] + innovations[t]
    surrogate = phase_surrogate(series, seed=0)
    np.testing.assert_array_equal(np.sort(surrogate), np.sort(series))
    assert abs(autocorrelation_lag1(surrogate) - autocorrelation_lag1(series)) < 0.05


@scenario("Definição da estatística")
def test_significance_definition():
    base = np.array([-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0])
    sample = 1.0 + 0.5 * (base - base.mean()) / base.std()
    assert float(sample.mean()) == pytest.approx(1.0)
    assert float(sample.std()) == pytest.approx(0.5)
    answers = iter([3.0, *sample])
    result = surrogate_significance(lambda _: next(answers), np.arange(50.0), kind="shuffled", n_surrogates=9)
    assert result.z_score == pytest.approx(4.0)
    assert result.p_value == pytest.approx(0.1)


def test_significance_against_shuffled_surrogates():
    rng = np.random.default_rng(4)
    innovations = rng.standard_normal(20_000)
    series = np.empty(20_000)
    series[0] = innovations[0]
    for t in range(1, 20_000):
        series[t] = 0.8 * series[t - 1] + innovations[t]
    result = surrogate_significance(autocorrelation_lag1, series, kind="shuffled", n_surrogates=19)
    again = surrogate_significance(autocorrelation_lag1, series, kind="shuffled", n_surrogates=19)
    assert result == again
    assert result.p_value == pytest.approx(1 / 20)
    assert result.z_score > 5


def test_invalid_parameters_raise_input_error():
    series = np.random.default_rng(5).standard_normal(100)
    with pytest.raises(InputError):
        lyapunov_exponent(series, dt=0)
    with pytest.raises(InputError):
        lyapunov_exponent(series, delay=0)
    with pytest.raises(InputError):
        lyapunov_exponent(series, window=-1)
    with pytest.raises(InputError):
        lyapunov_exponent(series, max_steps=10_000)
    with pytest.raises(InputError):
        lyapunov_stability(series, dt=1.0, delays=[], dims=[2])
    with pytest.raises(InputError):
        shuffled_surrogate(series, seed=-1)
    with pytest.raises(InputError):
        phase_surrogate(series, n_iter=0)
    with pytest.raises(InputError):
        surrogate_significance("mean", series)
    with pytest.raises(InputError):
        surrogate_significance(float, series, kind="wavelet")
    with pytest.raises(InputError):
        surrogate_significance(float, series, n_surrogates=0)
