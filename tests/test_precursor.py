"""Testes da varredura de parâmetro e do veredito de precursor (spec precursor-study)."""

import numpy as np
import pytest

from chaosgraph.errors import InputError
from chaosgraph.precursor import (
    generate_sweep,
    point_indicators,
    precursor_verdict,
    summarize_families,
)
from chaosgraph.systems import logistic, lorenz
from helpers import scenario

ALL_INDICATORS = (
    "motif_entropy",
    "motif_excess",
    "irreversibility",
    "spectral_gap",
    "variance",
    "autocorrelation_lag1",
)


@scenario("Grade uniforme")
def test_uniform_grid():
    sweep = generate_sweep("logistic", 3.40, 3.60, 5, length=10, transient=0, seed=0)
    np.testing.assert_allclose(sweep.grid, [3.4, 3.45, 3.5, 3.55, 3.6], atol=1e-12)
    assert len(sweep.series) == 5
    assert all(series.shape == (10,) for series in sweep.series)
    np.testing.assert_array_equal(sweep.series[2], logistic(10, r=3.5, seed=0, transient=0))


@scenario("Parâmetros de varredura inválidos")
def test_invalid_sweep_parameters():
    with pytest.raises(InputError, match="steps"):
        generate_sweep("logistic", 3.4, 3.6, 1, length=10)
    with pytest.raises(InputError, match="from"):
        generate_sweep("logistic", 3.6, 3.4, 5, length=10)
    with pytest.raises(InputError, match="sistema"):
        generate_sweep("rossler", 1.0, 2.0, 5, length=10)


@scenario("Indicadores de uma órbita periódica")
def test_periodic_orbit_indicators():
    values = point_indicators(logistic(2000, r=3.4, x0=0.3, transient=2000), delay=1, dim=2, divisions=10, lag=1)
    assert values["variance"] == pytest.approx(0.0381, abs=0.001)
    assert values["autocorrelation_lag1"] == pytest.approx(-1.0, abs=1e-6)
    assert values["motif_entropy"] == pytest.approx(0.0, abs=1e-12)
    assert values["irreversibility"] == pytest.approx(0.0, abs=1e-12)
    assert values["spectral_gap"] is None


@scenario("Indicadores do mapa logístico caótico")
def test_chaotic_logistic_indicators():
    values = point_indicators(logistic(2000, r=4.0, x0=0.3, transient=2000))
    assert 0.9 < values["motif_entropy"] < 1.1
    assert values["motif_excess"] < 0.02
    assert values["irreversibility"] > 0.3
    assert -0.1 < values["autocorrelation_lag1"] < 0.1
    assert values["variance"] == pytest.approx(0.1257, abs=0.005)


@scenario("Lacuna espectral do Lorenz")
def test_lorenz_spectral_gap():
    values = point_indicators(lorenz(3000, seed=0)[:, 0], delay=17, dim=3, divisions=10, lag=17)
    assert values["spectral_gap"] == pytest.approx(0.330, abs=0.02)


@scenario("Indicadores indefinidos")
def test_undefined_indicators():
    constant = point_indicators(np.zeros(50))
    assert constant["variance"] == 0.0
    for name in ("autocorrelation_lag1", "motif_entropy", "motif_excess", "irreversibility", "spectral_gap"):
        assert constant[name] is None
    periodic = point_indicators(logistic(2000, r=3.4, x0=0.3, transient=2000), delay=1, dim=2)
    assert periodic["spectral_gap"] is None


@scenario("Indicador que antecipa")
def test_verdict_precursor():
    values = [0, 0.1, -0.1, 0.05, -0.05, 0.02, 0, 0, 1.0, 1.2, 2.0]
    result = precursor_verdict(values, 10)
    assert result.verdict == "precursor"
    assert result.lead_steps == 2


@scenario("Indicador simultâneo")
def test_verdict_simultaneous():
    values = [0, 0.1, -0.1, 0.05, -0.05, 0.02, 0, 0, 0, 2.0, 2.1]
    result = precursor_verdict(values, 10)
    assert result.verdict == "simultâneo"
    assert result.lead_steps == 1


@scenario("Indicador ausente")
def test_verdict_absent():
    values = [0, 0.1, -0.1, 0.05, -0.05, 0.02, 0, 0, 1.0, 0.0, 2.0]
    result = precursor_verdict(values, 10)
    assert result.verdict == "ausente"
    assert result.lead_steps == 0


@scenario("Linha de base constante")
def test_verdict_constant_baseline():
    values = [0.5] * 8 + [2.0, 3.0]
    result = precursor_verdict(values, 8)
    assert result.verdict == "indisponível"


@scenario("Valor nulo na linha de base")
def test_verdict_null_in_baseline():
    values = [0.0, None, 0.1, 0.05, 0.2, 0.0, 0.0, 1.0, 2.0, 3.0]
    result = precursor_verdict(values, 8)
    assert result.verdict == "indisponível"


@scenario("Transição sem linha de base")
def test_verdict_insufficient_baseline():
    values = [0.0, 0.1, 0.0, 0.1, 2.0, 3.0]
    with pytest.raises(InputError, match="linha de base"):
        precursor_verdict(values, 3)


@scenario("Visibilidade antecipa e clássica não")
def test_family_summary():
    verdicts = {
        "motif_entropy": "ausente",
        "motif_excess": "ausente",
        "irreversibility": "precursor",
        "spectral_gap": "indisponível",
        "variance": "simultâneo",
        "autocorrelation_lag1": "ausente",
    }
    summary = summarize_families(verdicts)
    assert summary == {"visibility": "precursor", "classical": "simultâneo"}


@scenario("Família sem indicadores disponíveis")
def test_family_summary_unavailable():
    verdicts = {name: "indisponível" for name in ALL_INDICATORS}
    assert summarize_families(verdicts) == {"visibility": "indisponível", "classical": "indisponível"}
