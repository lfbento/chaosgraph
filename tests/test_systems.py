"""Testes dos sistemas de referência (spec reference-systems)."""

import numpy as np
import pytest

from chaosgraph.errors import InputError
from chaosgraph.systems import henon, logistic, lorenz
from helpers import scenario


@scenario("Mapa logístico exato")
def test_logistic_map_is_exact():
    series = logistic(3, x0=0.3)
    np.testing.assert_allclose(series, [0.3, 0.84, 0.5376], atol=1e-12)


@scenario("Componentes do sistema de Lorenz")
def test_lorenz_components(lorenz_states):
    assert lorenz_states.shape == (10000 * 10, 3)
    assert np.all(np.isfinite(lorenz_states))
    assert lorenz_states[:, 0].max() > 0
    assert lorenz_states[:, 0].min() < 0


@scenario("Mesma semente")
def test_henon_same_seed_gives_identical_series():
    first, second = henon(500, seed=3), henon(500, seed=3)
    np.testing.assert_array_equal(first, second)
    assert not np.array_equal(first, henon(500, seed=4))


@scenario("Colapso numérico")
def test_logistic_collapse_is_reported_with_seed_and_index():
    # x0 = 0.5 leva a exatamente 1.0 em um passo e, daí, ao ponto fixo 0
    with pytest.raises(InputError, match=r"índice 1.*semente=None") as info:
        logistic(5, x0=0.5)
    assert "colapsou" in str(info.value)


@scenario("Comprimento inválido")
def test_invalid_length_names_the_parameter():
    with pytest.raises(InputError, match="comprimento"):
        lorenz(0)
    with pytest.raises(InputError, match="intervalo de amostragem"):
        lorenz(10, dt=0.0)

@scenario("Controle do Lorenz por ρ e condição inicial")
def test_lorenz_control_parameter_and_initial_condition():
    default = lorenz(50)
    np.testing.assert_array_equal(lorenz(50, rho=28.0), default)
    assert not np.array_equal(lorenz(50, rho=30.0), default)
    first = lorenz(50, seed=0, initial=(0.01, 0.01, 0.01))
    second = lorenz(50, seed=1, initial=(0.01, 0.01, 0.01))
    np.testing.assert_array_equal(first, second)


@scenario("Validação do ρ")
def test_lorenz_rho_validation():
    with pytest.raises(InputError, match="rho"):
        lorenz(10, rho=0.0)
    with pytest.raises(InputError, match="rho"):
        lorenz(10, rho=np.nan)
