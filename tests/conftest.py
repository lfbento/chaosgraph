"""Fixtures compartilhadas: séries dos sistemas de referência."""

import pytest

from chaosgraph.systems import henon, logistic, lorenz


@pytest.fixture(scope="session")
def lorenz_states():
    """Trajetória de Lorenz com 100000 amostras em três dimensões."""
    return lorenz(100_000)


@pytest.fixture(scope="session")
def lorenz_series(lorenz_states):
    """Componente x da trajetória de Lorenz."""
    return lorenz_states[:, 0]


@pytest.fixture(scope="session")
def logistic_series():
    """Série do mapa logístico com 1000000 amostras."""
    return logistic(1_000_000)


@pytest.fixture(scope="session")
def henon_trajectory():
    """Trajetória do mapa de Hénon com 100000 amostras."""
    return henon(100_000)
