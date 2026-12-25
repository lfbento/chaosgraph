"""Utilidades compartilhadas pelos testes."""

import numpy as np
import pytest

# Cada teste carrega o marcador com o nome exato do cenário da especificação
# que ele cobre, para que a rastreabilidade possa ser conferida por busca.
scenario = pytest.mark.scenario


def two_block_chain(n: int = 1_000_000, stay: float = 0.98, seed: int = 0) -> np.ndarray:
    """Amostra uma cadeia de dois blocos de 5 estados.

    A cada passo a cadeia permanece no próprio bloco com probabilidade
    ``stay`` e troca de bloco com probabilidade ``1 - stay``; dentro do bloco o
    estado é sorteado uniformemente.
    """
    rng = np.random.default_rng(seed)
    switches = np.cumsum(rng.random(n) >= stay) % 2
    return 5 * switches + rng.integers(0, 5, n)
