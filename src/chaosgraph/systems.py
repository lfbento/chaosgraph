"""Sistemas caóticos de referência com propriedades conhecidas.

Os três geradores são deterministas: a mesma combinação de parâmetros e de
semente produz sempre a mesma série. As séries servem de entrada pronta para a
análise e de verdade conhecida para os testes.
"""

import numpy as np

from chaosgraph.errors import InputError

LORENZ_STEP = 0.005


def _positive_int(value, name, label) -> int:
    if isinstance(value, bool) or int(value) != value or int(value) <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro positivo; recebeu {value!r}.")
    return int(value)


def _non_negative_int(value, name, label) -> int:
    if isinstance(value, bool) or int(value) != value or int(value) < 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro não negativo; recebeu {value!r}.")
    return int(value)


def _positive_float(value, name, label) -> float:
    try:
        value = float(value)
    except (TypeError, ValueError) as error:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.") from error
    if not np.isfinite(value) or value <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.")
    return value


def _non_negative_float(value, name, label) -> float:
    value = np.asarray(value, dtype=float)
    if value.ndim != 0 or not np.isfinite(value) or value < 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número não negativo; recebeu {value!r}.")
    return float(value)


def lorenz(
    n: int,
    dt: float = 0.01,
    seed: int | None = None,
    transient: float = 100.0,
    rho: float = 28.0,
    initial=None,
) -> np.ndarray:
    """Gera ``n`` amostras ``(x, y, z)`` do atrator de Lorenz.

    O sistema é integrado por Runge-Kutta de ordem 4 com passo de 0.005; ``dt``
    é o intervalo de amostragem e deve ser múltiplo do passo de integração. Os
    primeiros ``transient`` unidades de tempo são descartados. ``rho`` é o
    parâmetro de controle (padrão 28). Uma condição inicial explícita em
    ``initial`` tem precedência sobre a semente; sem ela, ``seed=None`` usa
    (1, 1, 1) e uma semente inteira sorteia a condição inicial na caixa padrão.
    """
    n = _positive_int(n, "n", "comprimento")
    dt = _positive_float(dt, "dt", "intervalo de amostragem")
    transient = _non_negative_float(transient, "transient", "transiente")
    rho = _positive_float(rho, "rho", "parâmetro de Lorenz")
    stride = int(round(dt / LORENZ_STEP))
    if stride < 1 or abs(stride * LORENZ_STEP - dt) > 1e-9:
        raise InputError(f"O parâmetro dt (intervalo de amostragem) deve ser múltiplo de {LORENZ_STEP}; recebeu {dt!r}.")
    if initial is not None:
        try:
            x, y, z = np.asarray(initial, dtype=float)
        except (TypeError, ValueError) as error:
            raise InputError(
                f"O parâmetro initial (condição inicial do Lorenz) deve conter três números finitos; recebeu {initial!r}."
            ) from error
        if not np.all(np.isfinite([x, y, z])):
            raise InputError(
                f"O parâmetro initial (condição inicial do Lorenz) deve conter três números finitos; recebeu {initial!r}."
            )
    elif seed is None:
        x, y, z = 1.0, 1.0, 1.0
    else:
        x, y, z = np.random.default_rng(seed).uniform([-15.0, -20.0, 5.0], [15.0, 20.0, 40.0])
    x, y, z = float(x), float(y), float(z)
    sigma, beta = 10.0, 8.0 / 3.0
    h = LORENZ_STEP
    half, sixth = h / 2.0, h / 6.0
    burn = int(round(transient / h))
    out = np.empty((n, 3))
    index = 0
    for step in range(burn + n * stride):
        k1x, k1y, k1z = sigma * (y - x), x * (rho - z) - y, x * y - beta * z
        k2x = sigma * ((y + half * k1y) - (x + half * k1x))
        k2y = (x + half * k1x) * (rho - (z + half * k1z)) - (y + half * k1y)
        k2z = (x + half * k1x) * (y + half * k1y) - beta * (z + half * k1z)
        k3x = sigma * ((y + half * k2y) - (x + half * k2x))
        k3y = (x + half * k2x) * (rho - (z + half * k2z)) - (y + half * k2y)
        k3z = (x + half * k2x) * (y + half * k2y) - beta * (z + half * k2z)
        k4x = sigma * ((y + h * k3y) - (x + h * k3x))
        k4y = (x + h * k3x) * (rho - (z + h * k3z)) - (y + h * k3y)
        k4z = (x + h * k3x) * (y + h * k3y) - beta * (z + h * k3z)
        x += sixth * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        y += sixth * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
        z += sixth * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
        if step >= burn and (step - burn) % stride == 0:
            out[index] = (x, y, z)
            index += 1
    return out


def henon(n: int, a: float = 1.4, b: float = 0.3, seed: int | None = None, transient: int = 1000) -> np.ndarray:
    """Gera ``n`` amostras ``(x, y)`` do mapa de Hénon.

    Os primeiros ``transient`` passos são descartados.
    """
    n = _positive_int(n, "n", "comprimento")
    transient = _non_negative_int(transient, "transient", "transiente")
    if seed is None:
        x, y = 0.1, 0.1
    else:
        x, y = np.random.default_rng(seed).uniform(-0.5, 0.5, 2)
    for _ in range(transient):
        x, y = 1.0 - a * x * x + y, b * x
    out = np.empty((n, 2))
    for index in range(n):
        out[index] = (x, y)
        x, y = 1.0 - a * x * x + y, b * x
    return out


def logistic(n: int, r: float = 4.0, x0: float = 0.3, seed: int | None = None, transient: int = 0) -> np.ndarray:
    """Gera ``n`` amostras do mapa logístico ``x -> r x (1 - x)``.

    Sem semente, a órbita parte de ``x0``. Se a iteração atingir exatamente 0 ou
    1, a órbita fica presa no ponto fixo 0 e a geração é abortada com erro.
    """
    n = _positive_int(n, "n", "comprimento")
    transient = _non_negative_int(transient, "transient", "transiente")
    x = float(x0) if seed is None else float(np.random.default_rng(seed).uniform(0.05, 0.95))
    for _ in range(transient):
        x = r * x * (1.0 - x)
    out = np.empty(n)
    for index in range(n):
        if x == 0.0 or x == 1.0:
            raise InputError(
                f"A órbita do mapa logístico colapsou num ponto fixo: o valor {x!r} foi atingido no índice {index} "
                f"da série (semente={seed!r}, x0={x0!r}). Use outra semente ou outra condição inicial."
            )
        out[index] = x
        x = r * x * (1.0 - x)
    return out
