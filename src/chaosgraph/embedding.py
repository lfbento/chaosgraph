"""Reconstrução do espaço de fase por coordenadas de atraso.

A incorporação por atraso (Takens) reconstrói a geometria do atrator a partir
de uma série escalar: cada vetor reúne ``dim`` amostras separadas pelo atraso
``delay``. O atraso e a dimensão são estimados a partir dos próprios dados.
"""

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from chaosgraph.errors import EstimationError, InputError

MAX_FNN_POINTS = 20_000
DEFAULT_MI_BINS = 16
DEFAULT_FNN_RATIO = 15.0
DEFAULT_FNN_LIMIT = 0.01


def validate_series(series) -> np.ndarray:
    """Converte a entrada em um vetor unidimensional finito e não constante."""
    try:
        values = np.asarray(series, dtype=float)
    except (TypeError, ValueError) as error:
        raise InputError("A série deve ser numérica.") from error
    if values.ndim == 2 and 1 in values.shape:
        values = values.reshape(-1)
    if values.ndim != 1:
        raise InputError(f"A série deve ser unidimensional; recebeu {values.shape[0]} colunas.")
    if values.size == 0:
        raise InputError("A série está vazia.")
    if values.size < 2:
        raise InputError(f"A série deve ter pelo menos 2 valores; recebeu {values.size}.")
    if not np.all(np.isfinite(values)):
        raise InputError("A série contém valores não finitos.")
    if np.ptp(values) == 0:
        raise InputError("A série é constante.")
    return values


def _positive_int(value, name, label) -> int:
    if isinstance(value, bool) or int(value) != value or int(value) <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro positivo; recebeu {value!r}.")
    return int(value)


def delay_embed(series, delay: int, dim: int) -> np.ndarray:
    """Devolve os vetores [x(t), x(t+delay), ..., x(t+(dim-1)*delay)] em ordem temporal."""
    values = validate_series(series)
    delay = _positive_int(delay, "delay", "atraso")
    dim = _positive_int(dim, "dim", "dimensão de imersão")
    span = (dim - 1) * delay
    if values.size <= span:
        raise InputError(
            f"A série é curta demais para essa incorporação: são necessários pelo menos {span + 1} valores, "
            f"e ela tem {values.size}."
        )
    indices = np.arange(values.size - span)[:, None] + delay * np.arange(dim)[None, :]
    return values[indices]


def mutual_information(series, lag: int, bins: int = DEFAULT_MI_BINS) -> float:
    """Informação mútua entre x(t) e x(t+lag) por histograma com ``bins`` caixas."""
    values = validate_series(series)
    lag = _positive_int(lag, "lag", "defasagem")
    bins = _positive_int(bins, "bins", "número de caixas")
    if values.size <= lag:
        raise InputError(f"A defasagem {lag} excede o comprimento da série ({values.size}).")
    joint, _, _ = np.histogram2d(values[:-lag], values[lag:], bins=bins)
    probability = joint / joint.sum()
    outer = np.outer(probability.sum(axis=1), probability.sum(axis=0))
    mask = probability > 0
    return float(np.sum(probability[mask] * np.log(probability[mask] / outer[mask])))


@dataclass(frozen=True)
class DelayEstimate:
    """Resultado da estimativa do atraso pela informação mútua."""

    delay: int | None
    found: bool
    mutual_information: np.ndarray

    def require(self) -> int:
        """Devolve o atraso estimado ou sinaliza que não há mínimo local."""
        if not self.found:
            raise EstimationError(
                f"O atraso não foi encontrado: a informação mútua não tem mínimo local entre 1 e "
                f"{len(self.mutual_information)} amostras. Informe o atraso τ explicitamente."
            )
        return self.delay


def estimate_delay(series, max_lag: int = 100, bins: int = DEFAULT_MI_BINS) -> DelayEstimate:
    """Estima o atraso como o primeiro mínimo local da informação mútua."""
    values = validate_series(series)
    max_lag = _positive_int(max_lag, "max_lag", "teto de atrasos")
    if values.size <= max_lag:
        raise InputError(
            f"A série é curta demais para o teto de {max_lag} atrasos; ela tem {values.size} valores."
        )
    curve = np.array([mutual_information(values, lag, bins) for lag in range(1, max_lag + 1)])
    for index in range(1, max_lag - 1):
        if curve[index] < curve[index - 1] and curve[index] < curve[index + 1]:
            return DelayEstimate(delay=index + 1, found=True, mutual_information=curve)
    return DelayEstimate(delay=None, found=False, mutual_information=curve)


def false_neighbor_fraction(
    series,
    delay: int,
    dim: int,
    threshold: float = DEFAULT_FNN_RATIO,
    max_points: int = MAX_FNN_POINTS,
) -> float:
    """Fração de falsos vizinhos mais próximos ao passar de ``dim`` para ``dim + 1``.

    Um vizinho é falso quando a razão entre as distâncias passa de ``threshold``.
    Vizinhos afastados no tempo por até ``(dim - 1) * delay`` amostras são
    excluídos da busca, para que o vizinho mais próximo não seja o ponto
    adjacente da própria trajetória.
    """
    values = validate_series(series)
    delay = _positive_int(delay, "delay", "atraso")
    dim = _positive_int(dim, "dim", "dimensão de imersão")
    extended = delay_embed(values, delay, dim + 1)[:max_points]
    base = extended[:, :dim]
    window = (dim - 1) * delay
    total = base.shape[0]
    neighbours = min(2 * window + 2, total)
    distance, index = cKDTree(base).query(base, k=neighbours)
    if neighbours == 1:
        distance = distance[:, None]
        index = index[:, None]
    rows = np.arange(total)
    valid = np.abs(index - rows[:, None]) > window
    if not valid.any(axis=1).all():
        raise InputError("Não há vizinhos fora da janela temporal para todos os pontos da série.")
    nearest = np.argmax(valid, axis=1)
    close = distance[rows, nearest]
    target = index[rows, nearest]
    far = np.sqrt(((extended - extended[target]) ** 2).sum(axis=1))
    keep = np.isfinite(close) & (close > 0)
    return float(np.mean(far[keep] / close[keep] > threshold))


@dataclass(frozen=True)
class DimensionEstimate:
    """Resultado da estimativa da dimensão de imersão por falsos vizinhos."""

    dim: int | None
    fraction: float | None
    converged: bool
    fractions: np.ndarray

    def require(self, limit: float = DEFAULT_FNN_LIMIT, max_dim: int | None = None) -> int:
        """Devolve a dimensão estimada ou sinaliza que não houve convergência."""
        if not self.converged:
            ceiling = max_dim if max_dim is not None else len(self.fractions)
            raise EstimationError(
                f"A dimensão de imersão não convergiu: a fração de falsos vizinhos não cai abaixo de {limit} "
                f"até o teto de {ceiling}. Informe a dimensão de imersão explicitamente."
            )
        return self.dim


def estimate_dimension(
    series,
    delay: int,
    max_dim: int = 10,
    threshold: float = DEFAULT_FNN_RATIO,
    limit: float = DEFAULT_FNN_LIMIT,
) -> DimensionEstimate:
    """Estima a dimensão de imersão pela menor dimensão com poucos falsos vizinhos."""
    values = validate_series(series)
    delay = _positive_int(delay, "delay", "atraso")
    max_dim = _positive_int(max_dim, "max_dim", "teto de dimensões")
    fractions = np.array([false_neighbor_fraction(values, delay, dim, threshold) for dim in range(1, max_dim + 1)])
    for dim in range(1, max_dim + 1):
        if fractions[dim - 1] < limit:
            return DimensionEstimate(dim=dim, fraction=float(fractions[dim - 1]), converged=True, fractions=fractions)
    return DimensionEstimate(dim=None, fraction=None, converged=False, fractions=fractions)
