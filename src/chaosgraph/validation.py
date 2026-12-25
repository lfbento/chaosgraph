"""Validação markoviana da rede de transições.

O teste de Chapman-Kolmogorov compara a evolução prevista por ``P(Δt)^k``
com as contagens observadas em ``k·Δt``, usando dados disjuntos: a matriz é
estimada em uma metade da trajetória e as contagens são medidas na outra, e
vice-versa. O erro é o qui-quadrado reduzido médio das duas direções; a
distância de variação total, mais interpretável, continua no resultado como
medida descritiva.
"""

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from chaosgraph.errors import InputError
from chaosgraph.network import TransitionNetwork


def _positive_int(value, name, label) -> int:
    if isinstance(value, bool) or int(value) != value or int(value) <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um inteiro positivo; recebeu {value!r}.")
    return int(value)


def _positive_float(value, name, label) -> float:
    try:
        value = float(value)
    except (TypeError, ValueError) as error:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.") from error
    if not np.isfinite(value) or value <= 0:
        raise InputError(f"O parâmetro {name} ({label}) deve ser um número positivo; recebeu {value!r}.")
    return value


def _pair_counts(labels: np.ndarray, n_states: int, start: int, stop: int, step: int) -> sp.csr_matrix:
    """Conta pares de estados ``(t, t + step)`` com ambos os índices em ``[start, stop)``."""
    if stop - step <= start:
        return sp.csr_matrix((n_states, n_states))
    left = labels[start:stop - step]
    right = labels[start + step:stop]
    valid = (left >= 0) & (right >= 0)
    rows = left[valid]
    cols = right[valid]
    return sp.coo_matrix((np.ones(rows.size), (rows, cols)), shape=(n_states, n_states)).tocsr()


def _row_normalized(counts: sp.csr_matrix) -> sp.csr_matrix:
    """Matriz estocástica por linhas; linhas sem contagem ficam zeradas."""
    totals = np.asarray(counts.sum(axis=1)).ravel()
    inverse = np.zeros(totals.size)
    filled = totals > 0
    inverse[filled] = 1.0 / totals[filled]
    return (sp.diags(inverse) @ counts).tocsr()


def _cross_error(labels, n_states, step, multiple, train, test, min_expected):
    """Qui-quadrado reduzido previsto em ``train`` contra contagens em ``test``."""
    counts = _pair_counts(labels, n_states, train[0], train[1], step)
    transition = _row_normalized(counts)
    predicted = transition.copy()
    for _ in range(multiple - 1):
        predicted = predicted @ transition
    observed = _pair_counts(labels, n_states, test[0], test[1], multiple * step)
    totals = np.asarray(observed.sum(axis=1)).ravel()
    expected = (sp.diags(totals) @ predicted).tocoo()
    compared = expected.data >= min_expected
    rows = expected.row[compared]
    cols = expected.col[compared]
    want = expected.data[compared]
    if want.size == 0:
        return 0.0, 0
    got = np.asarray(observed[rows, cols]).ravel()
    chi_square = float(np.sum((got - want) ** 2 / want))
    per_row = np.bincount(rows, minlength=n_states)
    dof = int(np.maximum(per_row - 1, 0).sum())
    if dof == 0:
        return 0.0, 0
    return chi_square / dof, dof


def _total_variation(network: TransitionNetwork, multiple: int) -> float:
    """Distância de variação total π-média entre ``P(Δt)^k`` e as linhas observadas em ``k·Δt``."""
    n_states = network.n_states
    predicted = network.transition.copy()
    for _ in range(multiple - 1):
        predicted = predicted @ network.transition
    observed = _pair_counts(network.labels, n_states, 0, network.labels.size, multiple * network.lag)
    totals = np.asarray(observed.sum(axis=1)).ravel()
    observed_p = _row_normalized(observed)
    distances = 0.5 * np.asarray(abs(predicted - observed_p).sum(axis=1)).ravel()
    defined = totals > 0
    weights = network.stationary[defined]
    return float(np.sum(weights * distances[defined]) / np.sum(weights))


@dataclass(frozen=True)
class ChapmanKolmogorovResult:
    """Resultado do teste de Chapman-Kolmogorov.

    ``errors``, ``errors_forward``, ``errors_backward`` e ``degrees_of_freedom``
    trazem um valor por múltiplo ``k`` em ``lags``; ``degrees_of_freedom`` é a
    soma dos graus de liberdade das duas direções. ``total_variation`` é a
    média, sobre os múltiplos testados, da distância de variação total
    ponderada por π.
    """

    lags: tuple
    errors: tuple
    errors_forward: tuple
    errors_backward: tuple
    total_variation: float
    degrees_of_freedom: tuple
    verdict: str
    first_failed_lag: int | None
    recommendation: str


def chapman_kolmogorov(network, max_multiple: int = 5, tolerance: float = 1.5, min_expected: float = 5.0):
    """Testa a hipótese markoviana comparando ``P(Δt)^k`` com as contagens em ``k·Δt``.

    A matriz é estimada na primeira metade de ``network.labels`` e comparada
    às contagens da segunda metade; as metades são trocadas e o erro de cada
    defasagem é a média dos dois qui-quadrados reduzidos. Posições com rótulo
    ``-1`` são ignoradas.
    """
    if not isinstance(network, TransitionNetwork):
        raise InputError("O teste de Chapman-Kolmogorov recebe uma rede de transições (TransitionNetwork).")
    max_multiple = _positive_int(max_multiple, "max_multiple", "maior múltiplo de Δt")
    if max_multiple < 2:
        raise InputError(
            f"O parâmetro max_multiple (maior múltiplo de Δt) deve ser um inteiro maior ou igual a 2; "
            f"recebeu {max_multiple!r}."
        )
    tolerance = _positive_float(tolerance, "tolerance", "tolerância")
    min_expected = _positive_float(min_expected, "min_expected", "contagem esperada mínima")

    labels = network.labels
    n_states = network.n_states
    step = network.lag
    split = labels.size // 2
    needed = max_multiple * step + 1
    if split < needed or labels.size - split < needed:
        raise InputError(
            f"A sequência de estados é curta demais para testar até {max_multiple}·Δt: cada metade precisa de "
            f"pelo menos {needed} posições, e elas têm {split} e {labels.size - split}."
        )

    lags = tuple(range(2, max_multiple + 1))
    forward = [
        _cross_error(labels, n_states, step, k, (0, split), (split, labels.size), min_expected) for k in lags
    ]
    backward = [
        _cross_error(labels, n_states, step, k, (split, labels.size), (0, split), min_expected) for k in lags
    ]
    errors_forward = tuple(error for error, _ in forward)
    errors_backward = tuple(error for error, _ in backward)
    errors = tuple(0.5 * (a + b) for a, b in zip(errors_forward, errors_backward))
    degrees_of_freedom = tuple(a + b for (_, a), (_, b) in zip(forward, backward))
    total_variation = float(np.mean([_total_variation(network, k) for k in lags]))

    failed = [k for k, error in zip(lags, errors) if error > tolerance]
    if failed:
        verdict = "não markoviana"
        first_failed_lag = failed[0]
        recommendation = (
            "Recomenda-se aumentar a defasagem Δt ou a ordem r da rede de transições e repetir o teste."
        )
    else:
        verdict = "markoviana"
        first_failed_lag = None
        recommendation = ""
    return ChapmanKolmogorovResult(
        lags=lags,
        errors=errors,
        errors_forward=errors_forward,
        errors_backward=errors_backward,
        total_variation=total_variation,
        degrees_of_freedom=degrees_of_freedom,
        verdict=verdict,
        first_failed_lag=first_failed_lag,
        recommendation=recommendation,
    )
