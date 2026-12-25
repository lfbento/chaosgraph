"""Símbolos, grafo de transições permitidas e ciclos por período mínimo."""

import numpy as np

from chaosgraph.embedding import validate_series
from chaosgraph.errors import InputError
from chaosgraph.network import TransitionNetwork, network_from_labels


def symbolize(series, thresholds) -> np.ndarray:
    """Converte cada amostra no índice do bin definido pela lista de limiares.

    Valores abaixo do primeiro limiar recebem o símbolo 0; valores entre dois
    limiares recebem o símbolo seguinte; valores a partir do último limiar
    recebem o símbolo ``len(thresholds)``.
    """
    values = validate_series(series)
    cuts = np.atleast_1d(np.asarray(thresholds, dtype=float))
    if cuts.ndim != 1:
        raise InputError("Os limiares devem formar uma sequência unidimensional.")
    if not np.all(np.isfinite(cuts)):
        raise InputError("Os limiares devem ser valores finitos.")
    if cuts.size > 1 and np.any(np.diff(cuts) <= 0):
        raise InputError("os limiares devem ser estritamente crescentes")
    return np.searchsorted(cuts, values, side="right").astype(np.int64)


def symbolic_network(symbols) -> TransitionNetwork:
    """Monta o grafo dirigido das transições observadas entre símbolos consecutivos."""
    return network_from_labels(symbols, lag=1, order=1)


def cycles_by_minimal_period(cycles) -> dict[int, int]:
    """Conta os ciclos por período mínimo, do período 1 até o maior presente.

    As rotações de um mesmo ciclo já foram unidas pela forma canônica, então o
    período mínimo é o comprimento da tupla de estados. Períodos sem ciclo
    dentro da faixa aparecem com contagem zero.
    """
    counts: dict[int, int] = {}
    for cycle in cycles:
        period = len(cycle.states)
        counts[period] = counts.get(period, 0) + 1
    if not counts:
        return {}
    return {period: counts.get(period, 0) for period in range(1, max(counts) + 1)}
