"""Ciclos elementares de uma rede e candidatos a órbitas periódicas.

Um ciclo é uma palavra fechada primitiva sobre os estados da rede: as
transições entre estados consecutivos, e do último de volta ao primeiro, existem
na rede; a palavra não é repetição de uma palavra mais curta (o período mínimo é
o próprio comprimento); e rotações de uma mesma palavra formam o mesmo ciclo,
guardado na forma canônica que começa pelo menor identificador de estado.
"""

from dataclasses import dataclass, field

import numpy as np

from chaosgraph.errors import InputError
from chaosgraph.network import TransitionNetwork, as_points


@dataclass(frozen=True)
class Cycle:
    """Ciclo elementar: estados, probabilidade, fluxo esperado e candidato a órbita.

    ``candidate`` traz os ``p`` pontos da janela escolhida, um por posição do
    ciclo, e ``return_distance`` a distância de retorno dessa janela. Os dois
    valem ``None`` quando nenhum trecho dos dados tem o itinerário do ciclo: o
    resultado é sempre um candidato, nunca a afirmação de que uma órbita
    periódica instável foi encontrada.
    """

    states: tuple[int, ...]
    probability: float
    expected_flux: float
    candidate: np.ndarray | None = field(default=None, compare=False)
    return_distance: float | None = None


def _max_length(value) -> int:
    """Valida o comprimento máximo: inteiro maior ou igual a 1."""
    message = f"O parâmetro max_length (comprimento máximo) deve ser um inteiro positivo; recebeu {value!r}."
    try:
        converted = int(value)
    except (TypeError, ValueError) as error:
        raise InputError(message) from error
    if isinstance(value, bool) or converted != value or converted < 1:
        raise InputError(message)
    return converted


def _canonical(word: tuple[int, ...]) -> tuple[int, ...]:
    """Menor rotação lexicográfica da palavra; começa pelo menor estado."""
    return min(word[i:] + word[:i] for i in range(len(word)))


def _is_primitive(word: tuple[int, ...]) -> bool:
    """A palavra é elementar quando não é repetição de uma palavra mais curta."""
    length = len(word)
    return all(word != word[:d] * (length // d) for d in range(1, length) if length % d == 0)


def _closed_words(adjacency: list[set[int]], max_length: int) -> set[tuple[int, ...]]:
    """Palavras fechadas primitivas até o comprimento máximo, na forma canônica.

    Cada classe de rotações é enumerada pela palavra cujo primeiro estado é o
    menor: o passeio só visita estados ``>= start``, e as repetições da mesma
    classe caem no mesmo elemento canônico.
    """
    found = set()
    for start in range(len(adjacency)):
        stack = [(start, (start,))]
        while stack:
            node, word = stack.pop()
            if start in adjacency[node]:
                canonical = _canonical(word)
                if _is_primitive(canonical):
                    found.add(canonical)
            if len(word) < max_length:
                for target in adjacency[node]:
                    if target >= start:
                        stack.append((target, word + (target,)))
    return found


def _best_window(labels: np.ndarray, states: tuple[int, ...], lag: int, values: np.ndarray):
    """Janela de menor distância de retorno cujo itinerário casa com o ciclo.

    O itinerário casa quando as posições consecutivas trazem os estados do ciclo
    em alguma rotação; os pontos candidatos são reordenados para a posição do
    ciclo que cada um representa.
    """
    period = len(states)
    window = labels.size - (period - 1) * lag
    if window <= 0:
        return None, None
    states_array = np.asarray(states, dtype=labels.dtype)
    best = None
    for offset in range(period):
        mask = np.ones(window, dtype=bool)
        for i in range(period):
            mask &= labels[i * lag : i * lag + window] == states_array[(offset + i) % period]
        starts = np.flatnonzero(mask)
        starts = starts[starts + period * lag < values.shape[0]]
        if starts.size == 0:
            continue
        steps = values[starts + period * lag] - values[starts]
        distances = np.linalg.norm(steps, axis=1)
        pick = int(np.argmin(distances))
        key = (float(distances[pick]), int(starts[pick]), offset)
        if best is None or key < best:
            best = key
    if best is None:
        return None, None
    distance, start, offset = best
    candidate = np.empty((period, values.shape[1]), dtype=float)
    for i in range(period):
        candidate[(offset + i) % period] = values[start + i * lag]
    return candidate, distance


def elementary_cycles(network: TransitionNetwork, max_length: int, points=None) -> list[Cycle]:
    """Enumera os ciclos elementares da rede até ``max_length``.

    Os ciclos saem ordenados pelo fluxo esperado decrescente
    (``π[state] · P[ciclo]``, com desempate pela forma canônica). Quando
    ``points`` informa a trajetória usada para construir a rede, cada ciclo
    recebe o candidato a órbita periódica e a distância de retorno da janela
    escolhida; sem ocorrência do itinerário nos dados, os dois valem ``None``.
    """
    max_length = _max_length(max_length)
    rows, cols = network.transition.nonzero()
    adjacency = [set() for _ in range(network.n_states)]
    for source, target in zip(rows.tolist(), cols.tolist()):
        adjacency[source].add(target)
    values = as_points(points) if points is not None else None
    transition = network.transition
    cycles = []
    for states in _closed_words(adjacency, max_length):
        period = len(states)
        probability = 1.0
        for i, state in enumerate(states):
            probability *= float(transition[state, states[(i + 1) % period]])
        candidate = return_distance = None
        if values is not None:
            candidate, return_distance = _best_window(network.labels, states, network.lag, values)
        cycles.append(
            Cycle(
                states=states,
                probability=probability,
                expected_flux=float(network.stationary[states[0]]) * probability,
                candidate=candidate,
                return_distance=return_distance,
            )
        )
    cycles.sort(key=lambda cycle: (-cycle.expected_flux, cycle.states))
    return cycles
