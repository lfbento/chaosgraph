"""Exceções levantadas pelo chaosgraph.

Todas herdam de ``ChaosGraphError``. Mensagens são escritas em português do
Brasil, porque são mostradas ao usuário pela linha de comando.
"""


class ChaosGraphError(Exception):
    """Classe base de todo erro levantado pelo pacote."""


class InputError(ChaosGraphError):
    """Dado ou parâmetro inválido fornecido pelo chamador."""


class EstimationError(ChaosGraphError):
    """Uma estimativa automática não convergiu."""


class AnalysisError(ChaosGraphError):
    """Uma condição impede a análise pedida, como um destino inalcançável."""
