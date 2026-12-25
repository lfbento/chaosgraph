"""chaosgraph: análise de sistemas caóticos por meio de grafos.

O pacote leva uma série temporal (ou um sistema de referência) a uma rede de
transições e responde, sobre essa rede, quais regiões se conectam, com que
probabilidade e qual o caminho de menor custo entre elas.
"""

from chaosgraph.errors import AnalysisError, ChaosGraphError, EstimationError, InputError

__version__ = "0.1.0"

__all__ = [
    "AnalysisError",
    "ChaosGraphError",
    "EstimationError",
    "InputError",
    "__version__",
]
