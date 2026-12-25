"""Testes da estrutura do projeto: importações e hierarquia de exceções."""

import chaosgraph
from chaosgraph.errors import AnalysisError, ChaosGraphError, EstimationError, InputError


def test_exceptions_form_one_hierarchy():
    for exception in (AnalysisError, EstimationError, InputError):
        assert issubclass(exception, ChaosGraphError)
        assert issubclass(exception, Exception)
    assert chaosgraph.InputError is InputError
