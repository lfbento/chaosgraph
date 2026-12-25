"""Testes de integração entre capacidades."""

import pytest

from chaosgraph.diagnostics import surrogate_significance
from chaosgraph.visibility import irreversibility
from helpers import scenario


@scenario("Irreversibilidade do mapa logístico")
def test_logistic_irreversibility_against_phase_surrogates(logistic_series):
    series = logistic_series[:40000]
    significance = surrogate_significance(irreversibility, series, kind="phase", n_surrogates=199, seed=0)
    assert significance.p_value == 0.005
    assert significance.z_score > 5
