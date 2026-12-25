"""Testes da linha de comando e do relatório (spec analysis-pipeline)."""

import json

import networkx as nx
import numpy as np
import pytest

from chaosgraph.cli import main, read_series
from helpers import scenario


def write_csv(path, rows):
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return path


@scenario("Leitura de CSV sem cabeçalho")
def test_csv_without_header(tmp_path):
    path = write_csv(tmp_path / "series.csv", ["1,2", "3,4", "5,6"])
    series = read_series(path)
    assert series.shape == (3, 2)
    np.testing.assert_allclose(series, [[1, 2], [3, 4], [5, 6]])


@scenario("Valor não numérico")
def test_csv_with_non_numeric_value(tmp_path, capsys):
    path = write_csv(tmp_path / "series.csv", ["1,2", "3,abc"])
    code = main(["analyze", "--series", str(path), "--delay", "1", "--dim", "1", "--out", str(tmp_path / "out")])
    assert code == 2
    assert "linha 2" in capsys.readouterr().err
    assert not (tmp_path / "out" / "results.json").exists()


@pytest.fixture(scope="session")
def lorenz_analysis(tmp_path_factory):
    out_dir = tmp_path_factory.mktemp("lorenz")
    code = main(
        [
            "analyze",
            "--system", "lorenz",
            "--length", "100000",
            "--columns", "0",
            "--out", str(out_dir),
        ]
    )
    assert code == 0
    return out_dir


@scenario("Análise do sistema de Lorenz")
def test_analyze_lorenz_report(lorenz_analysis):
    results = json.loads((lorenz_analysis / "results.json").read_text(encoding="utf-8"))
    assert 5 <= results["embedding"]["delay"] <= 40
    assert 3 <= results["embedding"]["dim"] <= 5
    assert results["network"]["states"] > 1
    assert len(results["stationary"]) == results["network"]["states"]
    assert results["regimes"]["count"] >= 1
    assert results["markov_validation"]["lags"] == [2, 3, 4, 5]


@scenario("Análise com origem e destino")
def test_analyze_with_source_and_target(tmp_path):
    path = write_csv(tmp_path / "ramp.csv", [str(value % 8) for value in range(800)])
    out_dir = tmp_path / "out"
    code = main(
        [
            "analyze",
            "--series", str(path),
            "--delay", "1", "--dim", "1",
            "--partition", "grid", "--divisions", "8",
            "--lag", "1",
            "--source", "0", "--target", "7",
            "--out", str(out_dir),
        ]
    )
    assert code == 0
    results = json.loads((out_dir / "results.json").read_text(encoding="utf-8"))
    assert results["paths"]["most_probable"]["states"][0] == 0
    assert results["paths"]["most_probable"]["states"][-1] == 7
    assert len(results["tpt"]["forward_committor"]) == results["network"]["states"]
    assert results["tpt"]["corridors"]


@scenario("Rede de recorrência")
def test_recurrence_command(tmp_path):
    from chaosgraph.systems import henon

    trajectory = henon(5000)
    path = write_csv(tmp_path / "henon.csv", [f"{row[0]},{row[1]}" for row in trajectory])
    out_dir = tmp_path / "out"
    code = main(["recurrence", "--series", str(path), "--epsilon", "0.05", "--out", str(out_dir)])
    assert code == 0
    results = json.loads((out_dir / "results.json").read_text(encoding="utf-8"))
    assert len(results["clustering"]["coefficients"]) == results["recurrence"]["vertices"]
    top = results["clustering"]["top"]
    assert top and all("time" in item for item in top)


@scenario("Dinâmica simbólica")
def test_symbolic_command(tmp_path):
    from chaosgraph.systems import logistic

    series = logistic(20000)
    path = write_csv(tmp_path / "logistic.csv", [str(value) for value in series])
    out_dir = tmp_path / "out"
    code = main(["symbolic", "--series", str(path), "--thresholds", "0.5", "--out", str(out_dir)])
    assert code == 0
    results = json.loads((out_dir / "results.json").read_text(encoding="utf-8"))
    assert results["symbolic_graph"]["transition"]
    assert results["cycles_by_minimal_period"]


@scenario("Arquivos da análise")
def test_analyze_output_files(lorenz_analysis):
    results = json.loads((lorenz_analysis / "results.json").read_text(encoding="utf-8"))
    assert isinstance(results, dict)
    graph = nx.read_graphml(lorenz_analysis / "network.graphml")
    assert "centroid_0" in graph.nodes[list(graph.nodes)[0]]
    assert "stationary" in graph.nodes[list(graph.nodes)[0]]
    assert "probability" in graph.edges[list(graph.edges)[0]]
    figures = list(lorenz_analysis.glob("*.png"))
    assert figures
    assert all(figure.stat().st_size > 0 for figure in figures)


@scenario("Arquivos das análises complementares")
def test_complementary_output_files(tmp_path):
    from chaosgraph.systems import henon, logistic

    henon_csv = write_csv(tmp_path / "henon.csv", [f"{row[0]},{row[1]}" for row in henon(5000)])
    logistic_csv = write_csv(tmp_path / "logistic.csv", [str(value) for value in logistic(20000)])
    targets = [
        ["recurrence", "--series", str(henon_csv), "--epsilon", "0.05"],
        ["visibility", "--series", str(logistic_csv)],
        ["symbolic", "--series", str(logistic_csv), "--thresholds", "0.5"],
        ["target", "--series", str(henon_csv), "--epsilon", "0.01", "--start", "0", "--target", "2500", "--target-radius", "0.05"],
    ]
    for index, command in enumerate(targets):
        out_dir = tmp_path / f"out{index}"
        assert main(command + ["--out", str(out_dir)]) == 0
        assert (out_dir / "results.json").exists()
        figures = list(out_dir.glob("*.png"))
        assert figures and all(figure.stat().st_size > 0 for figure in figures)


@scenario("Estimativa que não converge")
def test_non_convergent_estimate_exits_with_code_2(tmp_path, capsys):
    out_dir = tmp_path / "out"
    code = main(
        ["analyze", "--system", "lorenz", "--length", "10000", "--columns", "0", "--max-dim", "1", "--out", str(out_dir)]
    )
    assert code == 2
    assert "dimensão" in capsys.readouterr().err
    assert not (out_dir / "results.json").exists()


@scenario("Duas execuções iguais")
def test_reproducible_runs_produce_identical_results(tmp_path):
    from chaosgraph.systems import logistic

    path = write_csv(tmp_path / "logistic.csv", [str(value) for value in logistic(20000)])
    first, second = tmp_path / "out1", tmp_path / "out2"
    for out_dir in (first, second):
        code = main(["symbolic", "--series", str(path), "--thresholds", "0.5", "--seed", "7", "--out", str(out_dir)])
        assert code == 0
    assert (first / "results.json").read_bytes() == (second / "results.json").read_bytes()

@pytest.fixture(scope="session")
def logistic_sweep(tmp_path_factory):
    out_dir = tmp_path_factory.mktemp("sweep")
    code = main(
        [
            "sweep",
            "--system", "logistic",
            "--from", "3.40",
            "--to", "3.46",
            "--steps", "13",
            "--length", "500",
            "--transient", "1000",
            "--seed", "0",
            "--transition", "3.44949",
            "--out", str(out_dir),
        ]
    )
    assert code == 0
    return out_dir


@scenario("Varredura do logístico pela CLI")
def test_sweep_cli_report(logistic_sweep):
    results = json.loads((logistic_sweep / "results.json").read_text(encoding="utf-8"))
    assert len(results["sweep"]["grid"]) == 13
    assert set(results["indicators"]) == {
        "variance",
        "autocorrelation_lag1",
        "motif_entropy",
        "motif_excess",
        "irreversibility",
        "spectral_gap",
    }
    assert all(len(values) == 13 for values in results["indicators"].values())
    assert results["transition"]["index"] == 10
    assert set(results["verdicts"]) == set(results["indicators"])
    assert set(results["summary"]) == {"visibility", "classical"}


@scenario("Entrada inválida na CLI")
def test_sweep_cli_invalid(tmp_path, capsys):
    out_dir = tmp_path / "out"
    code = main(
        [
            "sweep",
            "--system", "logistic",
            "--from", "3.4",
            "--to", "3.6",
            "--steps", "1",
            "--length", "100",
            "--out", str(out_dir),
        ]
    )
    assert code == 2
    assert capsys.readouterr().err
    assert not (out_dir / "results.json").exists()


@scenario("Varredura sem transição")
def test_sweep_cli_without_transition(tmp_path):
    out_dir = tmp_path / "out"
    code = main(
        [
            "sweep",
            "--system", "logistic",
            "--from", "3.40",
            "--to", "3.42",
            "--steps", "3",
            "--length", "200",
            "--transient", "500",
            "--out", str(out_dir),
        ]
    )
    assert code == 0
    results = json.loads((out_dir / "results.json").read_text(encoding="utf-8"))
    assert results["transition"] is None
    assert results["verdicts"] is None
    assert all(len(values) == 3 for values in results["indicators"].values())


@scenario("Duas execuções iguais")
def test_sweep_reproducible(tmp_path):
    outs = []
    for name in ("a", "b"):
        out_dir = tmp_path / name
        code = main(
            [
                "sweep",
                "--system", "logistic",
                "--from", "3.40",
                "--to", "3.46",
                "--steps", "7",
                "--length", "200",
                "--transient", "500",
                "--seed", "3",
                "--transition", "3.44",
                "--out", str(out_dir),
            ]
        )
        assert code == 0
        outs.append(out_dir)
    assert (outs[0] / "results.json").read_bytes() == (outs[1] / "results.json").read_bytes()


@scenario("Arquivos da varredura")
def test_sweep_output_files(logistic_sweep):
    raw = (logistic_sweep / "results.json").read_text(encoding="utf-8")
    assert "NaN" not in raw and "Infinity" not in raw
    results = json.loads(raw)
    lines = (logistic_sweep / "indicators.csv").read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 14
    header = lines[0].split(",")
    assert header[0] == "parameter"
    assert set(header[1:]) == set(results["indicators"])
    assert (logistic_sweep / "precursor.png").stat().st_size > 0


@scenario("Indicador nulo nos arquivos")
def test_sweep_null_indicator_in_files(logistic_sweep):
    results = json.loads((logistic_sweep / "results.json").read_text(encoding="utf-8"))
    assert any(value is None for value in results["indicators"]["spectral_gap"])
    lines = (logistic_sweep / "indicators.csv").read_text(encoding="utf-8").strip().splitlines()
    header = lines[0].split(",")
    column = header.index("spectral_gap")
    rows = [line.split(",") for line in lines[1:]]
    assert any(row[column] == "" for row in rows)

@pytest.fixture(scope="session")
def logistic_action(tmp_path_factory):
    out_dir = tmp_path_factory.mktemp("action")
    code = main(
        [
            "action",
            "--system", "logistic",
            "--length", "5000",
            "--lag", "1",
            "--divisions", "6",
            "--delay", "1",
            "--dim", "2",
            "--family", "targets",
            "--source-state", "0",
            "--targets", "5",
            "--seed", "0",
            "--out", str(out_dir),
        ]
    )
    assert code == 0
    return out_dir


@scenario("Estudo de alvos no logístico pela CLI")
def test_action_cli_report(logistic_action):
    results = json.loads((logistic_action / "results.json").read_text(encoding="utf-8"))
    assert len(results["pairs"]) == 5
    assert results["regression"]["verdict"] in {"compatível", "refutada", "inconclusivo"}
    lines = (logistic_action / "pairs.csv").read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 6
    assert (logistic_action / "action.png").stat().st_size > 0


@scenario("Entrada inválida na CLI")
def test_action_cli_invalid(tmp_path, capsys):
    out_dir = tmp_path / "out"
    code = main(
        [
            "action",
            "--system", "logistic",
            "--length", "1000",
            "--lag", "1",
            "--divisions", "6",
            "--family", "targets",
            "--targets", "3",
            "--out", str(out_dir),
        ]
    )
    assert code == 2
    assert capsys.readouterr().err
    assert not (out_dir / "results.json").exists()


@scenario("Duas execuções iguais")
def test_action_reproducible(tmp_path):
    outs = []
    for name in ("a", "b"):
        out_dir = tmp_path / name
        code = main(
            [
                "action",
                "--system", "logistic",
                "--length", "3000",
                "--lag", "1",
                "--divisions", "5",
                "--delay", "1",
                "--dim", "2",
                "--family", "targets",
                "--source-state", "0",
                "--targets", "3",
                "--seed", "3",
                "--out", str(out_dir),
            ]
        )
        assert code == 0
        outs.append(out_dir)
    assert (outs[0] / "results.json").read_bytes() == (outs[1] / "results.json").read_bytes()


@scenario("Arquivos do estudo no logístico")
def test_action_output_files(logistic_action):
    raw = (logistic_action / "results.json").read_text(encoding="utf-8")
    assert "NaN" not in raw and "Infinity" not in raw
    json.loads(raw)
    lines = (logistic_action / "pairs.csv").read_text(encoding="utf-8").strip().splitlines()
    assert lines[0].split(",") == [
        "sources",
        "targets",
        "divisions",
        "network_states",
        "action",
        "steps",
        "rate",
        "normalized_rate",
        "gap",
        "quasipotential_barrier",
        "dirichlet_energy",
        "valid",
        "reason",
    ]
    assert len(lines) == 6
    assert (logistic_action / "action.png").stat().st_size > 0


@scenario("Par inválido nos arquivos")
def test_invalid_pair_in_files(tmp_path):
    from chaosgraph.report import write_pairs_csv, write_results

    results = {
        "study": {"system": "logistic", "family": "targets"},
        "pairs": [
            {
                "sources": [0], "targets": [1], "divisions": 5, "network_states": 3,
                "action": 1.0, "steps": 2, "rate": 0.1, "normalized_rate": 0.2, "gap": 0.1,
                "quasipotential_barrier": 0.7, "dirichlet_energy": 0.1,
                "valid": True, "reason": None,
            },
            {
                "sources": [0], "targets": [2], "divisions": 5, "network_states": 3,
                "action": None, "steps": None, "rate": None, "normalized_rate": None, "gap": None,
                "quasipotential_barrier": None, "dirichlet_energy": None,
                "valid": False, "reason": "destino inalcançável",
            },
        ],
        "regression": {
            "n": 1, "slope": None, "intercept": None, "slope_standard_error": None,
            "residual_rms": None, "r2": None, "verdict": "inconclusivo",
            "reason": "pares válidos insuficientes (mínimo 5)",
        },
    }
    write_results(results, tmp_path)
    write_pairs_csv(results, tmp_path)
    stored = json.loads((tmp_path / "results.json").read_text(encoding="utf-8"))
    assert stored["pairs"][1]["valid"] is False
    assert stored["pairs"][1]["reason"]
    rows = [line.split(",") for line in (tmp_path / "pairs.csv").read_text(encoding="utf-8").strip().splitlines()]
    header = rows[0]
    invalid_row = rows[2]
    for name in ("action", "steps", "rate", "normalized_rate", "gap", "quasipotential_barrier", "dirichlet_energy"):
        assert invalid_row[header.index(name)] == ""
    assert invalid_row[header.index("valid")] == "false"

@pytest.fixture(scope="session")
def action_order_two(tmp_path_factory):
    out_dir = tmp_path_factory.mktemp("action2")
    code = main(
        [
            "action",
            "--system", "logistic",
            "--length", "5000",
            "--lag", "1",
            "--divisions", "6",
            "--delay", "1",
            "--dim", "2",
            "--order", "2",
            "--family", "targets",
            "--source-state", "0",
            "--targets", "2",
            "--seed", "0",
            "--out", str(out_dir),
        ]
    )
    assert code == 0
    return out_dir


@scenario("Estudo com ordem 2 pela CLI")
def test_action_order_two_cli(action_order_two):
    results = json.loads((action_order_two / "results.json").read_text(encoding="utf-8"))
    assert results["study"]["order"] == 2
    assert "markov_validation" in results
    assert "quasipotential_regression" in results
    for pair in results["pairs"]:
        assert "quasipotential_barrier" in pair
        assert "dirichlet_energy" in pair
    lines = (action_order_two / "pairs.csv").read_text(encoding="utf-8").strip().splitlines()
    header = lines[0].split(",")
    assert "quasipotential_barrier" in header
    assert "dirichlet_energy" in header
    assert (action_order_two / "action.png").stat().st_size > 0


@scenario("Ordem inválida na CLI")
def test_action_invalid_order_cli(tmp_path, capsys):
    out_dir = tmp_path / "out"
    code = main(
        [
            "action",
            "--system", "logistic",
            "--length", "1000",
            "--lag", "1",
            "--divisions", "6",
            "--family", "targets",
            "--source-state", "0",
            "--targets", "2",
            "--order", "0",
            "--out", str(out_dir),
        ]
    )
    assert code == 2
    assert capsys.readouterr().err
    assert not (out_dir / "results.json").exists()


@scenario("Duas execuções iguais com ordem 2")
def test_action_order_two_reproducible(tmp_path):
    outs = []
    for name in ("a", "b"):
        out_dir = tmp_path / name
        code = main(
            [
                "action",
                "--system", "logistic",
                "--length", "3000",
                "--lag", "1",
                "--divisions", "5",
                "--delay", "1",
                "--dim", "2",
                "--order", "2",
                "--family", "targets",
                "--source-state", "0",
                "--targets", "2",
                "--seed", "3",
                "--out", str(out_dir),
            ]
        )
        assert code == 0
        outs.append(out_dir)
    assert (outs[0] / "results.json").read_bytes() == (outs[1] / "results.json").read_bytes()


@scenario("Par inválido nos campos novos")
def test_invalid_pair_new_fields(tmp_path):
    from chaosgraph.report import write_pairs_csv, write_results

    results = {
        "study": {"system": "logistic", "family": "targets"},
        "pairs": [
            {
                "sources": [0], "targets": [2], "divisions": 5, "network_states": 3,
                "action": None, "steps": None, "rate": None, "normalized_rate": None, "gap": None,
                "quasipotential_barrier": None, "dirichlet_energy": None,
                "valid": False, "reason": "destino inalcançável",
            }
        ],
        "regression": {
            "n": 0, "slope": None, "intercept": None, "slope_standard_error": None,
            "residual_rms": None, "r2": None, "verdict": "inconclusivo",
            "reason": "pares válidos insuficientes (mínimo 5)",
        },
    }
    write_results(results, tmp_path)
    write_pairs_csv(results, tmp_path)
    stored = json.loads((tmp_path / "results.json").read_text(encoding="utf-8"))
    pair = stored["pairs"][0]
    assert pair["quasipotential_barrier"] is None
    assert pair["dirichlet_energy"] is None
    rows = [line.split(",") for line in (tmp_path / "pairs.csv").read_text(encoding="utf-8").strip().splitlines()]
    header = rows[0]
    for name in ("quasipotential_barrier", "dirichlet_energy"):
        assert rows[1][header.index(name)] == ""
