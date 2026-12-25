"""Gravação dos artefatos de saída: `results.json`, GraphML e figuras em PNG.

Nada é gravado antes de a análise terminar: os arquivos só são criados quando o
resultado completo já está pronto.
"""

import csv
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from chaosgraph.network import TransitionNetwork, write_graphml
from chaosgraph.precursor import INDICATORS


def json_ready(value):
    """Converte valores numpy e complexos em tipos JSON, sem NaN nem infinitos."""
    if value is None:
        return None
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        number = float(value)
        return number if math.isfinite(number) else None
    if isinstance(value, complex):
        return {"real": json_ready(value.real), "imag": json_ready(value.imag)}
    if isinstance(value, np.ndarray):
        return [json_ready(item) for item in value.tolist()]
    if isinstance(value, (list, tuple)):
        return [json_ready(item) for item in value]
    if isinstance(value, dict):
        return {str(key): json_ready(item) for key, item in value.items()}
    return str(value)


def write_results(results: dict, out_dir) -> Path:
    """Grava o dicionário de resultados em `results.json`, com chaves ordenadas."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "results.json"
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(json_ready(results), handle, ensure_ascii=False, indent=2, sort_keys=True)
        handle.write("\n")
    return path


def save_network(network: TransitionNetwork, out_dir, regimes=None, net_flux=None) -> Path:
    """Grava a rede em `network.graphml` dentro da pasta de saída."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "network.graphml"
    write_graphml(network, path, regimes=regimes, net_flux=net_flux)
    return path


def _coordinates(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Eixos para desenhar a trajetória: duas dimensões, ou índice e valor na univariada."""
    if values.shape[1] > 1:
        return values[:, 0], values[:, 1]
    return np.arange(values.shape[0], dtype=float), values[:, 0]


def _finish(figure, path) -> Path:
    figure.tight_layout()
    figure.savefig(path, dpi=120)
    plt.close(figure)
    return Path(path)


def attractor_figure(points, out_dir, regimes=None, path_name="attractor.png") -> Path:
    """Trajetória no espaço de fase, colorida pelos regimes quando existirem."""
    values = np.asarray(points, dtype=float)
    figure = plt.figure()
    axes = figure.add_subplot(111, projection="3d" if values.shape[1] >= 3 else None)
    if values.shape[1] >= 3:
        axes.scatter(values[:, 0], values[:, 1], values[:, 2], s=1, c=regimes, cmap="coolwarm")
    else:
        xs, ys = _coordinates(values)
        axes.scatter(xs, ys, s=1, c=regimes, cmap="coolwarm")
        axes.set_xlabel("dimensão 0")
        axes.set_ylabel("dimensão 1")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    return _finish(figure, out_dir / path_name)


def network_figure(network: TransitionNetwork, out_dir, regimes=None, path_name="network.png") -> Path:
    """Rede desenhada sobre os centróides dos estados."""
    figure = plt.figure()
    axes = figure.add_subplot(111)
    if network.centroids is None:
        positions = np.arange(network.n_states, dtype=float)
        xs, ys = positions, np.zeros(network.n_states)
    else:
        xs = network.centroids[:, 0]
        ys = network.centroids[:, 1] if network.centroids.shape[1] > 1 else np.zeros(network.n_states)
    rows, cols = network.transition.nonzero()
    for source, target in zip(rows, cols):
        axes.plot([xs[source], xs[target]], [ys[source], ys[target]], color="0.8", linewidth=0.4, zorder=1)
    colors = regimes if regimes is not None else network.stationary
    axes.scatter(xs, ys, c=colors, cmap="coolwarm", s=20, zorder=2)
    axes.set_title("rede de transições")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    return _finish(figure, out_dir / path_name)


def spectrum_figure(out_dir, timescales=None, lags=None, errors=None, path_name="spectrum.png") -> Path:
    """Escalas de tempo implícitas e erro de Chapman-Kolmogorov por defasagem."""
    figure, axes = plt.subplots(1, 2 if errors is not None else 1, figsize=(10, 4))
    if errors is not None:
        axes = np.atleast_1d(axes)
        axes[0].plot(lags, errors, marker="o")
        axes[0].set_xlabel("múltiplo k")
        axes[0].set_ylabel("erro (qui-quadrado reduzido)")
        axes[0].set_title("Chapman-Kolmogorov")
        scales = axes[1]
    else:
        scales = np.atleast_1d(axes)[0]
    if timescales is not None and len(timescales) > 0:
        scales.bar(np.arange(len(timescales)), timescales)
        scales.set_xlabel("modo lento")
        scales.set_ylabel("escala de tempo")
        scales.set_title("escalas de tempo implícitas")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    return _finish(figure, out_dir / path_name)


def paths_figure(points, out_dir, path_states=None, corridors=None, path_name="paths.png") -> Path:
    """Trajetória com o caminho mais provável e os corredores destacados."""
    values = np.asarray(points, dtype=float)
    xs, ys = _coordinates(values)
    figure = plt.figure()
    axes = figure.add_subplot(111)
    axes.scatter(xs, ys, s=1, color="0.8")
    if path_states is not None:
        sequence = np.asarray(path_states, dtype=int)
        axes.plot(xs[sequence], ys[sequence], color="tab:blue", linewidth=1.5, label="caminho mais provável")
    if corridors is not None and len(corridors) > 0:
        first = np.asarray(corridors[0].states, dtype=int)
        axes.plot(xs[first], ys[first], color="tab:red", linewidth=1.5, label="corredor dominante")
    axes.legend()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    return _finish(figure, out_dir / path_name)


def clustering_figure(profile, out_dir, path_name="clustering.png") -> Path:
    """Coeficiente de agrupamento local ao longo do tempo."""
    figure = plt.figure()
    axes = figure.add_subplot(111)
    coefficients = np.asarray(profile.coefficients, dtype=float)
    axes.plot(np.arange(coefficients.size), coefficients, linewidth=0.8)
    axes.set_xlabel("vértice")
    axes.set_ylabel("coeficiente de agrupamento local")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    return _finish(figure, out_dir / path_name)


def degree_figure(distributions, out_dir, path_name="degrees.png") -> Path:
    """Distribuições de grau dos grafos de visibilidade."""
    figure = plt.figure()
    axes = figure.add_subplot(111)
    for name, (degrees, frequencies) in distributions.items():
        axes.plot(degrees, frequencies, marker="o", label=name)
    axes.set_xlabel("grau")
    axes.set_ylabel("frequência")
    axes.legend()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    return _finish(figure, out_dir / path_name)


def symbolic_graph_figure(network: TransitionNetwork, out_dir, path_name="symbolic_graph.png") -> Path:
    """Grafo de transições permitidas da dinâmica simbólica."""
    figure = plt.figure()
    axes = figure.add_subplot(111)
    rows, cols = network.transition.nonzero()
    axes.scatter(rows, cols, s=80, c=network.transition[rows, cols].A1, cmap="viridis")
    axes.set_xlabel("símbolo de origem")
    axes.set_ylabel("símbolo de destino")
    axes.set_title("transições permitidas")
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    return _finish(figure, out_dir / path_name)


def shadow_orbit_figure(trajectory, out_dir, vertices, path_name="shadow_orbit.png") -> Path:
    """Trajetória com a órbita sombra destacada."""
    values = np.asarray(trajectory, dtype=float)
    xs, ys = _coordinates(values)
    figure = plt.figure()
    axes = figure.add_subplot(111)
    axes.scatter(xs, ys, s=1, color="0.8")
    order = np.asarray(vertices, dtype=int)
    axes.plot(xs[order], ys[order], color="tab:red", linewidth=1.5, label="órbita sombra")
    axes.legend()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    return _finish(figure, out_dir / path_name)

def write_indicators_csv(results: dict, out_dir) -> Path:
    """Grava `indicators.csv`: uma linha por ponto da grade e uma coluna por indicador."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "indicators.csv"
    grid = results["sweep"]["grid"]
    indicators = results["indicators"]
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["parameter", *INDICATORS])
        for index, parameter in enumerate(grid):
            row = [format(float(parameter), ".12g")]
            for name in INDICATORS:
                series = indicators.get(name, [])
                value = series[index] if index < len(series) else None
                if value is None or not math.isfinite(float(value)):
                    row.append("")
                else:
                    row.append(format(float(value), ".12g"))
            writer.writerow(row)
    return path


_PRECURSOR_TITLES = {
    "variance": "Variância",
    "autocorrelation_lag1": "Autocorrelação (lag 1)",
    "motif_entropy": "Entropia dos motifs",
    "motif_excess": "Excesso de motifs",
    "irreversibility": "Irreversibilidade",
    "spectral_gap": "Lacuna espectral",
}
_PARAMETER_LABELS = {"rho": "ρ", "a": "a", "r": "r"}


def precursor_figure(results: dict, out_dir, path_name="precursor.png") -> Path:
    """Indicadores contra o parâmetro, com a transição e a faixa da linha de base."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    grid = np.asarray(results["sweep"]["grid"], dtype=float)
    xlabel = _PARAMETER_LABELS.get(results["sweep"]["parameter"], results["sweep"]["parameter"])
    transition = results.get("transition")
    verdicts = results.get("verdicts") or {}
    figure, axes = plt.subplots(2, 3, figsize=(12, 6))
    for axes_item, name in zip(axes.ravel(), INDICATORS):
        axes_item.set_title(_PRECURSOR_TITLES[name], fontsize=10)
        axes_item.set_xlabel(xlabel)
        raw = results["indicators"].get(name, [])
        values = np.array([np.nan if value is None else float(value) for value in raw], dtype=float)
        finite = np.isfinite(values)
        if not finite.any():
            axes_item.text(0.5, 0.5, "indisponível", ha="center", va="center", transform=axes_item.transAxes)
            continue
        axes_item.plot(grid[finite], values[finite], marker="o", markersize=3, linewidth=1)
        if transition is not None:
            axes_item.axvline(transition["grid_value"], color="tab:red", linestyle="--", linewidth=1)
        verdict = verdicts.get(name)
        if verdict and verdict.get("baseline_median") is not None and verdict.get("threshold") is not None:
            median, threshold = verdict["baseline_median"], verdict["threshold"]
            axes_item.axhspan(median - threshold, median + threshold, color="tab:blue", alpha=0.08)
    return _finish(figure, out_dir / path_name)


PAIR_COLUMNS = (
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
)


def _csv_cell(value, integer=False) -> str:
    if value is None:
        return ""
    if integer:
        return str(int(value))
    number = float(value)
    if not math.isfinite(number):
        return ""
    return format(number, ".12g")


def write_pairs_csv(results: dict, out_dir) -> Path:
    """Grava `pairs.csv`: uma linha por par (A, B) do estudo de ação."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "pairs.csv"
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(PAIR_COLUMNS)
        for pair in results.get("pairs", []):
            writer.writerow(
                [
                    " ".join(str(int(state)) for state in pair.get("sources", [])),
                    " ".join(str(int(state)) for state in pair.get("targets", [])),
                    _csv_cell(pair.get("divisions"), integer=True),
                    _csv_cell(pair.get("network_states"), integer=True),
                    _csv_cell(pair.get("action")),
                    _csv_cell(pair.get("steps"), integer=True),
                    _csv_cell(pair.get("rate")),
                    _csv_cell(pair.get("normalized_rate")),
                    _csv_cell(pair.get("gap")),
                    _csv_cell(pair.get("quasipotential_barrier")),
                    _csv_cell(pair.get("dirichlet_energy")),
                    "true" if pair.get("valid") else "false",
                    "" if pair.get("reason") is None else str(pair["reason"]),
                ]
            )
    return path


def _action_panel(axes, pairs, field, regression, title, label):
    magnitudes = []
    log_rates = []
    for pair in pairs:
        if pair.get("valid") and pair.get(field) is not None and pair.get("normalized_rate") is not None:
            rate = float(pair["normalized_rate"])
            magnitude = float(pair[field])
            if rate > 0 and math.isfinite(rate) and math.isfinite(magnitude):
                magnitudes.append(magnitude)
                log_rates.append(math.log(rate))
    axes.set_xlabel(label)
    axes.set_ylabel("ln k (taxa normalizada)")
    if magnitudes:
        xs = np.asarray(magnitudes, dtype=float)
        ys = np.asarray(log_rates, dtype=float)
        axes.scatter(xs, ys, label="pares (A, B)")
        slope, intercept = regression.get("slope"), regression.get("intercept")
        if slope is not None and intercept is not None:
            grid = np.linspace(xs.min(), xs.max(), 50)
            axes.plot(grid, -slope * grid + intercept, color="tab:red", label="ajuste")
            axes.plot(grid, -grid + intercept, color="0.4", linestyle="--", label="referência (inclinação 1)")
        axes.legend()
    else:
        axes.text(0.5, 0.5, "sem pares válidos", ha="center", va="center", transform=axes.transAxes)
    axes.set_title(f"{title}: {regression.get('verdict', '—')}")


def action_figure(results: dict, out_dir, path_name="action.png") -> Path:
    """Dois painéis: caminho único (S* × ln k) e quase-potencial (B × ln k)."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    figure, panels = plt.subplots(1, 2, figsize=(12, 5))
    pairs = results.get("pairs", [])
    _action_panel(panels[0], pairs, "action", results.get("regression") or {}, "Caminho único", "S* (ação do caminho mais provável)")
    _action_panel(
        panels[1],
        pairs,
        "quasipotential_barrier",
        results.get("quasipotential_regression") or {},
        "Quase-potencial",
        "B (barreira de quase-potencial)",
    )
    return _finish(figure, out_dir / path_name)
