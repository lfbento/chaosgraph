"""Gera as figuras do paper a partir de benchmarks/results.json."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RESULTS = json.loads((ROOT / "benchmarks" / "results.json").read_text(encoding="utf-8"))
OUT = Path(__file__).resolve().parent / "figures"
OUT.mkdir(exist_ok=True)


def visibility_panel(axes):
    records = RESULTS["visibility"]
    labels = []
    tools = ("chaosgraph", "ts2vg", "ts2net")
    colors = {"chaosgraph": "#1f77b4", "ts2vg": "#ff7f0e", "ts2net": "#2ca02c"}
    length = 1_000_000
    positions = []
    for i, kind in enumerate(("hvg", "nvg")):
        record = next(r for r in records if r["kind"] == kind and r["length"] == length)
        base = i * 1.0
        for j, tool in enumerate(tools):
            value = record["timing_s"][tool]
            x = base + (j - 1) * 0.25
            if value is None:
                axes.text(x, 0.0015, "n/d", ha="center", va="bottom", fontsize=8)
                continue
            axes.bar(x, value, width=0.22, color=colors[tool], label=tool if i == 0 else None)
        labels.append((base, kind.upper()))
    axes.set_yscale("log")
    axes.set_ylim(1e-3, 30)
    axes.set_xticks([b for b, _ in labels])
    axes.set_xticklabels([name for _, name in labels])
    axes.set_ylabel("tempo de construção (s)")
    axes.set_title("Visibilidade, N = 10$^6$")
    axes.legend(fontsize=7.5, frameon=False, loc="upper left")
    axes.grid(axis="y", alpha=0.3)


def lorenz_panel(axes):
    msm = RESULTS["lorenz_msm_kmeans"]
    lyap = RESULTS["lyapunov"]
    groups = [
        ("rede MSM", msm["timing_s"]["chaosgraph_build"], msm["timing_s"]["deeptime_estimate"], "deeptime"),
        ("TPT", msm["tpt"]["timing_s"]["chaosgraph"], msm["tpt"]["timing_s"]["deeptime"], "deeptime"),
        (
            "PCCA+",
            msm["pcca"]["timing_s"]["chaosgraph"],
            msm["pcca"]["timing_s"]["deeptime_estimate"] + msm["pcca"]["timing_s"]["deeptime_pcca"],
            "deeptime",
        ),
        ("Lyapunov", lyap["timing_s"]["chaosgraph"], lyap["timing_s"]["nolds_tuned"], "nolds"),
    ]
    x = np.arange(len(groups))
    axes.bar(x - 0.18, [g[1] for g in groups], width=0.36, color="#1f77b4", label="chaosgraph")
    other = [g[2] for g in groups]
    axes.bar(x + 0.18, other, width=0.36, color="#ff7f0e", label="pacote existente")
    for i, g in enumerate(groups):
        axes.text(i, max(g[1], g[2]) * 1.35, g[3], ha="center", fontsize=7, color="0.3")
    axes.set_yscale("log")
    axes.set_xticks(x)
    axes.set_xticklabels([g[0] for g in groups])
    axes.set_ylabel("tempo (s)")
    axes.set_title("Operações (Lorenz k-means 60 / logístico)")
    axes.legend(fontsize=8, frameon=False)
    axes.grid(axis="y", alpha=0.3)
    axes.set_ylim(0.0015, 20)


figure, (left, right) = plt.subplots(1, 2, figsize=(9.2, 3.6), dpi=200)
visibility_panel(left)
lorenz_panel(right)
figure.tight_layout()
figure.savefig(OUT / "comparison.png")
print("figura salva em", OUT / "comparison.png")
