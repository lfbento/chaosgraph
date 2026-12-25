"""Comparação experimental do chaosgraph com pacotes existentes.

Rodar com os pacotes de comparação num ambiente temporário:

    uv run --with deeptime --with ts2vg --with ts2net --with nolds \
        python benchmarks/compare_packages.py

Grava ``benchmarks/results.json`` com todos os números medidos.
"""

from __future__ import annotations

import importlib.metadata as metadata
import json
import platform
import time
from pathlib import Path

import numpy as np
from sklearn.metrics import adjusted_rand_score

import nolds
import ts2net_rs
from deeptime.markov.msm import MaximumLikelihoodMSM
from ts2vg import HorizontalVG, NaturalVG

from chaosgraph.diagnostics import lyapunov_exponent
from chaosgraph.network import build_network, partition_grid, partition_kmeans
from chaosgraph.recurrence import recurrence_network
from chaosgraph.regimes import pcca_plus
from chaosgraph.systems import henon, logistic, lorenz
from chaosgraph.tpt import reactive_flux
from chaosgraph.validation import chapman_kolmogorov
from chaosgraph.visibility import visibility_graph

OUT = Path(__file__).resolve().parent / "results.json"
SLOW = (0.0, 0.0, 0.0)


def timed(fn):
    start = time.perf_counter()
    value = fn()
    return value, time.perf_counter() - start


def nearest_state(centroids: np.ndarray, point) -> int:
    return int(np.argmin(np.linalg.norm(centroids - np.asarray(point, dtype=float), axis=1)))


def signature_accuracy(labels: np.ndarray, centroids: np.ndarray) -> float:
    x_sign = (centroids[:, 0] > 0).astype(int)
    return float(max(np.mean(labels == x_sign), np.mean(labels != x_sign)))


def compare_msm(seed: int, clusters: int) -> dict:
    points = lorenz(100000, seed=seed)
    partition = partition_kmeans(points, clusters=clusters, seed=seed)
    network, cg_network_s = timed(lambda: build_network(partition, lag=20, dt=0.01))
    labels = network.labels
    msm, dt_msm_s = timed(lambda: MaximumLikelihoodMSM(lagtime=20, reversible=False).fit_fetch(labels))
    record = {
        "parameters": {"length": 100000, "lag": 20, "dt": 0.01, "clusters": clusters, "seed": seed},
        "states": {"chaosgraph": network.n_states, "deeptime": msm.n_states},
        "stationary_max_abs_diff": float(np.max(np.abs(network.stationary - msm.stationary_distribution))),
        "timing_s": {"chaosgraph_build": cg_network_s, "deeptime_estimate": dt_msm_s},
    }

    a = nearest_state(network.centroids, (-8.485, -8.485, 27.0))
    b = nearest_state(network.centroids, (8.485, 8.485, 27.0))
    cg_flux, cg_tpt_s = timed(lambda: reactive_flux(network, [a], [b]))
    dt_flux, dt_tpt_s = timed(lambda: msm.reactive_flux([a], [b]))
    record["tpt"] = {
        "source_state": a,
        "target_state": b,
        "committor_max_abs_diff": float(np.max(np.abs(cg_flux.forward_committor - dt_flux.forward_committor))),
        "flux_chaosgraph": cg_flux.rate,
        "flux_deeptime_total_flux": float(dt_flux.total_flux),
        "flux_relative_diff": float(abs(cg_flux.rate - dt_flux.total_flux) / cg_flux.rate),
        "timing_s": {"chaosgraph": cg_tpt_s, "deeptime": dt_tpt_s},
    }

    cg_regime, cg_pcca_s = timed(lambda: pcca_plus(network, 2))
    msm_rev, dt_rev_s = timed(lambda: MaximumLikelihoodMSM(lagtime=20, reversible=True).fit_fetch(labels))
    dt_pcca, dt_pcca_s = timed(lambda: msm_rev.pcca(2))
    dt_labels = np.argmax(dt_pcca.memberships, axis=1)
    record["pcca"] = {
        "chaosgraph": {
            "sizes": np.bincount(cg_regime.labels).tolist(),
            "lobe_accuracy": signature_accuracy(cg_regime.labels, network.centroids),
        },
        "deeptime": {
            "sizes": np.bincount(dt_labels).tolist(),
            "lobe_accuracy": signature_accuracy(dt_labels, network.centroids),
        },
        "agreement_ari": float(adjusted_rand_score(cg_regime.labels, dt_labels)),
        "timing_s": {
            "chaosgraph": cg_pcca_s,
            "deeptime_estimate": dt_rev_s,
            "deeptime_pcca": dt_pcca_s,
        },
    }

    ck_cg, cg_ck_s = timed(lambda: chapman_kolmogorov(network, max_multiple=5))
    msms, dt_ck_s = timed(
        lambda: [MaximumLikelihoodMSM(lagtime=m * 20, reversible=True).fit_fetch(labels) for m in range(1, 6)]
    )
    ck_dt, dt_ck_test_s = timed(lambda: msms[0].ck_test(msms, n_metastable_sets=2, err_est=False))
    estimates = np.real(ck_dt.estimates[1:])
    predictions = np.real(ck_dt.predictions[1:])
    record["chapman_kolmogorov"] = {
        "chaosgraph": {
            "verdict": ck_cg.verdict,
            "errors": [float(e) for e in ck_cg.errors],
            "total_variation_mean": float(ck_cg.total_variation),
            "timing_s": cg_ck_s,
        },
        "deeptime": {
            "lagtimes": [float(x) for x in ck_dt.lagtimes],
            "max_abs_set_probability_diff": float(np.max(np.abs(estimates - predictions))),
            "timing_s": {"models": dt_ck_s, "test": dt_ck_test_s},
        },
    }
    return record


def compare_grid_partition(seed: int, divisions: int) -> dict:
    points = lorenz(100000, seed=seed)
    network = build_network(partition_grid(points, divisions=divisions), lag=20, dt=0.01)
    cg_regime = pcca_plus(network, 2)
    msm_rev = MaximumLikelihoodMSM(lagtime=20, reversible=True).fit_fetch(network.labels)
    dt_labels = np.argmax(msm_rev.pcca(2).memberships, axis=1)
    return {
        "parameters": {"length": 100000, "lag": 20, "dt": 0.01, "divisions": divisions, "seed": seed},
        "states": network.n_states,
        "chaosgraph": {
            "sizes": np.bincount(cg_regime.labels).tolist(),
            "lobe_accuracy": signature_accuracy(cg_regime.labels, network.centroids),
        },
        "deeptime": {
            "sizes": np.bincount(dt_labels).tolist(),
            "lobe_accuracy": signature_accuracy(dt_labels, network.centroids),
        },
    }


def compare_visibility() -> list[dict]:
    records = []
    for length in (10_000, 100_000, 1_000_000):
        series = logistic(length, seed=0)
        for kind in ("nvg", "hvg"):
            cg_graph, cg_s = timed(lambda: visibility_graph(series, kind))
            builder = NaturalVG() if kind == "nvg" else HorizontalVG()
            ts2vg_graph, ts2vg_s = timed(lambda: builder.build(series))
            edges = {"chaosgraph": int(cg_graph.nnz // 2), "ts2vg": int(ts2vg_graph.n_edges), "ts2net": None}
            timing = {"chaosgraph": cg_s, "ts2vg": ts2vg_s, "ts2net": None}
            # A implementação NVG do ts2net é O(n·média de visibilidade) e leva
            # ~15 s em 10^5 pontos; acima disso não é viável medir aqui.
            if not (kind == "nvg" and length > 100_000):
                ts2net_edges, ts2net_s = timed(
                    lambda: (
                        ts2net_rs.nvg_edges_sweepline(series) if kind == "nvg" else ts2net_rs.hvg_edges(series)
                    ).shape[0]
                )
                edges["ts2net"] = int(ts2net_edges)
                timing["ts2net"] = ts2net_s
            records.append(
                {
                    "kind": kind,
                    "length": length,
                    "edges": edges,
                    "edges_equal": edges["chaosgraph"] == edges["ts2vg"] == edges["ts2net"]
                    if edges["ts2net"] is not None
                    else edges["chaosgraph"] == edges["ts2vg"],
                    "timing_s": timing,
                }
            )
    return records


def compare_lyapunov() -> dict:
    series = logistic(10000, seed=0, transient=1000)
    cg_result, cg_s = timed(lambda: lyapunov_exponent(series))
    nolds_value, nolds_s = timed(lambda: nolds.lyap_r(series, emb_dim=2, lag=1))
    nolds_tuned, nolds_tuned_s = timed(lambda: nolds.lyap_r(series, emb_dim=3, lag=1, trajectory_len=10))
    return {
        "system": "logistic r=4, N=10000, transient=1000",
        "theory": float(np.log(2.0)),
        "chaosgraph": float(cg_result.exponent),
        "nolds": float(nolds_value),
        "nolds_params": {"emb_dim": 2, "lag": 1},
        "nolds_tuned": float(nolds_tuned),
        "nolds_tuned_params": {"emb_dim": 3, "lag": 1, "trajectory_len": 10},
        "timing_s": {"chaosgraph": cg_s, "nolds": nolds_s, "nolds_tuned": nolds_tuned_s},
    }


def compare_recurrence() -> dict:
    points = henon(1000, seed=0)
    epsilon = 0.05
    network, cg_s = timed(lambda: recurrence_network(points, epsilon=epsilon))
    cg_edges = int(network.adjacency.nnz // 2)
    adjacency, ts2net_s = timed(lambda: ts2net_rs.rn_adj_epsilon(points, epsilon, "euclidean", 0))
    return {
        "system": "henon N=1000, epsilon=0.05",
        "edges": {"chaosgraph": cg_edges, "ts2net": int(adjacency.sum() // 2)},
        "edges_equal": cg_edges == int(adjacency.sum() // 2),
        "timing_s": {"chaosgraph": cg_s, "ts2net": ts2net_s},
    }


def main() -> None:
    sections = [
        ("lorenz_msm_kmeans", lambda: compare_msm(seed=0, clusters=60)),
        ("lorenz_msm_grid", lambda: compare_grid_partition(seed=0, divisions=20)),
        ("visibility", compare_visibility),
        ("lyapunov", compare_lyapunov),
        ("recurrence", compare_recurrence),
    ]
    results = {
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "chaosgraph": metadata.version("chaosgraph"),
            "deeptime": metadata.version("deeptime"),
            "ts2vg": metadata.version("ts2vg"),
            "ts2net": metadata.version("ts2net"),
            "nolds": metadata.version("nolds"),
        },
    }
    for name, runner in sections:
        print(f"running {name}", flush=True)
        results[name] = runner()
    OUT.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
