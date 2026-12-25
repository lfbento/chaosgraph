"""Linha de comando do chaosgraph.

Sete comandos: `analyze` (rede de transições completa), `recurrence`,
`visibility`, `symbolic`, `target`, `sweep` (varredura de parâmetro com veredito
de precursor) e `action` (estudo da lei de ação entre taxa reativa e caminho mais
provável). Toda a análise é computada antes de qualquer arquivo ser gravado: em
caso de falha, a pasta de saída permanece intacta.
"""

import argparse
import csv
import dataclasses
import sys
from pathlib import Path

import numpy as np

from chaosgraph import ChaosGraphError, __version__
from chaosgraph.action import run_action_study
from chaosgraph.cycles import elementary_cycles
from chaosgraph.diagnostics import lyapunov_stability, lyapunov_exponent
from chaosgraph.embedding import delay_embed, estimate_delay, estimate_dimension
from chaosgraph.errors import InputError
from chaosgraph.network import (
    build_network,
    network_from_labels,
    partition_grid,
    partition_kmeans,
    spectrum,
    split_cells,
)
from chaosgraph.paths import most_probable_path, shortest_time_path
from chaosgraph.precursor import run_sweep
from chaosgraph.recurrence import clustering_profile, recurrence_network
from chaosgraph.regimes import detect_regimes, suggest_regime_count
from chaosgraph.report import (
    action_figure,
    attractor_figure,
    clustering_figure,
    degree_figure,
    network_figure,
    paths_figure,
    precursor_figure,
    save_network,
    shadow_orbit_figure,
    spectrum_figure,
    symbolic_graph_figure,
    write_indicators_csv,
    write_pairs_csv,
    write_results,
)
from chaosgraph.symbolic import cycles_by_minimal_period, symbolize, symbolic_network
from chaosgraph.systems import henon, logistic, lorenz
from chaosgraph.targeting import recurrence_graph, shadow_orbit
from chaosgraph.tpt import committors, corridors, reactive_flux
from chaosgraph.validation import chapman_kolmogorov
from chaosgraph.visibility import degree_distribution, directed_degrees, irreversibility, motif_profile, visibility_graph

SYSTEMS = {"lorenz": lorenz, "henon": henon, "logistic": logistic}


def _number(field):
    try:
        return float(field)
    except ValueError:
        return None


def read_series(path, columns=None) -> np.ndarray:
    """Lê uma série de um arquivo CSV: uma coluna numérica por dimensão."""
    path = Path(path)
    try:
        with open(path, newline="", encoding="utf-8") as handle:
            rows = [(number, row) for number, row in enumerate(csv.reader(handle), start=1) if row and any(f.strip() for f in row)]
    except OSError as error:
        raise InputError(f"Não foi possível ler o arquivo {path}: {error.strerror}.") from error
    if not rows:
        raise InputError(f"O arquivo {path} está vazio.")
    header = None
    first_line, first = rows[0]
    if any(_number(field) is None for field in first):
        header = [field.strip() for field in first]
        rows = rows[1:]
        if not rows:
            raise InputError(f"O arquivo {path} tem cabeçalho, mas nenhuma linha de dados.")
    width = len(rows[0][1])
    data = np.empty((len(rows), width))
    for index, (line, row) in enumerate(rows):
        if len(row) != width:
            raise InputError(f"A linha {line} tem {len(row)} colunas, mas o arquivo tem {width}.")
        for column, field in enumerate(row):
            value = _number(field)
            if value is None:
                raise InputError(f"O valor {field.strip()!r} da linha {line} não é número.")
            data[index, column] = value
    del first_line
    if columns:
        selected = []
        for item in columns:
            if header is not None and item in header:
                selected.append(header.index(item))
            elif item.lstrip("-").isdigit():
                selected.append(int(item))
            else:
                raise InputError(f"Coluna {item!r} não encontrada no arquivo {path}.")
        data = data[:, selected]
    return data


def _load_input(args) -> np.ndarray:
    """Devolve a série pedida: de um CSV ou de um sistema de referência."""
    if (args.series is None) == (args.system is None):
        raise InputError("Informe exatamente uma entrada: --series (arquivo CSV) ou --system (sistema de referência).")
    if args.series is not None:
        columns = args.columns.split(",") if args.columns else None
        return read_series(args.series, columns)
    generator = SYSTEMS[args.system]
    if args.system == "lorenz":
        series = generator(args.length, dt=args.dt, seed=args.seed)
    elif args.system == "henon":
        series = generator(args.length, seed=args.seed)
    else:
        series = generator(args.length, seed=args.seed)[:, None]
    if args.columns:
        indexes = [int(item) for item in args.columns.split(",")]
        series = series[:, indexes]
    return series


def _state_ids(text, option):
    try:
        values = [int(item) for item in text.split(",")]
    except ValueError as error:
        raise InputError(f"O parâmetro {option} deve conter identificadores de estado separados por vírgula.") from error
    if not values:
        raise InputError(f"O parâmetro {option} não pode ser vazio.")
    return values


def _cmd_analyze(args) -> int:
    series = _load_input(args)
    if series.shape[1] == 1:
        scalar = series[:, 0]
        delay = args.delay if args.delay is not None else estimate_delay(scalar, max_lag=args.max_lag).require()
        dim = args.dim if args.dim is not None else estimate_dimension(scalar, delay, max_dim=args.max_dim).require()
        points = delay_embed(scalar, delay, dim)
        embedding = {"delay": delay, "dim": dim, "estimados": args.delay is None or args.dim is None}
    else:
        if args.delay is not None or args.dim is not None:
            raise InputError("Os parâmetros --delay e --dim só se aplicam a séries univariadas.")
        delay, dim = None, None
        points = series
        embedding = {"delay": None, "dim": None, "estimados": False, "nota": "série multivariada: incorporação não necessária"}
    lag = args.lag if args.lag is not None else (delay or 1)
    if args.partition == "grid":
        partition = partition_grid(points, divisions=args.divisions)
    else:
        partition = partition_kmeans(points, clusters=args.clusters, seed=args.seed)
    network = build_network(partition, lag=lag, order=args.order, dt=args.dt)
    modes = spectrum(network)
    suggested = suggest_regime_count(network)
    if args.regimes is not None or suggested >= 2:
        regime_result = detect_regimes(network, method=args.regime_method, count=args.regimes, seed=args.seed)
    else:
        regime_result = None
    validation = chapman_kolmogorov(network, max_multiple=args.ck_multiples, tolerance=args.ck_tolerance)
    split = split_cells(network, points) if network.order == 1 else None

    regime_labels = regime_result.labels if regime_result is not None else np.zeros(network.n_states, dtype=int)
    results = {
        "embedding": embedding,
        "partition": {"kind": partition.kind, "states": partition.n_states},
        "network": {
            "states": network.n_states,
            "lag": network.lag,
            "order": network.order,
            "dt": network.dt,
            "dropped_states": network.dropped_states,
            "dropped_transitions": network.dropped_transitions,
        },
        "stationary": network.stationary,
        "spectrum": {
            "eigenvalues": modes.eigenvalues,
            "slow_values": modes.slow_values,
            "timescales": modes.timescales,
            "reducible": modes.reducible,
            "suggested_regimes": suggested,
        },
        "regimes": (
            {"method": regime_result.method, "count": regime_result.count, "labels": regime_labels}
            if regime_result is not None
            else {"method": None, "count": 1, "labels": regime_labels, "nota": "sem modos lentos: sem regimes metaestáveis"}
        ),
        "markov_validation": {
            "lags": validation.lags,
            "errors": validation.errors,
            "total_variation": validation.total_variation,
            "verdict": validation.verdict,
            "first_failed_lag": validation.first_failed_lag,
            "recommendation": validation.recommendation,
        },
    }
    if split is not None:
        results["split_cells"] = {"states": split.split_states, "risk_edges": split.risk_edges, "max_step": split.max_step}
    net_flux = None
    path_states = None
    if args.source is not None or args.target is not None:
        if args.source is None or args.target is None:
            raise InputError("Informe --source e --target juntos, para calcular caminhos e TPT.")
        sources = _state_ids(args.source, "--source")
        targets = _state_ids(args.target, "--target")
        probable = most_probable_path(network, sources, targets)
        minimum = shortest_time_path(network, sources, targets)
        flux = reactive_flux(network, sources, targets)
        decomposition = corridors(flux, sources, targets)
        results["paths"] = {
            "most_probable": dataclasses.asdict(probable),
            "shortest_time": dataclasses.asdict(minimum),
        }
        results["tpt"] = {
            "forward_committor": flux.forward_committor,
            "backward_committor": flux.backward_committor,
            "rate": flux.rate,
            "corridors": [dataclasses.asdict(item) for item in decomposition.corridors],
            "coverage": decomposition.coverage,
        }
        net_flux = flux.net_flux
        path_states = probable.states

    out_dir = Path(args.out)
    point_colors = regime_labels[network.sample_labels]
    write_results(results, out_dir)
    save_network(network, out_dir, regimes=regime_labels, net_flux=net_flux)
    attractor_figure(points, out_dir, regimes=point_colors)
    network_figure(network, out_dir, regimes=regime_labels)
    spectrum_figure(out_dir, timescales=modes.timescales, lags=validation.lags, errors=validation.errors)
    if path_states is not None:
        paths_figure(points, out_dir, path_states=path_states, corridors=decomposition.corridors)
    return 0


def _cmd_recurrence(args) -> int:
    series = _load_input(args)
    network = recurrence_network(
        series,
        epsilon=args.epsilon,
        theiler_window=args.theiler,
        max_vertices=args.max_vertices,
        target_density=args.target_density,
    )
    profile = clustering_profile(network)
    results = {
        "recurrence": {
            "epsilon": network.epsilon,
            "density": network.density,
            "stride": network.stride,
            "theiler_window": network.theiler_window,
            "vertices": int(network.adjacency.shape[0]),
        },
        "clustering": {
            "coefficients": profile.coefficients,
            "transitivity": profile.transitivity,
            "top": [{"vertex": int(index), "coefficient": coefficient, "time": int(network.times[index])} for index, coefficient in profile.top],
        },
    }
    out_dir = Path(args.out)
    write_results(results, out_dir)
    clustering_figure(profile, out_dir)
    return 0


def _cmd_visibility(args) -> int:
    series = _load_input(args)
    if series.shape[1] != 1:
        raise InputError("Os grafos de visibilidade se aplicam a séries univariadas.")
    scalar = series[:, 0]
    kinds = ["nvg", "hvg"] if args.kind == "both" else [args.kind]
    results = {"visibility": {}}
    distributions = {}
    for kind in kinds:
        graph = visibility_graph(scalar, kind=kind)
        distributions[kind.upper()] = degree_distribution(graph)
        results["visibility"][kind] = {
            "edges": int(graph.nnz // 2),
            "degree_distribution": {"degrees": distributions[kind.upper()][0], "frequencies": distributions[kind.upper()][1]},
        }
    results["visibility"]["irreversibility"] = irreversibility(scalar)
    results["visibility"]["motif_profile"] = motif_profile(scalar, kind="hvg")
    results["visibility"]["directed_degrees"] = {
        "out": directed_degrees(scalar, kind="hvg")[0],
        "in": directed_degrees(scalar, kind="hvg")[1],
    }
    out_dir = Path(args.out)
    write_results(results, out_dir)
    degree_figure(distributions, out_dir)
    return 0


def _cmd_symbolic(args) -> int:
    series = _load_input(args)
    if series.shape[1] != 1:
        raise InputError("A dinâmica simbólica se aplica a séries univariadas.")
    scalar = series[:, 0]
    thresholds = [float(item) for item in args.thresholds.split(",")]
    symbols = symbolize(scalar, thresholds)
    network = symbolic_network(symbols)
    cycles = elementary_cycles(network, args.max_cycle_length, points=scalar)
    results = {
        "symbols": {
            "thresholds": thresholds,
            "alphabet": sorted(set(int(item) for item in symbols)),
            "counts": {int(symbol): int((symbols == symbol).sum()) for symbol in sorted(set(int(item) for item in symbols))},
        },
        "symbolic_graph": {
            "transition": network.transition.toarray(),
            "counts": network.counts.toarray(),
        },
        "cycles": [
            {
                "states": list(cycle.states),
                "minimal_period": len(cycle.states),
                "probability": cycle.probability,
                "expected_flux": cycle.expected_flux,
                "return_distance": cycle.return_distance,
                "candidate": cycle.candidate.tolist() if cycle.candidate is not None else None,
            }
            for cycle in cycles
        ],
        "cycles_by_minimal_period": cycles_by_minimal_period(cycles),
    }
    out_dir = Path(args.out)
    write_results(results, out_dir)
    symbolic_graph_figure(network, out_dir)
    return 0


def _cmd_target(args) -> int:
    series = _load_input(args)
    graph = recurrence_graph(series, args.epsilon)
    orbit = shadow_orbit(graph, series, start=args.start, target=args.target, target_radius=args.target_radius)
    results = {
        "recurrence_graph": {"epsilon": graph.epsilon, "vertices": graph.n_vertices, "edges": int(graph.sources.size)},
        "shadow_orbit": dataclasses.asdict(orbit),
    }
    out_dir = Path(args.out)
    write_results(results, out_dir)
    shadow_orbit_figure(series, out_dir, orbit.vertices)
    return 0


def _parse_initial(text, system):
    if text is None:
        return None
    if system != "lorenz":
        raise InputError("O parâmetro initial (--initial) só se aplica ao sistema de Lorenz.")
    parts = text.split(",")
    try:
        initial = tuple(float(part) for part in parts)
    except ValueError as error:
        raise InputError("O parâmetro initial deve conter três números separados por vírgula.") from error
    if len(initial) != 3:
        raise InputError("O parâmetro initial deve conter três números separados por vírgula.")
    return initial


def _cmd_sweep(args) -> int:
    initial = _parse_initial(args.initial, args.system)
    results = run_sweep(
        args.system,
        args.start,
        args.stop,
        args.steps,
        length=args.length,
        dt=args.dt,
        transient=args.transient,
        seed=args.seed,
        initial=initial,
        transition=args.transition,
        z=args.z,
        min_lead=args.min_lead,
        delay=args.delay,
        dim=args.dim,
        divisions=args.divisions,
        lag=args.lag,
        surrogates=args.surrogates,
        surrogate_seed=args.seed,
    )
    out_dir = Path(args.out)
    write_results(results, out_dir)
    write_indicators_csv(results, out_dir)
    precursor_figure(results, out_dir)
    return 0


def _parse_point(text, option):
    if text is None:
        return None
    try:
        values = tuple(float(part) for part in text.split(","))
    except ValueError as error:
        raise InputError(f"O parâmetro {option} deve conter números separados por vírgula.") from error
    return values


def _parse_int_list(text, option):
    try:
        return [int(part) for part in text.split(",")]
    except ValueError as error:
        raise InputError(f"O parâmetro {option} deve conter inteiros separados por vírgula.") from error


def _cmd_action(args) -> int:
    results = run_action_study(
        args.system,
        args.family,
        length=args.length,
        dt=args.dt,
        transient=args.transient,
        seed=args.seed,
        lag=args.lag,
        divisions=args.divisions,
        delay=args.delay,
        dim=args.dim,
        order=args.order,
        ck_multiples=args.ck_multiples,
        ck_tolerance=args.ck_tolerance,
        source_state=args.source_state,
        targets=args.targets,
        anchor_a=_parse_point(args.anchor_a, "anchor_a"),
        anchor_b=_parse_point(args.anchor_b, "anchor_b"),
        sizes=_parse_int_list(args.sizes, "sizes"),
        neighborhood=args.neighborhood,
        resolutions=_parse_int_list(args.resolutions, "resolutions"),
    )
    out_dir = Path(args.out)
    write_results(results, out_dir)
    write_pairs_csv(results, out_dir)
    action_figure(results, out_dir)
    return 0


def build_parser() -> argparse.ArgumentParser:
    """Monta o parser com todos os comandos e suas opções."""
    parser = argparse.ArgumentParser(
        prog="chaosgraph",
        description="Análise de sistemas caóticos por teoria dos grafos.",
    )
    parser.add_argument("--version", action="version", version=f"chaosgraph {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    def add_input(command):
        command.add_argument("--series", help="arquivo CSV com a série (uma coluna por dimensão)")
        command.add_argument("--columns", help="colunas a usar, por nome ou índice, separadas por vírgula")
        command.add_argument("--system", choices=sorted(SYSTEMS), help="sistema de referência em vez de arquivo")
        command.add_argument("--length", type=int, default=10000, help="comprimento da série do sistema de referência")
        command.add_argument("--dt", type=float, default=0.01, help="intervalo de amostragem")
        command.add_argument("--seed", type=int, default=0, help="semente de aleatoriedade")
        command.add_argument("--out", default="saida", help="pasta de saída")

    analyze = subparsers.add_parser("analyze", help="análise completa da rede de transições")
    add_input(analyze)
    analyze.add_argument("--delay", type=int, help="atraso de incorporação (padrão: estimado)")
    analyze.add_argument("--dim", type=int, help="dimensão de imersão (padrão: estimada)")
    analyze.add_argument("--max-lag", type=int, default=100, help="teto de atrasos para a estimativa")
    analyze.add_argument("--max-dim", type=int, default=10, help="teto de dimensões para a estimativa")
    analyze.add_argument("--lag", type=int, help="defasagem da rede em amostras (padrão: o atraso)")
    analyze.add_argument("--order", type=int, default=1, help="ordem da rede (r-gramas)")
    analyze.add_argument("--partition", choices=["grid", "kmeans"], default="grid")
    analyze.add_argument("--divisions", type=int, default=20, help="divisões por eixo na grade")
    analyze.add_argument("--clusters", type=int, default=500, help="grupos no k-means")
    analyze.add_argument("--regime-method", choices=["pcca", "infomap", "leiden"], default="pcca")
    analyze.add_argument("--regimes", type=int, help="número de regimes (padrão: sugerido)")
    analyze.add_argument("--source", help="estados de origem, separados por vírgula")
    analyze.add_argument("--target", help="estados de destino, separados por vírgula")
    analyze.add_argument("--ck-multiples", type=int, default=5, help="maior múltiplo k no teste de Chapman-Kolmogorov")
    analyze.add_argument("--ck-tolerance", type=float, default=1.5, help="tolerância do qui-quadrado reduzido")
    analyze.set_defaults(func=_cmd_analyze)

    recurrence = subparsers.add_parser("recurrence", help="rede de recorrência e agrupamento local")
    add_input(recurrence)
    recurrence.add_argument("--epsilon", type=float, help="raio ε (padrão: pela densidade alvo)")
    recurrence.add_argument("--theiler", type=int, default=0, help="janela de Theiler em amostras")
    recurrence.add_argument("--max-vertices", type=int, default=20000, help="teto de vértices")
    recurrence.add_argument("--target-density", type=float, default=0.02, help="densidade de arestas alvo")
    recurrence.set_defaults(func=_cmd_recurrence)

    visibility = subparsers.add_parser("visibility", help="grafos de visibilidade")
    add_input(visibility)
    visibility.add_argument("--kind", choices=["nvg", "hvg", "both"], default="both")
    visibility.set_defaults(func=_cmd_visibility)

    symbolic = subparsers.add_parser("symbolic", help="dinâmica simbólica e ciclos")
    add_input(symbolic)
    symbolic.add_argument("--thresholds", required=True, help="limiares crescentes, separados por vírgula")
    symbolic.add_argument("--max-cycle-length", type=int, default=4, help="comprimento máximo dos ciclos")
    symbolic.set_defaults(func=_cmd_symbolic)

    target = subparsers.add_parser("target", help="órbita sombra até um alvo")
    add_input(target)
    target.add_argument("--epsilon", type=float, required=True, help="raio ε das recorrências")
    target.add_argument("--start", type=int, required=True, help="índice da amostra de partida")
    target.add_argument("--target", type=int, required=True, help="índice da amostra alvo")
    target.add_argument("--target-radius", type=float, required=True, help="raio da vizinhança do alvo")
    target.set_defaults(func=_cmd_target)

    sweep = subparsers.add_parser("sweep", help="varredura de parâmetro com veredito de precursor")
    sweep.add_argument("--system", choices=sorted(SYSTEMS), required=True, help="sistema de referência")
    sweep.add_argument("--from", dest="start", type=float, required=True, help="extremo inicial da grade")
    sweep.add_argument("--to", dest="stop", type=float, required=True, help="extremo final da grade")
    sweep.add_argument("--steps", type=int, required=True, help="número de pontos da grade")
    sweep.add_argument("--length", type=int, default=5000, help="comprimento da série por ponto da grade")
    sweep.add_argument("--dt", type=float, default=0.01, help="intervalo de amostragem (Lorenz)")
    sweep.add_argument("--transient", type=float, help="transiente descartado (padrão: o do gerador)")
    sweep.add_argument("--seed", type=int, default=0, help="semente de aleatoriedade")
    sweep.add_argument("--initial", help="condição inicial do Lorenz, no formato x,y,z")
    sweep.add_argument("--transition", type=float, help="valor do parâmetro da transição")
    sweep.add_argument("--z", type=float, default=3.0, help="limiar em múltiplos da escala da linha de base")
    sweep.add_argument("--min-lead", type=int, default=2, help="lead mínimo, em pontos da grade, para precursor")
    sweep.add_argument("--delay", type=int, default=1, help="atraso de incorporação da lacuna espectral")
    sweep.add_argument("--dim", type=int, default=2, help="dimensão de imersão da lacuna espectral")
    sweep.add_argument("--divisions", type=int, default=10, help="divisões por eixo na grade da rede espectral")
    sweep.add_argument("--lag", type=int, help="defasagem da rede espectral (padrão: o atraso)")
    sweep.add_argument("--surrogates", type=int, default=19, help="número de permutações do excesso de motifs")
    sweep.add_argument("--out", default="saida", help="pasta de saída")
    sweep.set_defaults(func=_cmd_sweep)

    action = subparsers.add_parser("action", help="estudo da lei de ação entre taxa reativa e caminho mais provável")
    action.add_argument("--system", choices=sorted(SYSTEMS), required=True, help="sistema de referência")
    action.add_argument("--length", type=int, default=20000, help="comprimento da série do sistema")
    action.add_argument("--dt", type=float, default=0.01, help="intervalo de amostragem (Lorenz)")
    action.add_argument("--transient", type=float, help="transiente descartado (padrão: o do gerador)")
    action.add_argument("--seed", type=int, default=0, help="semente de aleatoriedade")
    action.add_argument("--lag", type=int, default=1, help="defasagem da rede em amostras")
    action.add_argument("--divisions", type=int, default=20, help="divisões por eixo na grade")
    action.add_argument("--delay", type=int, default=1, help="atraso de incorporação (logístico)")
    action.add_argument("--dim", type=int, default=2, help="dimensão de imersão (logístico)")
    action.add_argument("--order", type=int, default=1, help="ordem da rede (r-gramas)")
    action.add_argument("--ck-multiples", type=int, default=5, help="maior múltiplo no teste de Chapman-Kolmogorov")
    action.add_argument("--ck-tolerance", type=float, default=1.5, help="tolerância do teste de Chapman-Kolmogorov")
    action.add_argument("--family", choices=["targets", "neighborhoods", "resolutions"], required=True, help="família de pares")
    action.add_argument("--source-state", type=int, help="estado de origem na família de alvos")
    action.add_argument("--targets", type=int, default=40, help="número de alvos na família de alvos")
    action.add_argument("--anchor-a", help="ancoragem A, coordenadas separadas por vírgula")
    action.add_argument("--anchor-b", help="ancoragem B, coordenadas separadas por vírgula")
    action.add_argument("--sizes", default="1,2,3,5,10,20", help="tamanhos dos bairros, separados por vírgula")
    action.add_argument("--neighborhood", type=int, default=5, help="tamanho do bairro na família de resoluções")
    action.add_argument("--resolutions", default="8,10,12,15,20,25", help="divisões da grade na família de resoluções")
    action.add_argument("--out", default="saida", help="pasta de saída")
    action.set_defaults(func=_cmd_action)
    return parser


def main(argv=None) -> int:
    """Executa a linha de comando e devolve o código de saída."""
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except ChaosGraphError as error:
        print(f"Erro: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
