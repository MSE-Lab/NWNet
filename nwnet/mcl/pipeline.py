from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from nwnet.core.io_utils import ensure_dir, write_json, write_tsv
from nwnet.core.memory import release_memory
from nwnet.core.progress import log, progress_bar, stage
from nwnet.core.scheduler import choose_cpu_layout
from nwnet.core.signatures import node_signature, stable_digest
from nwnet.parameters import MclParameters

from .adaptive import CcMclDecision, decide_cc_action
from .graph_io import MclEdge, nodes_from_edges, read_clusters, read_optimized_network, stream_optimized_network_to_abc, write_clusters
from .jobs import AdaptiveMclJob, is_job_complete, write_done_status, write_failed_status
from .louvain import component_edge_lists, connected_components, density, require_igraph
from .mcl_runner import run_mcl, run_mcl_from_abc


def run_pipeline(parameters: MclParameters) -> dict[str, object]:
    stage("Stage 3: MCL clustering")
    log(f"MCL mode: {parameters.mcl_mode}")
    if parameters.mcl_mode == "global":
        return run_global_pipeline(parameters)
    if parameters.mcl_mode == "adaptive":
        log(f"Reading optimized network: {parameters.input_network}")
        edges = read_optimized_network(parameters.input_network)
        log(f"MCL input edges: {len(edges)}")
        summary = run_adaptive_pipeline(parameters, edges)
        del edges
        release_memory()
        return summary
    raise ValueError(f"Unsupported mcl_mode: {parameters.mcl_mode}")


def run_global_pipeline(parameters: MclParameters) -> dict[str, object]:
    output_dir = parameters.output_dir / "global"
    ensure_dir(parameters.output_dir / "metrics")
    ensure_dir(output_dir)
    mcl_threads = max(1, parameters.cpus)
    input_path = output_dir / "input_network.tsv"
    log(f"Streaming optimized network to MCL abc: {input_path}")
    input_stats = stream_optimized_network_to_abc(parameters.input_network, input_path)
    log(f"MCL input edges: {input_stats.edge_count}")
    log(f"Global MCL threads: {mcl_threads}")
    clusters = run_mcl_from_abc(input_path, output_dir, parameters.mcl_executable, parameters.inflation, threads=mcl_threads)
    log(f"Global MCL inflation: {parameters.inflation}")
    log(f"Global MCL clusters: {len(clusters)}")
    write_clusters(output_dir / "clusters.tsv", clusters)
    log(f"Wrote MCL clusters: {output_dir / 'clusters.tsv'}")
    write_json(
        output_dir / "mcl_params.json",
        {
            "mcl_mode": "global",
            "inflation": parameters.inflation,
            "mcl_executable": parameters.mcl_executable,
            "mcl_threads": mcl_threads,
        },
    )
    write_metrics(
        parameters,
        input_node_count=input_stats.node_count,
        input_edge_count=input_stats.edge_count,
        clusters=clusters,
        decisions=[],
        mode="global",
    )
    summary = {
        "mcl_mode": "global",
        "input_node_count": input_stats.node_count,
        "input_edge_count": input_stats.edge_count,
        "cluster_count": len(clusters),
    }
    del clusters
    release_memory()
    return summary


def run_adaptive_pipeline(parameters: MclParameters, edges: list[MclEdge]) -> dict[str, object]:
    output_dir = parameters.output_dir / "adaptive"
    metrics_dir = parameters.output_dir / "metrics"
    jobs_dir = parameters.output_dir / "adaptive_jobs"
    ensure_dir(output_dir)
    ensure_dir(metrics_dir)
    ensure_dir(jobs_dir)

    components = connected_components(edges)
    log(f"Adaptive MCL connected components: {len(components)}")
    log(f"Small CC threshold: {parameters.min_cc_size_for_adaptive_mcl}")
    large_cc_count = sum(1 for component in components if len(component) >= parameters.min_cc_size_for_adaptive_mcl)
    if large_cc_count:
        log(f"Large CCs requiring Louvain analysis: {large_cc_count}")
        require_igraph()
    cc_edges_by_id = component_edge_lists(edges, components)
    decisions_by_cc: dict[int, CcMclDecision] = {}
    clusters: list[list[int]] = []
    runnable: list[tuple[CcMclDecision, list[MclEdge], AdaptiveMclJob]] = []
    large_jobs: list[tuple[int, set[int], list[MclEdge]]] = []
    for cc_id, component in enumerate(components):
        cc_edges = cc_edges_by_id[cc_id]
        if len(component) < parameters.min_cc_size_for_adaptive_mcl:
            decisions_by_cc[cc_id] = CcMclDecision(
                cc_id=cc_id,
                nodes=set(component),
                edge_count=len(cc_edges),
                density=density(len(component), len(cc_edges)),
                modularity=0.0,
                community_count=1,
                inflation=parameters.inflation,
                mcl_action="skip_small_cc",
            )
            clusters.append(sorted(component))
        else:
            large_jobs.append((cc_id, component, cc_edges))

    if large_jobs:
        max_workers = min(max(1, parameters.cpus), len(large_jobs))
        log(f"Running Louvain decisions: pending={len(large_jobs)}, parallel_jobs={max_workers}")
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = [
                executor.submit(decide_large_cc_action, parameters, cc_id, component, cc_edges)
                for cc_id, component, cc_edges in large_jobs
            ]
            completed = 0
            total = len(futures)
            for future in as_completed(futures):
                decision = future.result()
                decisions_by_cc[decision.cc_id] = decision
                if decision.mcl_action != "skip_small_cc":
                    cc_edges = cc_edges_by_id[decision.cc_id]
                    runnable.append((decision, cc_edges, build_adaptive_job(parameters, decision, cc_edges)))
                completed += 1
                progress_bar("Adaptive large CC analysis", completed, total)

    decisions = [decisions_by_cc[cc_id] for cc_id in range(len(components))]

    log(f"Adaptive CC decisions: skip_small={sum(1 for decision in decisions if decision.mcl_action == 'skip_small_cc')}, default_inflation={sum(1 for decision in decisions if decision.mcl_action == 'default_inflation')}, adaptive_inflation={sum(1 for decision in decisions if decision.mcl_action == 'adaptive_inflation')}")

    if runnable:
        log(f"Adaptive MCL jobs requiring external MCL: {len(runnable)}")
        pending = [
            (decision, cc_edges, job)
            for decision, cc_edges, job in runnable
            if parameters.force or not is_job_complete(job_dir(jobs_dir, decision.cc_id), job=job)
        ]
        log(f"Adaptive MCL pending jobs: {len(pending)}/{len(runnable)}")
        layout = choose_cpu_layout(parameters.cpus, len(pending), max_threads_per_job=parameters.cpus)
        if layout.parallel_jobs:
            log(
                "Adaptive MCL CPU layout: "
                f"parallel_jobs={layout.parallel_jobs}, "
                f"threads_per_job={layout.threads_per_job}, "
                f"used_cpus={layout.used_cpus}"
            )
            with ThreadPoolExecutor(max_workers=layout.parallel_jobs) as executor:
                futures = [
                    executor.submit(
                        run_one_adaptive_job,
                        parameters,
                        decision,
                        cc_edges,
                        jobs_dir,
                        layout.threads_per_job,
                        job,
                    )
                    for decision, cc_edges, job in pending
                ]
                completed = 0
                total = len(futures)
                for future in as_completed(futures):
                    future.result()
                    completed += 1
                    progress_bar("Adaptive MCL", completed, total)
        else:
            log("No pending adaptive MCL jobs; completed jobs are reused")

        for decision, _cc_edges, job in runnable:
            path = job_dir(jobs_dir, decision.cc_id)
            if is_job_complete(path, job=job):
                clusters.extend(read_clusters(path / "clusters.tsv"))

    clusters = sort_clusters(clusters)
    log(f"Adaptive MCL output clusters: {len(clusters)}")
    write_clusters(output_dir / "clusters.tsv", clusters)
    log(f"Wrote MCL clusters: {output_dir / 'clusters.tsv'}")
    write_json(
        output_dir / "mcl_params.json",
        {
            "mcl_mode": "adaptive",
            "min_cc_size_for_adaptive_mcl": parameters.min_cc_size_for_adaptive_mcl,
            "modularity_threshold": parameters.modularity_threshold,
            "inflation": parameters.inflation,
            "inflation_min": parameters.inflation_min,
            "inflation_max": parameters.inflation_max,
            "mcl_max_threads_per_job": parameters.cpus,
        },
    )
    write_adaptive_cc_metrics(metrics_dir / "adaptive_cc_metrics.tsv", decisions)
    input_node_count = len(nodes_from_edges(edges))
    input_edge_count = len(edges)
    cc_count = len(components)
    skip_small_cc_count = sum(1 for decision in decisions if decision.mcl_action == "skip_small_cc")
    default_inflation_cc_count = sum(1 for decision in decisions if decision.mcl_action == "default_inflation")
    adaptive_inflation_cc_count = sum(1 for decision in decisions if decision.mcl_action == "adaptive_inflation")
    cluster_count = len(clusters)
    write_metrics(
        parameters,
        input_node_count=input_node_count,
        input_edge_count=input_edge_count,
        clusters=clusters,
        decisions=decisions,
        mode="adaptive",
    )
    summary = {
        "mcl_mode": "adaptive",
        "input_node_count": input_node_count,
        "input_edge_count": input_edge_count,
        "cc_count": cc_count,
        "skip_small_cc_count": skip_small_cc_count,
        "default_inflation_cc_count": default_inflation_cc_count,
        "adaptive_inflation_cc_count": adaptive_inflation_cc_count,
        "cluster_count": cluster_count,
    }
    del components, cc_edges_by_id, decisions_by_cc, clusters, runnable, large_jobs, decisions
    release_memory()
    return summary


def decide_large_cc_action(
    parameters: MclParameters,
    cc_id: int,
    component: set[int],
    cc_edges: list[MclEdge],
) -> CcMclDecision:
    return decide_cc_action(
        cc_id,
        component,
        cc_edges,
        parameters.min_cc_size_for_adaptive_mcl,
        parameters.modularity_threshold,
        parameters.inflation,
        parameters.inflation_min,
        parameters.inflation_max,
    )


def run_one_adaptive_job(
    parameters: MclParameters,
    decision: CcMclDecision,
    edges: list[MclEdge],
    jobs_dir: Path,
    threads: int,
    job: AdaptiveMclJob,
) -> None:
    path = job_dir(jobs_dir, decision.cc_id)
    ensure_dir(path)
    write_json(
        path / "params.json",
        {
            "cc_id": decision.cc_id,
            "protein_count": len(decision.nodes),
            "edge_count": decision.edge_count,
            "density": decision.density,
            "modularity": decision.modularity,
            "community_count": decision.community_count,
            "inflation": decision.inflation,
            "mcl_action": decision.mcl_action,
            "mcl_threads": threads,
            },
        )
    try:
        clusters = run_mcl(edges, path, parameters.mcl_executable, decision.inflation, threads=threads)
        write_clusters(path / "clusters.tsv", clusters)
        write_done_status(path, job, len(clusters))
    except Exception as exc:
        write_failed_status(path, job, str(exc))
        raise


def write_adaptive_cc_metrics(path: Path, decisions: list[CcMclDecision]) -> None:
    write_tsv(
        path,
        ["cc_id", "protein_count", "edge_count", "density", "modularity", "community_count", "inflation", "mcl_action"],
        (
            [
                decision.cc_id,
                len(decision.nodes),
                decision.edge_count,
                f"{decision.density:.6g}",
                f"{decision.modularity:.6g}",
                decision.community_count,
                f"{decision.inflation:.6g}",
                decision.mcl_action,
            ]
            for decision in decisions
        ),
    )


def write_metrics(
    parameters: MclParameters,
    input_node_count: int,
    input_edge_count: int,
    clusters: list[list[int]],
    decisions: list[CcMclDecision],
    mode: str,
) -> None:
    write_json(
        parameters.output_dir / "metrics" / "mcl_metrics.json",
        {
            "mcl_mode": mode,
            "input_node_count": input_node_count,
            "input_edge_count": input_edge_count,
            "cluster_count": len(clusters),
            "cluster_sizes": sorted([len(cluster) for cluster in clusters], reverse=True),
            "min_cc_size_for_adaptive_mcl": parameters.min_cc_size_for_adaptive_mcl,
            "modularity_threshold": parameters.modularity_threshold,
            "inflation": parameters.inflation,
            "inflation_min": parameters.inflation_min,
            "inflation_max": parameters.inflation_max,
            "cpus": parameters.cpus,
            "skip_small_cc_count": sum(1 for decision in decisions if decision.mcl_action == "skip_small_cc"),
            "default_inflation_cc_count": sum(1 for decision in decisions if decision.mcl_action == "default_inflation"),
            "adaptive_inflation_cc_count": sum(1 for decision in decisions if decision.mcl_action == "adaptive_inflation"),
        },
    )


def job_dir(jobs_dir: Path, cc_id: int) -> Path:
    return jobs_dir / f"cc_{cc_id:05d}"


def build_adaptive_job(
    parameters: MclParameters,
    decision: CcMclDecision,
    cc_edges: list[MclEdge],
) -> AdaptiveMclJob:
    return AdaptiveMclJob(
        cc_id=decision.cc_id,
        node_signature=node_signature(decision.nodes),
        edge_signature=edge_signature(cc_edges),
        parameters={
            "mcl_executable": parameters.mcl_executable,
            "inflation": decision.inflation,
            "mcl_action": decision.mcl_action,
            "min_cc_size_for_adaptive_mcl": parameters.min_cc_size_for_adaptive_mcl,
            "modularity_threshold": parameters.modularity_threshold,
            "inflation_min": parameters.inflation_min,
            "inflation_max": parameters.inflation_max,
        },
    )


def edge_signature(edges: list[MclEdge]) -> str:
    normalized = [
        (min(edge.source, edge.target), max(edge.source, edge.target), f"{edge.weight:.12g}")
        for edge in edges
    ]
    normalized.sort()
    return stable_digest(normalized)


def sort_clusters(clusters: list[list[int]]) -> list[list[int]]:
    return sorted((sorted(cluster) for cluster in clusters if cluster), key=lambda cluster: (-len(cluster), cluster[0]))
