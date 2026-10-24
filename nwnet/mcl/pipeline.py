from __future__ import annotations

import csv
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO

from nwnet.core.io_utils import ensure_dir, write_json, write_tsv
from nwnet.core.memory import release_memory
from nwnet.core.progress import log, progress_bar, stage
from nwnet.core.scheduler import choose_thread_layout
from nwnet.core.signatures import node_signature, stable_digest
from nwnet.parameters import MclParameters

from .adaptive import CcMclDecision, decide_cc_action
from .graph_io import (
    MclEdge,
    read_clusters,
    read_mcl_abc,
    read_optimized_network,
    stream_optimized_network_to_abc,
    iter_optimized_network,
    write_clusters,
)
from .jobs import AdaptiveMclJob, is_job_complete, write_done_status, write_failed_status
from .louvain import component_edge_lists, connected_components, density, require_igraph
from .mcl_runner import run_mcl_from_abc
from .refinement import MergeRecord, refine_subclusters, write_merge_records


@dataclass(slots=True)
class AdaptiveGraphScan:
    components: list[set[int]]
    node_to_cc: dict[int, int]
    node_count: int
    edge_count: int


def run_pipeline(parameters: MclParameters) -> dict[str, object]:
    stage("Stage 3: MCL clustering")
    log(f"MCL mode: {parameters.mcl_mode}")
    if parameters.mcl_mode == "global":
        return run_global_pipeline(parameters)
    if parameters.mcl_mode == "adaptive":
        log(f"Streaming optimized network for adaptive MCL: {parameters.input_network}")
        return run_adaptive_pipeline(parameters)
    raise ValueError(f"Unsupported mcl_mode: {parameters.mcl_mode}")


def run_global_pipeline(parameters: MclParameters) -> dict[str, object]:
    output_dir = parameters.output_dir / "global"
    ensure_dir(parameters.output_dir / "metrics")
    ensure_dir(output_dir)
    mcl_threads = max(1, parameters.threads)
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


def run_adaptive_pipeline(parameters: MclParameters) -> dict[str, object]:
    output_dir = parameters.output_dir / "adaptive"
    metrics_dir = parameters.output_dir / "metrics"
    jobs_dir = parameters.output_dir / "adaptive_jobs"
    edge_dir = parameters.output_dir / "adaptive_cc_edges"
    ensure_dir(output_dir)
    ensure_dir(metrics_dir)
    ensure_dir(jobs_dir)
    ensure_dir(edge_dir)

    protein_to_genome, genome_count = load_protein_to_genome(parameters.proteins_tsv)
    if genome_count:
        log(f"Loaded genome coverage mapping: proteins={len(protein_to_genome)}, genomes={genome_count}")
    else:
        log("No genome coverage mapping available; core single-copy override is disabled")

    scan = scan_adaptive_components(parameters.input_network)
    components = scan.components
    log(f"Adaptive MCL connected components: {len(components)}")
    log(f"MCL input edges: {scan.edge_count}")
    log(f"Small CC threshold: {parameters.min_cc_size_for_adaptive_mcl}")
    large_cc_count = sum(1 for component in components if len(component) >= parameters.min_cc_size_for_adaptive_mcl)
    if large_cc_count:
        log(f"Large CCs requiring Louvain analysis: {large_cc_count}")
        require_igraph()
    large_cc_ids = {cc_id for cc_id, component in enumerate(components) if len(component) >= parameters.min_cc_size_for_adaptive_mcl}
    cc_edge_counts = write_large_component_edge_files(
        parameters.input_network,
        scan.node_to_cc,
        large_cc_ids,
        edge_dir,
        len(components),
    )
    decisions_by_cc: dict[int, CcMclDecision] = {}
    clusters: list[list[int]] = []
    runnable: list[tuple[CcMclDecision, Path, AdaptiveMclJob]] = []
    large_jobs: list[tuple[int, set[int], Path, int]] = []
    for cc_id, component in enumerate(components):
        edge_count = cc_edge_counts[cc_id]
        if len(component) < parameters.min_cc_size_for_adaptive_mcl:
            decisions_by_cc[cc_id] = CcMclDecision(
                cc_id=cc_id,
                node_count=len(component),
                node_signature=node_signature(component),
                edge_count=edge_count,
                density=density(len(component), edge_count),
                modularity=0.0,
                community_count=1,
                inflation=parameters.inflation,
                mcl_action="skip_small_cc",
            )
            clusters.append(sorted(component))
        else:
            large_jobs.append((cc_id, component, cc_edge_path(edge_dir, cc_id), edge_count))

    if large_jobs:
        max_workers = min(max(1, parameters.threads), len(large_jobs))
        log(f"Running Louvain decisions: pending={len(large_jobs)}, parallel_jobs={max_workers}")
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = [
                executor.submit(
                    decide_large_cc_action_from_file,
                    parameters,
                    cc_id,
                    component,
                    edge_path,
                    protein_to_genome,
                    genome_count,
                )
                for cc_id, component, edge_path, _edge_count in large_jobs
            ]
            completed = 0
            total = len(futures)
            for future in as_completed(futures):
                decision, edge_sig = future.result()
                decisions_by_cc[decision.cc_id] = decision
                if decision.mcl_action != "skip_small_cc":
                    edge_path = cc_edge_path(edge_dir, decision.cc_id)
                    runnable.append((decision, edge_path, build_adaptive_job_from_signature(parameters, decision, edge_sig)))
                completed += 1
                progress_bar("Adaptive large CC analysis", completed, total)

    decisions = [decisions_by_cc[cc_id] for cc_id in range(len(components))]

    log(f"Adaptive CC decisions: skip_small={sum(1 for decision in decisions if decision.mcl_action == 'skip_small_cc')}, core_single_copy_override={sum(1 for decision in decisions if decision.mcl_action == 'core_single_copy_override')}, default_inflation={sum(1 for decision in decisions if decision.mcl_action == 'default_inflation')}, adaptive_inflation={sum(1 for decision in decisions if decision.mcl_action == 'adaptive_inflation')}")

    if runnable:
        log(f"Adaptive MCL jobs requiring external MCL: {len(runnable)}")
        pending = [
            (decision, edge_path, job)
            for decision, edge_path, job in runnable
            if parameters.force or not is_job_complete(job_dir(jobs_dir, decision.cc_id), job=job)
        ]
        log(f"Adaptive MCL pending jobs: {len(pending)}/{len(runnable)}")
        layout = choose_thread_layout(parameters.threads, len(pending), max_threads_per_job=parameters.threads)
        if layout.parallel_jobs:
            log(
                "Adaptive MCL thread layout: "
                f"parallel_jobs={layout.parallel_jobs}, "
                f"threads_per_job={layout.threads_per_job}, "
                f"used_threads={layout.used_threads}"
            )
            with ThreadPoolExecutor(max_workers=layout.parallel_jobs) as executor:
                futures = [
                    executor.submit(
                        run_one_adaptive_job,
                        parameters,
                        decision,
                        edge_path,
                        jobs_dir,
                        layout.threads_per_job,
                        job,
                    )
                    for decision, edge_path, job in pending
                ]
                completed = 0
                total = len(futures)
                for future in as_completed(futures):
                    future.result()
                    completed += 1
                    progress_bar("Adaptive MCL", completed, total)
        else:
            log("No pending adaptive MCL jobs; completed jobs are reused")

        all_merge_records: list[MergeRecord] = []
        for decision, edge_path, job in runnable:
            path = job_dir(jobs_dir, decision.cc_id)
            if is_job_complete(path, job=job):
                cc_clusters = read_clusters(path / "clusters.tsv")
                if parameters.post_mcl_refinement and len(cc_clusters) > 1:
                    cc_edges = read_cc_edges(edge_path)
                    refined_cc_clusters, merge_records = refine_subclusters(
                        cc_id=decision.cc_id,
                        subclusters=cc_clusters,
                        edges=cc_edges,
                        protein_to_genome=protein_to_genome,
                        min_connectivity=parameters.post_mcl_min_connectivity,
                        min_genome_jaccard=parameters.post_mcl_min_genome_jaccard,
                    )
                    if merge_records:
                        all_merge_records.extend(merge_records)
                    clusters.extend(refined_cc_clusters)
                else:
                    clusters.extend(cc_clusters)

        if parameters.post_mcl_refinement:
            write_merge_records(output_dir / "post_mcl_merges.tsv", all_merge_records)
            if all_merge_records:
                log(f"Post-MCL refinement: performed {len(all_merge_records)} merges across {len({r.cc_id for r in all_merge_records})} CCs")
            else:
                log("Post-MCL refinement: verified all subclusters; 0 merges required")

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
            "post_mcl_refinement": parameters.post_mcl_refinement,
            "post_mcl_min_connectivity": parameters.post_mcl_min_connectivity,
            "post_mcl_min_genome_jaccard": parameters.post_mcl_min_genome_jaccard,
            "mcl_max_threads_per_job": parameters.threads,
        },
    )
    write_adaptive_cc_metrics(metrics_dir / "adaptive_cc_metrics.tsv", decisions)
    input_node_count = scan.node_count
    input_edge_count = scan.edge_count
    cc_count = len(components)
    skip_small_cc_count = sum(1 for decision in decisions if decision.mcl_action == "skip_small_cc")
    core_single_copy_override_cc_count = sum(1 for decision in decisions if decision.mcl_action == "core_single_copy_override")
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
        "core_single_copy_override_cc_count": core_single_copy_override_cc_count,
        "default_inflation_cc_count": default_inflation_cc_count,
        "adaptive_inflation_cc_count": adaptive_inflation_cc_count,
        "cluster_count": cluster_count,
    }
    del scan, components, decisions_by_cc, clusters, runnable, large_jobs, decisions, protein_to_genome
    release_memory()
    return summary


def load_protein_to_genome(proteins_tsv: Path | None) -> tuple[list[int], int]:
    """Load a protein_index -> genome_index mapping used for genome coverage metrics.

    Returns an empty list and genome_count=0 when no mapping is configured or the
    file is missing, in which case the core single-copy override is simply disabled
    (equivalent to prior behaviour based purely on topology).
    """
    if proteins_tsv is None or not proteins_tsv.exists():
        return [], 0
    pairs: list[tuple[int, int]] = []
    max_protein_index = -1
    max_genome_index = -1
    with proteins_tsv.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header is None:
            return [], 0
        index = {name: position for position, name in enumerate(header)}
        if "protein_index" not in index or "genome_index" not in index:
            return [], 0
        protein_col = index["protein_index"]
        genome_col = index["genome_index"]
        for row in reader:
            if not row:
                continue
            protein_index = int(row[protein_col])
            genome_index = int(row[genome_col])
            pairs.append((protein_index, genome_index))
            if protein_index > max_protein_index:
                max_protein_index = protein_index
            if genome_index > max_genome_index:
                max_genome_index = genome_index
    if max_protein_index < 0 or max_genome_index < 0:
        return [], 0
    protein_to_genome = [-1] * (max_protein_index + 1)
    for protein_index, genome_index in pairs:
        protein_to_genome[protein_index] = genome_index
    return protein_to_genome, max_genome_index + 1


def scan_adaptive_components(path: Path) -> AdaptiveGraphScan:
    parent: dict[int, int] = {}
    size: dict[int, int] = {}
    edge_count = 0
    for edge in iter_optimized_network(path):
        edge_count += 1
        _add_union_find_node(edge.source, parent, size)
        _add_union_find_node(edge.target, parent, size)
        _union(edge.source, edge.target, parent, size)

    components_by_root: dict[int, set[int]] = {}
    for node in parent:
        root = _find(node, parent)
        components_by_root.setdefault(root, set()).add(node)
    components = list(components_by_root.values())
    components.sort(key=lambda item: (-len(item), min(item)))

    node_to_cc: dict[int, int] = {}
    for cc_id, component in enumerate(components):
        for node in component:
            node_to_cc[node] = cc_id

    return AdaptiveGraphScan(
        components=components,
        node_to_cc=node_to_cc,
        node_count=len(parent),
        edge_count=edge_count,
    )


def write_large_component_edge_files(
    input_network: Path,
    node_to_cc: dict[int, int],
    large_cc_ids: set[int],
    edge_dir: Path,
    component_count: int,
) -> list[int]:
    edge_counts = [0] * component_count
    if not large_cc_ids:
        for edge in iter_optimized_network(input_network):
            source_cc = node_to_cc.get(edge.source)
            if source_cc is not None and source_cc == node_to_cc.get(edge.target):
                edge_counts[source_cc] += 1
        return edge_counts

    for cc_id in large_cc_ids:
        path = cc_edge_path(edge_dir, cc_id)
        if path.exists():
            path.unlink()

    writer = EdgeShardWriter(edge_dir)
    try:
        for edge in iter_optimized_network(input_network):
            source_cc = node_to_cc.get(edge.source)
            if source_cc is None or source_cc != node_to_cc.get(edge.target):
                continue
            edge_counts[source_cc] += 1
            if source_cc in large_cc_ids:
                writer.write(source_cc, edge)
    finally:
        writer.close()
    return edge_counts


class EdgeShardWriter:
    def __init__(self, edge_dir: Path, max_open: int = 128) -> None:
        self.edge_dir = edge_dir
        self.max_open = max_open
        self.handles: OrderedDict[int, TextIO] = OrderedDict()
        self.initialized: set[int] = set()

    def write(self, cc_id: int, edge: MclEdge) -> None:
        handle = self._handle(cc_id)
        handle.write(f"{edge.source}\t{edge.target}\t{edge.weight:.6g}\n")

    def close(self) -> None:
        for handle in self.handles.values():
            handle.close()
        self.handles.clear()

    def _handle(self, cc_id: int) -> TextIO:
        handle = self.handles.get(cc_id)
        if handle is not None:
            self.handles.move_to_end(cc_id)
            return handle
        if len(self.handles) >= self.max_open:
            _cc_id, old_handle = self.handles.popitem(last=False)
            old_handle.close()
        mode = "a" if cc_id in self.initialized else "w"
        self.initialized.add(cc_id)
        path = cc_edge_path(self.edge_dir, cc_id)
        handle = path.open(mode, encoding="utf-8", newline="")
        self.handles[cc_id] = handle
        return handle


def read_cc_edges(edge_path: Path) -> list[tuple[int, int, float]]:
    edges: list[tuple[int, int, float]] = []
    with edge_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if not row or len(row) < 3:
                continue
            edges.append((int(row[0]), int(row[1]), float(row[2])))
    return edges


def cc_edge_path(edge_dir: Path, cc_id: int) -> Path:
    return edge_dir / f"cc_{cc_id:05d}.abc"


def decide_large_cc_action(
    parameters: MclParameters,
    cc_id: int,
    component: set[int],
    cc_edges: list[MclEdge],
    protein_to_genome: list[int] | None = None,
    genome_count: int = 0,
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
        protein_to_genome=protein_to_genome,
        genome_count=genome_count,
        genome_coverage_threshold=parameters.genome_coverage_threshold,
        single_copy_threshold=parameters.single_copy_threshold,
        copy_number_threshold=parameters.copy_number_threshold,
        seed=parameters.seed,
    )


def decide_large_cc_action_from_file(
    parameters: MclParameters,
    cc_id: int,
    component: set[int],
    edge_path: Path,
    protein_to_genome: list[int] | None = None,
    genome_count: int = 0,
) -> tuple[CcMclDecision, str]:
    edges = read_mcl_abc(edge_path)
    try:
        decision = decide_large_cc_action(parameters, cc_id, component, edges, protein_to_genome, genome_count)
        return decision, edge_signature(edges)
    finally:
        del edges


def run_one_adaptive_job(
    parameters: MclParameters,
    decision: CcMclDecision,
    edge_path: Path,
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
            "protein_count": decision.node_count,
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
        clusters = run_mcl_from_abc(edge_path, path, parameters.mcl_executable, decision.inflation, threads=threads)
        write_clusters(path / "clusters.tsv", clusters)
        write_done_status(path, job, len(clusters))
    except Exception as exc:
        write_failed_status(path, job, str(exc))
        raise


def write_adaptive_cc_metrics(path: Path, decisions: list[CcMclDecision]) -> None:
    write_tsv(
        path,
        [
            "cc_id",
            "protein_count",
            "edge_count",
            "density",
            "modularity",
            "community_count",
            "inflation",
            "genome_coverage_fraction",
            "single_copy_fraction",
            "copy_number_ratio",
            "mcl_action",
        ],
        (
            [
                decision.cc_id,
                decision.node_count,
                decision.edge_count,
                f"{decision.density:.6g}",
                f"{decision.modularity:.6g}",
                decision.community_count,
                f"{decision.inflation:.6g}",
                f"{decision.genome_coverage_fraction:.6g}",
                f"{decision.single_copy_fraction:.6g}",
                f"{decision.copy_number_ratio:.6g}",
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
            "copy_number_threshold": parameters.copy_number_threshold,
            "post_mcl_refinement": parameters.post_mcl_refinement,
            "post_mcl_min_connectivity": parameters.post_mcl_min_connectivity,
            "post_mcl_min_genome_jaccard": parameters.post_mcl_min_genome_jaccard,
            "threads": parameters.threads,
            "skip_small_cc_count": sum(1 for decision in decisions if decision.mcl_action == "skip_small_cc"),
            "core_single_copy_override_cc_count": sum(1 for decision in decisions if decision.mcl_action == "core_single_copy_override"),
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
        node_signature=decision.node_signature,
        edge_signature=edge_signature(cc_edges),
        parameters={
            "mcl_executable": parameters.mcl_executable,
            "inflation": decision.inflation,
            "mcl_action": decision.mcl_action,
            "min_cc_size_for_adaptive_mcl": parameters.min_cc_size_for_adaptive_mcl,
            "modularity_threshold": parameters.modularity_threshold,
            "inflation_min": parameters.inflation_min,
            "inflation_max": parameters.inflation_max,
            "genome_coverage_threshold": parameters.genome_coverage_threshold,
            "single_copy_threshold": parameters.single_copy_threshold,
            "copy_number_threshold": parameters.copy_number_threshold,
        },
    )


def build_adaptive_job_from_signature(
    parameters: MclParameters,
    decision: CcMclDecision,
    edge_sig: str,
) -> AdaptiveMclJob:
    return AdaptiveMclJob(
        cc_id=decision.cc_id,
        node_signature=decision.node_signature,
        edge_signature=edge_sig,
        parameters={
            "mcl_executable": parameters.mcl_executable,
            "inflation": decision.inflation,
            "mcl_action": decision.mcl_action,
            "min_cc_size_for_adaptive_mcl": parameters.min_cc_size_for_adaptive_mcl,
            "modularity_threshold": parameters.modularity_threshold,
            "inflation_min": parameters.inflation_min,
            "inflation_max": parameters.inflation_max,
            "genome_coverage_threshold": parameters.genome_coverage_threshold,
            "single_copy_threshold": parameters.single_copy_threshold,
            "copy_number_threshold": parameters.copy_number_threshold,
        },
    )


def _add_union_find_node(node: int, parent: dict[int, int], size: dict[int, int]) -> None:
    if node not in parent:
        parent[node] = node
        size[node] = 1


def _find(node: int, parent: dict[int, int]) -> int:
    root = node
    while parent[root] != root:
        root = parent[root]
    while parent[node] != node:
        next_node = parent[node]
        parent[node] = root
        node = next_node
    return root


def _union(left: int, right: int, parent: dict[int, int], size: dict[int, int]) -> None:
    left_root = _find(left, parent)
    right_root = _find(right, parent)
    if left_root == right_root:
        return
    if size[left_root] < size[right_root]:
        left_root, right_root = right_root, left_root
    parent[right_root] = left_root
    size[left_root] += size[right_root]


def edge_signature(edges: list[MclEdge]) -> str:
    normalized = [
        (min(edge.source, edge.target), max(edge.source, edge.target), f"{edge.weight:.12g}")
        for edge in edges
    ]
    normalized.sort()
    return stable_digest(normalized)


def sort_clusters(clusters: list[list[int]]) -> list[list[int]]:
    return sorted((sorted(cluster) for cluster in clusters if cluster), key=lambda cluster: (-len(cluster), cluster[0]))
