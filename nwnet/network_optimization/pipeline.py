from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path
from time import perf_counter

import numpy as np

from nwnet.alignment import SearchBackend, get_backend
from nwnet.alignment.hits import parse_indexed_backend_hits, read_hits, write_hits
from nwnet.core.io_utils import atomic_replace, ensure_dir, read_json, write_json, write_tsv
from nwnet.core.memory import release_memory
from nwnet.core.progress import format_elapsed, log, progress_bar, stage
from nwnet.core.scheduler import choose_thread_layout
from nwnet.core.signatures import node_signature

from .base_filters import (
    deduplicate_detailed_undirected_edges,
    deduplicate_undirected_edges,
    requires_job_based_rbh,
    write_base_filter_from_file,
    write_rbh_filter_from_alignment_jobs,
)
from .graph_io import (
    EdgeRecord,
    ProteinInfo,
    WeightedEdge,
    count_data_lines,
    iter_initial_network,
    read_edge_columns,
    read_proteins,
    read_weighted_network,
    write_edge_details,
    write_optimized_network,
)
from .graph_utils import connected_components, jaccard_update_by_connected_component
from .jobs import CcPairJob, is_job_complete, write_done_status, write_failed_status
from .meta_graph import MetaComponentInfo, bridge_edges_between_components, cc_lookup, direct_cc_pair_jobs, meta_components
from nwnet.parameters import NetworkOptimizationParameters
from .representatives import (
    ConnectedComponentInfo,
    component_infos,
    select_representatives,
    write_connected_components,
    write_representative_fasta,
    write_representatives,
)
from .sequences import extract_sequences, write_indexed_fasta
from nwnet.weighting.normbitscore import load_normalization_params, normalize_bitscore


def run_pipeline(parameters: NetworkOptimizationParameters) -> dict[str, object]:
    stage("Stage 2: network optimization")
    log(f"Reading proteins: {parameters.proteins_tsv}")
    proteins = read_proteins(parameters.proteins_tsv)
    log(f"Protein records: {len(proteins)}")
    needs_job_based_rbh = parameters.network_method == "RBH" and requires_job_based_rbh(proteins)
    use_alignment_jobs_for_rbh = needs_job_based_rbh and can_filter_rbh_from_alignment_jobs(parameters)
    if needs_job_based_rbh and not use_alignment_jobs_for_rbh:
        raise ValueError(
            "RBH filtering for more than 500 genomes requires completed genome-pair alignment jobs; "
            "provide alignments_dir and comparison_jobs_tsv so Stage 2 can use job-based RBH."
        )
    if use_alignment_jobs_for_rbh:
        log(f"Reading initial network metadata from alignment jobs: {parameters.alignments_dir}")
        input_edge_count = initial_network_counts_from_alignment_jobs(
            parameters.comparison_jobs_tsv,
            parameters.alignments_dir,
        )
    else:
        log(f"Reading initial network: {parameters.input_network}")
        input_edge_count = initial_network_counts(parameters.input_network)
    log(f"Initial edges: {input_edge_count}")
    log(f"Base network method: {parameters.network_method}")
    output_dir = parameters.output_dir
    metrics_dir = output_dir / "metrics"
    ensure_dir(metrics_dir)
    ensure_dir(output_dir / "cc_pair_alignments")
    base_network_path = output_dir / "base_network.tsv"
    if use_alignment_jobs_for_rbh:
        rbh_parallel_jobs = resolve_rbh_parallel_jobs(parameters)
        log(
            f"RBH source: completed genome-pair alignment jobs in {parameters.alignments_dir}; "
            f"parallel_jobs={rbh_parallel_jobs}"
        )
        base_edge_count = write_rbh_filter_from_alignment_jobs(
            parameters.comparison_jobs_tsv,
            parameters.alignments_dir,
            base_network_path,
            parallel_jobs=rbh_parallel_jobs,
        )
    else:
        base_edge_count = write_base_filter_from_file(
            parameters.input_network,
            base_network_path,
            proteins,
            parameters.network_method,
            parameters.min_weight,
        )
    log(f"Base network edges: {base_edge_count}")
    log(f"Wrote base network: {base_network_path}")
    release_memory()
    base_edges = read_weighted_network(base_network_path)

    started = perf_counter()
    component_sets = connected_components(base_edges)
    log(f"Union-Find connected components found: {len(component_sets)} in {format_elapsed(perf_counter() - started)}")
    started = perf_counter()
    components = component_infos(component_sets, base_edges)
    log(f"CC edge counts computed in {format_elapsed(perf_counter() - started)}")
    started = perf_counter()
    write_connected_components(metrics_dir / "connected_components.tsv", components)
    log(f"Wrote connected component metrics in {format_elapsed(perf_counter() - started)}")
    log(f"Base connected components: {len(components)}")
    base_cc_count = len(components)
    skipped_small_cc_count = sum(
        1 for component in components if len(component.nodes) < parameters.min_cc_size_for_representatives
    )

    representatives = select_representatives(
        components,
        base_edges,
        min_cc_size=parameters.min_cc_size_for_representatives,
        min_representatives=parameters.min_representatives,
        max_representatives=parameters.max_representatives,
    )
    write_representatives(output_dir / "representatives.tsv", representatives, proteins)
    representative_count = len(representatives)
    log(f"Selected representatives: {representative_count}")
    if representatives:
        write_representative_fasta(output_dir / "representatives.faa", parameters.sequence_fasta, representatives, proteins)
        log(f"Wrote representatives FASTA: {output_dir / 'representatives.faa'}")

    ab_by_pair: dict[tuple[int, int], tuple[float, float]] = {}
    fallback_ab = (0.5, 0.0)
    if parameters.weighting == "normbitscore":
        normalization_params_path = parameters.input_network.parent / "normalization_params.json"
        if normalization_params_path.exists():
            ab_by_pair, fallback_ab = load_normalization_params(normalization_params_path)
            log(
                f"Loaded normalized bitscore fit parameters for cross-CC edges: "
                f"genome_pairs={len(ab_by_pair)} (fallback a={fallback_ab[0]}, b={fallback_ab[1]})"
            )
        else:
            log(
                f"WARNING: weighting=normbitscore but {normalization_params_path} is missing; "
                f"cross-CC edges will use fixed fallback (a={fallback_ab[0]}, b={fallback_ab[1]})"
            )

    protein_to_cc = cc_lookup(components)
    representative_edges = run_representative_alignment(
        parameters, representatives, proteins, protein_to_cc, ab_by_pair, fallback_ab
    )
    write_edge_details(output_dir / "representative_hits.tsv", representative_edges)
    representative_edge_count = len(representative_edges)
    log(f"Representative bridge edges: {representative_edge_count}")

    meta_bridge_edges = bridge_edges_between_components(representative_edges, protein_to_cc)
    meta_info = meta_components(
        components,
        meta_bridge_edges,
        parameters.skip_largest_meta_components,
        parameters.max_meta_component_protein_count,
    )
    write_meta_components(metrics_dir / "meta_components.tsv", meta_info)
    meta_component_count = len(meta_info)
    skipped_meta_component_count = sum(1 for info in meta_info if info.skipped)
    log(f"Meta-components: {meta_component_count}")
    log(f"Skipped meta-components: {skipped_meta_component_count}")

    component_by_id = {component.cc_id: component for component in components}
    cc_jobs = [
        CcPairJob(
            meta_id,
            left,
            right,
            node_signature(component_by_id[left].nodes),
            node_signature(component_by_id[right].nodes),
        )
        for meta_id, left, right in direct_cc_pair_jobs(meta_info, meta_bridge_edges, protein_to_cc)
    ]
    cc_pair_job_count = len(cc_jobs)
    log(f"Cross-CC all-to-all jobs: {cc_pair_job_count}")
    cc_pair_edges = run_cc_pair_jobs(parameters, cc_jobs, components, proteins, ab_by_pair, fallback_ab)
    cc_pair_edge_count = len(cc_pair_edges)
    log(f"Cross-CC added edges: {cc_pair_edge_count}")
    del components, component_by_id, component_sets, protein_to_cc, proteins
    release_memory()

    if parameters.cross_cc_weight_discount != 1.0:
        log(
            "Applying cross-CC weight discount "
            f"(factor={parameters.cross_cc_weight_discount}) to representative and CC-pair bridge edges"
        )
        representative_edges = apply_weight_discount(representative_edges, parameters.cross_cc_weight_discount)
        cc_pair_edges = apply_weight_discount(cc_pair_edges, parameters.cross_cc_weight_discount)
    combined_edges = deduplicate_undirected_edges(list(chain_edges(base_edges, representative_edges, cc_pair_edges)))
    del base_edges, representative_edges, cc_pair_edges
    release_memory()
    log("Applying Jaccard weight update by connected component")
    optimized_edges = jaccard_update_by_connected_component(combined_edges, num_workers=parameters.threads)
    del combined_edges
    optimized_edge_count = len(optimized_edges)
    optimized_weight_min = min((edge.weight for edge in optimized_edges), default=0.0)
    optimized_weight_max = max((edge.weight for edge in optimized_edges), default=0.0)
    write_optimized_network(output_dir / "optimized_network.tsv", optimized_edges)
    log(f"Optimized edges after Jaccard update: {optimized_edge_count}")
    log(f"Wrote optimized network: {output_dir / 'optimized_network.tsv'}")
    write_metrics(
        metrics_dir / "network_optimization_metrics.json",
        parameters,
        input_edge_count,
        base_edge_count,
        base_cc_count,
        skipped_small_cc_count,
        representative_count,
        representative_edge_count,
        meta_component_count,
        skipped_meta_component_count,
        cc_pair_job_count,
        cc_pair_edge_count,
        optimized_edge_count,
        optimized_weight_min,
        optimized_weight_max,
    )
    summary = {
        "input_edge_count": input_edge_count,
        "base_edge_count": base_edge_count,
        "base_cc_count": base_cc_count,
        "representative_count": representative_count,
        "representative_edge_count": representative_edge_count,
        "meta_component_count": meta_component_count,
        "cc_pair_job_count": cc_pair_job_count,
        "cc_pair_edge_count": cc_pair_edge_count,
        "optimized_edge_count": optimized_edge_count,
    }
    del optimized_edges
    release_memory()
    return summary


def initial_network_counts(path: Path) -> int:
    return count_data_lines(path)


def initial_network_counts_from_alignment_jobs(comparison_jobs_tsv: Path, alignments_dir: Path) -> int:
    edge_count = 0
    for job_id in completed_alignment_job_ids(comparison_jobs_tsv):
        status_path = alignments_dir / job_id / "status.json"
        try:
            status = read_json(status_path)
        except Exception:
            continue
        edge_count += int(status.get("num_hits", 0))
    return edge_count


def completed_alignment_job_ids(comparison_jobs_tsv: Path):
    with comparison_jobs_tsv.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        required = ["job_id", "status"]
        index = {field: header.index(field) for field in required}
        for raw_line in handle:
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            if fields[index["status"]] == "done":
                yield fields[index["job_id"]]


def can_filter_rbh_from_alignment_jobs(parameters: NetworkOptimizationParameters) -> bool:
    return (
        parameters.network_method == "RBH"
        and parameters.alignments_dir is not None
        and parameters.comparison_jobs_tsv is not None
        and parameters.alignments_dir.exists()
        and parameters.comparison_jobs_tsv.exists()
    )


def resolve_rbh_parallel_jobs(parameters: NetworkOptimizationParameters) -> int:
    if parameters.rbh_parallel_jobs is not None:
        return max(1, parameters.rbh_parallel_jobs)
    return max(1, parameters.threads // 2)


def run_representative_alignment(
    parameters: NetworkOptimizationParameters,
    representatives,
    proteins: dict[int, ProteinInfo],
    protein_to_cc: dict[int, int],
    ab_by_pair: dict[tuple[int, int], tuple[float, float]] | None = None,
    fallback_ab: tuple[float, float] = (0.5, 0.0),
) -> list[EdgeRecord]:
    if len(representatives) < 2:
        log("Representative alignment skipped: fewer than 2 representatives")
        return []
    backend = get_backend(parameters.align_method, parameters.diamond_mode, parameters.max_target_seqs)
    backend.check_available()
    log(f"Running representative alignment with {len(representatives)} representatives")
    raw_hits = backend.search(
        parameters.output_dir / "representatives.faa",
        parameters.output_dir / "representatives.faa",
        parameters.output_dir / "representative_alignment",
        threads=1,
        evalue=parameters.max_evalue,
    )
    genome_by_index = {index: protein.genome_index for index, protein in proteins.items()}
    hits = parse_indexed_backend_hits(
        raw_hits,
        genome_by_index,
        parameters.min_identity,
        parameters.min_coverage,
        parameters.max_evalue,
        parameters.weighting,
    )
    edges: list[EdgeRecord] = []
    for hit in hits:
        if protein_to_cc[hit.query_protein_index] == protein_to_cc[hit.subject_protein_index]:
            continue
        weight = _resolve_weight(hit, parameters.weighting, ab_by_pair, fallback_ab)
        edges.append(
            EdgeRecord(
                hit.query_protein_index,
                hit.subject_protein_index,
                weight,
                hit.identity,
                hit.coverage,
                hit.evalue,
                hit.bitscore,
            )
        )
    deduplicated = deduplicate_detailed_undirected_edges(edges)
    log(f"Representative alignment retained cross-CC edges: {len(deduplicated)}")
    return deduplicated


def _resolve_weight(
    hit,
    weighting: str,
    ab_by_pair: dict[tuple[int, int], tuple[float, float]] | None,
    fallback_ab: tuple[float, float],
) -> float:
    """Resolve the final edge weight for a hit. For `normbitscore`, `hit.weight` is a
    temporary raw-bitscore placeholder (see `compute_weight`); it is rewritten here using the
    (a, b) fit for the hit's directed genome pair, falling back to a fixed (a, b) when the pair
    is not covered by the Stage 1 fit (e.g. sparse small-world graphs).
    """
    if weighting != "normbitscore":
        return hit.weight
    a, b = (ab_by_pair or {}).get((hit.query_genome_index, hit.subject_genome_index), fallback_ab)
    return normalize_bitscore(hit.bitscore, hit.query_length, hit.subject_length, a, b)


def run_cc_pair_jobs(
    parameters: NetworkOptimizationParameters,
    jobs: list[CcPairJob],
    components: list[ConnectedComponentInfo],
    proteins: dict[int, ProteinInfo],
    ab_by_pair: dict[tuple[int, int], tuple[float, float]] | None = None,
    fallback_ab: tuple[float, float] = (0.5, 0.0),
) -> list[WeightedEdge]:
    if not jobs:
        return []
    alignment_parameters = make_alignment_parameters(parameters)
    pending = [
        job
        for job in jobs
        if parameters.force
        or not is_job_complete(
            parameters.output_dir / "cc_pair_alignments" / job.job_id,
            job=job,
            align_method=parameters.align_method,
            parameters=alignment_parameters,
        )
    ]
    layout = choose_thread_layout(parameters.threads, len(pending), max_threads_per_job=1)
    log(f"Cross-CC all-to-all pending jobs: {len(pending)}/{len(jobs)}")
    log(f"Cross-CC thread layout: parallel_jobs={layout.parallel_jobs}, threads_per_job={layout.threads_per_job}, used_threads={layout.used_threads}")
    if pending:
        backend = get_backend(parameters.align_method, parameters.diamond_mode, parameters.max_target_seqs)
        backend.check_available()
        component_by_id = {component.cc_id: component for component in components}
        genome_by_index = {index: protein.genome_index for index, protein in proteins.items()}
        cc_fastas = prepare_cc_fastas(parameters, pending, component_by_id, proteins)
        cc_databases = prepare_cc_databases(parameters, backend, pending, cc_fastas)
        with ThreadPoolExecutor(max_workers=layout.parallel_jobs) as executor:
            futures = [
                executor.submit(
                    run_one_cc_pair_job,
                    parameters,
                    job,
                    backend,
                    cc_fastas,
                    cc_databases,
                    genome_by_index,
                    layout.threads_per_job,
                    alignment_parameters,
                )
                for job in pending
            ]
            completed = 0
            total = len(futures)
            for future in as_completed(futures):
                future.result()
                completed += 1
                progress_bar("Cross-CC all-to-all", completed, total)
    else:
        log("No pending cross-CC all-to-all jobs; completed jobs are reused")

    arrays: list[tuple[np.ndarray, ...]] = []
    for job in jobs:
        job_dir = parameters.output_dir / "cc_pair_alignments" / job.job_id
        if not is_job_complete(
            job_dir,
            job=job,
            align_method=parameters.align_method,
            parameters=alignment_parameters,
        ):
            continue
        loaded = _read_hit_arrays(job_dir / "hits.tsv")
        if loaded is not None:
            arrays.append(loaded)
    if not arrays:
        return []
    columns = [np.concatenate([item[i] for item in arrays]) for i in range(len(arrays[0]))]
    del arrays
    source, target, query_genome, subject_genome, bitscore, weight, query_length, subject_length = columns
    if parameters.weighting == "normbitscore":
        weight = _normalize_bitscore_array(
            bitscore, query_length, subject_length, query_genome, subject_genome, ab_by_pair, fallback_ab
        )
    low, high, best = _dedupe_undirected_arrays(source.astype(np.int64), target.astype(np.int64), weight)
    return [WeightedEdge(a, b, w) for a, b, w in zip(low.tolist(), high.tolist(), best.tolist())]


_HIT_FIELDS = (
    "query_protein_index",
    "subject_protein_index",
    "query_genome_index",
    "subject_genome_index",
    "bitscore",
    "weight",
)


def _read_hit_arrays(path: Path) -> tuple[np.ndarray, ...] | None:
    """Read hits as float64 column arrays; lengths are 0 when the file has no length columns."""
    if not path.exists() or path.stat().st_size == 0:
        return None
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    has_lengths = "query_length" in header and "subject_length" in header
    fields = _HIT_FIELDS + (("query_length", "subject_length") if has_lengths else ())
    columns = read_edge_columns(path, fields)
    if columns[0].shape[0] == 0:
        return None
    if not has_lengths:
        zeros = np.zeros(columns[0].shape[0], dtype=np.float64)
        columns = columns + (zeros, zeros.copy())
    return columns


def _normalize_bitscore_array(
    bitscore: np.ndarray,
    query_length: np.ndarray,
    subject_length: np.ndarray,
    query_genome: np.ndarray,
    subject_genome: np.ndarray,
    ab_by_pair: dict[tuple[int, int], tuple[float, float]] | None,
    fallback_ab: tuple[float, float],
) -> np.ndarray:
    """Vectorized normalize_bitscore with the per-genome-pair (a, b) lookup of _resolve_weight."""
    a = np.full(bitscore.shape[0], fallback_ab[0], dtype=np.float64)
    b = np.full(bitscore.shape[0], fallback_ab[1], dtype=np.float64)
    if ab_by_pair:
        pair_key = (query_genome.astype(np.int64) << 32) | subject_genome.astype(np.int64)
        unique_keys, inverse = np.unique(pair_key, return_inverse=True)
        ua = np.empty(unique_keys.shape[0], dtype=np.float64)
        ub = np.empty(unique_keys.shape[0], dtype=np.float64)
        for position, key in enumerate(unique_keys.tolist()):
            ua[position], ub[position] = ab_by_pair.get((key >> 32, key & 0xFFFFFFFF), fallback_ab)
        a = ua[inverse]
        b = ub[inverse]
    with np.errstate(all="ignore"):
        lf = query_length * subject_length
        denom = np.power(10.0, b) * np.power(lf, a)
        normalized = bitscore / denom
    invalid = (
        ~(bitscore > 0)
        | ~np.isfinite(bitscore)
        | ~(lf > 0)
        | ~np.isfinite(denom)
        | ~(denom > 0)
        | ~np.isfinite(normalized)
    )
    return np.where(invalid, bitscore, normalized)


def _dedupe_undirected_arrays(
    source: np.ndarray, target: np.ndarray, weight: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Drop self loops and keep the largest weight per undirected pair, ordered by first appearance."""
    keep = np.flatnonzero(source != target)
    if keep.shape[0] == 0:
        return source[:0], target[:0], weight[:0]
    low = np.minimum(source[keep], target[keep])
    high = np.maximum(source[keep], target[keep])
    pair_key = (low << 32) | high
    order = np.argsort(pair_key, kind="stable")
    sorted_pairs = pair_key[order]
    starts = np.flatnonzero(np.concatenate(([True], sorted_pairs[1:] != sorted_pairs[:-1])))
    best = np.maximum.reduceat(weight[keep][order], starts)
    first = order[starts]
    emit = np.argsort(first, kind="stable")
    first = first[emit]
    return low[first], high[first], best[emit]


def prepare_cc_fastas(
    parameters: NetworkOptimizationParameters,
    jobs: list[CcPairJob],
    component_by_id: dict[int, ConnectedComponentInfo],
    proteins: dict[int, ProteinInfo],
) -> dict[int, Path]:
    cc_ids = sorted({job.left_cc_id for job in jobs} | {job.right_cc_id for job in jobs})
    fasta_dir = parameters.output_dir / "cc_fastas"
    ensure_dir(fasta_dir)
    fasta_by_cc = {cc_id: fasta_dir / f"cc_{cc_id}.faa" for cc_id in cc_ids}
    missing_cc_ids = [
        cc_id
        for cc_id in cc_ids
        if parameters.force
        or not is_cc_fasta_current(fasta_by_cc[cc_id], node_signature(component_by_id[cc_id].nodes))
    ]
    if not missing_cc_ids:
        log(f"Reusing cached CC FASTA files: {len(cc_ids)}")
        return fasta_by_cc

    needed: set[int] = set()
    for cc_id in missing_cc_ids:
        needed.update(component_by_id[cc_id].nodes)
    log(f"Preparing cached CC FASTA files: missing={len(missing_cc_ids)}, total={len(cc_ids)}, proteins={len(needed)}")
    sequences = extract_sequences(parameters.sequence_fasta, needed)
    for completed, cc_id in enumerate(missing_cc_ids, start=1):
        nodes = sorted(component_by_id[cc_id].nodes)
        write_indexed_fasta(fasta_by_cc[cc_id], nodes, proteins, sequences)
        write_json(
            cc_fasta_status_path(fasta_by_cc[cc_id]),
            {
                "cc_id": cc_id,
                "node_signature": node_signature(nodes),
                "protein_count": len(nodes),
                "status": "done",
            },
        )
        progress_bar("Prepare CC FASTA", completed, len(missing_cc_ids))
    return fasta_by_cc


CC_DB_BUILD_WORKERS = 16


def prepare_cc_databases(
    parameters: NetworkOptimizationParameters,
    backend: SearchBackend,
    jobs: list[CcPairJob],
    cc_fastas: dict[int, Path],
) -> dict[int, Path]:
    if not backend.supports_prebuilt_databases:
        return {}
    subject_cc_ids = sorted({job.right_cc_id for job in jobs})
    db_dir = parameters.output_dir / "cc_databases" / backend.name
    ensure_dir(db_dir)
    db_by_cc = {cc_id: db_dir / f"cc_{cc_id}" for cc_id in subject_cc_ids}
    signatures = {cc_id: node_signature(_cc_nodes_from_fasta(cc_fastas[cc_id])) for cc_id in subject_cc_ids}
    missing = [
        cc_id
        for cc_id in subject_cc_ids
        if parameters.force or not backend.is_database_current(db_by_cc[cc_id], signatures[cc_id])
    ]
    if not missing:
        log(f"Reusing cached {backend.name} CC databases: {len(subject_cc_ids)}")
        return db_by_cc
    log(f"Preparing cached {backend.name} CC databases: missing={len(missing)}, total={len(subject_cc_ids)}")
    # Build the largest databases first so the pool does not end on a long straggler.
    missing.sort(key=lambda cc_id: -cc_fastas[cc_id].stat().st_size)
    workers = max(1, min(CC_DB_BUILD_WORKERS, getattr(parameters, "threads", 1) or 1, len(missing)))
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = [
            executor.submit(
                backend.ensure_database, cc_fastas[cc_id], db_by_cc[cc_id], signature=signatures[cc_id], force=True
            )
            for cc_id in missing
        ]
        for completed, future in enumerate(as_completed(futures), start=1):
            future.result()
            progress_bar(f"Prepare {backend.name} CC DB", completed, len(missing))
    return db_by_cc


def run_one_cc_pair_job(
    parameters: NetworkOptimizationParameters,
    job: CcPairJob,
    backend: SearchBackend,
    cc_fastas: dict[int, Path],
    cc_databases: dict[int, Path],
    genome_by_index: dict[int, int],
    threads: int,
    alignment_parameters: dict[str, object],
) -> None:
    job_dir = parameters.output_dir / "cc_pair_alignments" / job.job_id
    ensure_dir(job_dir)
    left_fasta = cc_fastas[job.left_cc_id]
    right_fasta = cc_fastas[job.right_cc_id]

    try:
        raw_hits_path = job_dir / "raw_hits.tsv"
        if job.right_cc_id in cc_databases:
            raw_hits = backend.search_database(
                left_fasta,
                cc_databases[job.right_cc_id],
                raw_hits_path,
                threads=threads,
                evalue=parameters.max_evalue,
            )
        else:
            raw_hits = backend.search(left_fasta, right_fasta, job_dir, threads=threads, evalue=parameters.max_evalue)
        hits = parse_indexed_backend_hits(
            raw_hits,
            genome_by_index,
            parameters.min_identity,
            parameters.min_coverage,
            parameters.max_evalue,
            parameters.weighting,
        )
        tmp_hits = job_dir / "hits.tmp.tsv"
        write_hits(tmp_hits, hits)
        atomic_replace(tmp_hits, job_dir / "hits.tsv")
        write_done_status(job_dir, job, parameters.align_method, alignment_parameters, len(hits))
    except Exception as exc:
        write_failed_status(job_dir, job, parameters.align_method, str(exc))
        raise


def make_alignment_parameters(parameters: NetworkOptimizationParameters) -> dict[str, object]:
    return {
        "min_identity": parameters.min_identity,
        "min_coverage": parameters.min_coverage,
        "max_evalue": parameters.max_evalue,
        "weighting": parameters.weighting,
        "align_method": parameters.align_method,
        "diamond_mode": parameters.diamond_mode,
        "max_target_seqs": parameters.max_target_seqs,
    }


def cc_fasta_status_path(path: Path) -> Path:
    return path.with_suffix(path.suffix + ".status.json")


def is_cc_fasta_current(path: Path, signature: str) -> bool:
    if not path.exists():
        return False
    try:
        status = read_json(cc_fasta_status_path(path))
    except Exception:
        return False
    return status.get("status") == "done" and status.get("node_signature") == signature


def _cc_nodes_from_fasta(path: Path) -> list[int]:
    nodes: list[int] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                nodes.append(int(line[1:].split("|", 1)[0]))
    return nodes


def write_meta_components(path: Path, meta_info: list[MetaComponentInfo]) -> None:
    write_tsv(
        path,
        ["meta_component_id", "cc_count", "protein_count", "representative_edge_count", "skipped", "skip_reason"],
        (
            [
                info.meta_component_id,
                len(info.cc_ids),
                info.protein_count,
                info.representative_edge_count,
                str(info.skipped).lower(),
                info.skip_reason,
            ]
            for info in meta_info
        ),
    )


def write_metrics(
    path: Path,
    parameters: NetworkOptimizationParameters,
    input_edge_count: int,
    base_edge_count: int,
    base_cc_count: int,
    skipped_small_cc_count: int,
    representative_count: int,
    representative_edge_count: int,
    meta_component_count: int,
    skipped_meta_component_count: int,
    cc_pair_job_count: int,
    cc_pair_edge_count: int,
    optimized_edge_count: int,
    optimized_weight_min: float,
    optimized_weight_max: float,
) -> None:
    write_json(
        path,
        {
            "network_method": parameters.network_method,
            "cross_cc_weight_discount": parameters.cross_cc_weight_discount,
            "input_edge_count": input_edge_count,
            "base_edge_count": base_edge_count,
            "base_cc_count": base_cc_count,
            "skipped_small_cc_count": skipped_small_cc_count,
            "representative_count": representative_count,
            "representative_edge_count": representative_edge_count,
            "meta_component_count": meta_component_count,
            "skipped_meta_component_count": skipped_meta_component_count,
            "cc_pair_job_count": cc_pair_job_count,
            "cc_pair_added_edge_count": cc_pair_edge_count,
            "optimized_edge_count": optimized_edge_count,
            "optimized_weight_min": optimized_weight_min,
            "optimized_weight_max": optimized_weight_max,
        },
    )


def apply_weight_discount(edges: list[EdgeRecord], factor: float) -> list[EdgeRecord]:
    result = []
    for edge in edges:
        if isinstance(edge, EdgeRecord):
            result.append(
                EdgeRecord(
                    edge.source,
                    edge.target,
                    edge.weight * factor,
                    edge.identity,
                    edge.coverage,
                    edge.evalue,
                    edge.bitscore,
                )
            )
        else:
            result.append(WeightedEdge(edge.source, edge.target, edge.weight * factor))
    return result


def chain_edges(*edge_groups: list[WeightedEdge]):
    for edges in edge_groups:
        yield from edges
