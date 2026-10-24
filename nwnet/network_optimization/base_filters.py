from __future__ import annotations

from collections.abc import Iterable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

from nwnet.alignment.hits import iter_hits

from .graph_io import (
    EdgeRecord,
    ProteinInfo,
    WeightedEdge,
    iter_initial_network,
    normalize_edge,
    pack_directed_pair,
    pack_undirected_pair,
    write_weighted_edge_stream,
)


BestHitTargets = int | tuple[int, ...]
GenomeIndexLookup = list[int] | dict[int, int]
# Above this genome count, in-memory global RBH filtering is refused and the job-based
# variant (which streams the per-genome-pair alignment files) is required instead. This is
# a memory guard rather than a tuning knob: the switch is automatic whenever the caller
# supplies alignments_dir and comparison_jobs_tsv.
JOB_BASED_RBH_GENOME_THRESHOLD = 500


def deduplicate_undirected_edges(edges: Iterable[WeightedEdge]) -> list[WeightedEdge]:
    best: dict[int, WeightedEdge] = {}
    for edge in edges:
        _record_undirected_best(edge, best)
    return list(best.values())


def deduplicate_detailed_undirected_edges(edges: Iterable[EdgeRecord]) -> list[EdgeRecord]:
    best: dict[int, EdgeRecord] = {}
    for edge in edges:
        if edge.source == edge.target:
            continue
        source, target = normalize_edge(edge.source, edge.target)
        normalized = EdgeRecord(source, target, edge.weight, edge.identity, edge.coverage, edge.evalue, edge.bitscore)
        key = pack_directed_pair(source, target)
        current = best.get(key)
        if current is None or normalized.weight > current.weight:
            best[key] = normalized
    return list(best.values())


def count_deduplicated_undirected_edges(edges: Iterable[WeightedEdge]) -> int:
    seen: set[int] = set()
    for edge in edges:
        if edge.source == edge.target:
            continue
        seen.add(pack_undirected_pair(edge.source, edge.target))
    return len(seen)


def apply_base_filter(
    edges: list[EdgeRecord],
    proteins: dict[int, ProteinInfo],
    method: str,
    min_weight: float,
) -> list[WeightedEdge]:
    if method == "RBH":
        _ensure_global_rbh_allowed(proteins)
        return filter_rbh(edges, proteins)
    if method == "cutoff":
        return deduplicate_undirected_edges(edge for edge in edges if edge.weight >= min_weight)
    if method == "GBR":
        return filter_gbr(edges, proteins)
    if method == "GBR_MAD":
        return filter_gbr_mad(edges, proteins)
    raise ValueError(f"Unsupported network_method: {method}")


def apply_base_filter_from_file(
    path: Path,
    proteins: dict[int, ProteinInfo],
    method: str,
    min_weight: float,
) -> list[WeightedEdge]:
    if method == "RBH":
        _ensure_global_rbh_allowed(proteins)
        return filter_rbh_from_file(path, proteins)
    if method == "cutoff":
        return deduplicate_undirected_edges(edge for edge in iter_initial_network(path) if edge.weight >= min_weight)
    if method == "GBR":
        return filter_gbr_from_file(path, proteins)
    if method == "GBR_MAD":
        return filter_gbr_mad_from_file(path, proteins)
    raise ValueError(f"Unsupported network_method: {method}")


def write_base_filter_from_file(
    input_path: Path,
    output_path: Path,
    proteins: dict[int, ProteinInfo],
    method: str,
    min_weight: float,
) -> int:
    if method == "RBH":
        _ensure_global_rbh_allowed(proteins)
        edges = filter_rbh_from_file_iter(input_path, proteins)
    elif method == "cutoff":
        edges = deduplicate_undirected_edges(edge for edge in iter_initial_network(input_path) if edge.weight >= min_weight)
    elif method == "GBR":
        edges = filter_gbr_from_file_iter(input_path, proteins)
    elif method == "GBR_MAD":
        edges = filter_gbr_mad_from_file_iter(input_path, proteins)
    else:
        raise ValueError(f"Unsupported network_method: {method}")
    return write_weighted_edge_stream(output_path, edges)


def requires_job_based_rbh(proteins: dict[int, ProteinInfo]) -> bool:
    return _genome_count(proteins) > JOB_BASED_RBH_GENOME_THRESHOLD


def _ensure_global_rbh_allowed(proteins: dict[int, ProteinInfo]) -> None:
    genome_count = _genome_count(proteins)
    if genome_count > JOB_BASED_RBH_GENOME_THRESHOLD:
        raise ValueError(
            f"RBH filtering for more than {JOB_BASED_RBH_GENOME_THRESHOLD} genomes requires job-based RBH "
            "from completed genome-pair alignment jobs; provide alignments_dir and comparison_jobs_tsv."
        )


def _genome_count(proteins: dict[int, ProteinInfo]) -> int:
    return len({protein.genome_index for protein in proteins.values()})


def write_rbh_filter_from_alignment_jobs(
    comparison_jobs_tsv: Path,
    alignments_dir: Path,
    output_path: Path,
    parallel_jobs: int = 1,
) -> int:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    job_pairs = list(_iter_completed_bidirectional_jobs(comparison_jobs_tsv))
    worker_count = max(1, min(parallel_jobs, len(job_pairs) or 1))
    with TemporaryDirectory(prefix="rbh_pairs_", dir=output_path.parent) as tmp:
        pair_dir = Path(tmp)
        if worker_count == 1:
            pair_outputs = [
                _write_one_rbh_pair(index, forward_job_id, reverse_job_id, alignments_dir, pair_dir)
                for index, (forward_job_id, reverse_job_id) in enumerate(job_pairs)
            ]
        else:
            with ThreadPoolExecutor(max_workers=worker_count) as executor:
                futures = [
                    executor.submit(
                        _write_one_rbh_pair,
                        index,
                        forward_job_id,
                        reverse_job_id,
                        alignments_dir,
                        pair_dir,
                    )
                    for index, (forward_job_id, reverse_job_id) in enumerate(job_pairs)
                ]
                pair_outputs = [future.result() for future in futures]
        return _merge_pair_rbh_outputs(output_path, pair_outputs)


def filter_rbh(edges: list[EdgeRecord], proteins: dict[int, ProteinInfo]) -> list[WeightedEdge]:
    genome_by_protein = _genome_indexes_by_protein(proteins)
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, BestHitTargets] = {}

    for edge in edges:
        target_genome = genome_by_protein[edge.target]
        _record_best(edge.source, edge.target, target_genome, edge.weight, best_weight, directed_hits)

    retained_best: dict[int, WeightedEdge] = {}
    for edge in edges:
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        forward = directed_hits.get(pack_directed_pair(edge.source, target_genome))
        reverse = directed_hits.get(pack_directed_pair(edge.target, source_genome))
        if (
            _hit_contains(forward, edge.target)
            and _hit_contains(reverse, edge.source)
        ):
            _record_undirected_best(edge, retained_best)
    return list(retained_best.values())


def filter_rbh_from_file(path: Path, proteins: dict[int, ProteinInfo]) -> list[WeightedEdge]:
    return list(filter_rbh_from_file_iter(path, proteins))


def filter_rbh_from_file_iter(path: Path, proteins: dict[int, ProteinInfo]) -> Iterable[WeightedEdge]:
    genome_by_protein = _genome_indexes_by_protein(proteins)
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, BestHitTargets] = {}

    for edge in iter_initial_network(path):
        target_genome = genome_by_protein[edge.target]
        _record_best(edge.source, edge.target, target_genome, edge.weight, best_weight, directed_hits)

    retained_best: dict[int, WeightedEdge] = {}
    for edge in iter_initial_network(path):
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        forward = directed_hits.get(pack_directed_pair(edge.source, target_genome))
        reverse = directed_hits.get(pack_directed_pair(edge.target, source_genome))
        if (
            _hit_contains(forward, edge.target)
            and _hit_contains(reverse, edge.source)
        ):
            _record_undirected_best(edge, retained_best)
    return retained_best.values()


def filter_gbr(edges: list[EdgeRecord], proteins: dict[int, ProteinInfo]) -> list[WeightedEdge]:
    genome_by_protein = _genome_indexes_by_protein(proteins)
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, BestHitTargets] = {}
    best_outgoing: dict[int, float] = {}

    for edge in edges:
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        best_outgoing[edge.source] = max(best_outgoing.get(edge.source, 0.0), edge.weight)
        _record_best(edge.source, edge.target, target_genome, edge.weight, best_weight, directed_hits)

    threshold_by_query: dict[int, float] = {}
    for edge in edges:
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        forward = directed_hits.get(pack_directed_pair(edge.source, target_genome))
        reverse = directed_hits.get(pack_directed_pair(edge.target, source_genome))
        if (
            _hit_contains(forward, edge.target)
            and _hit_contains(reverse, edge.source)
        ):
            current = threshold_by_query.get(edge.source)
            if current is None or edge.weight < current:
                threshold_by_query[edge.source] = edge.weight

    epsilon = 1e-12
    retained_best: dict[int, WeightedEdge] = {}
    for edge in edges:
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        threshold = threshold_by_query.get(edge.source)
        if threshold is None:
            threshold = best_outgoing.get(edge.source, 0.0) + epsilon
        if edge.weight >= threshold:
            _record_undirected_best(edge, retained_best)
    return list(retained_best.values())


def filter_gbr_from_file(path: Path, proteins: dict[int, ProteinInfo]) -> list[WeightedEdge]:
    return list(filter_gbr_from_file_iter(path, proteins))


def filter_gbr_from_file_iter(path: Path, proteins: dict[int, ProteinInfo]) -> Iterable[WeightedEdge]:
    genome_by_protein = _genome_indexes_by_protein(proteins)
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, BestHitTargets] = {}
    best_outgoing: dict[int, float] = {}

    for edge in iter_initial_network(path):
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        best_outgoing[edge.source] = max(best_outgoing.get(edge.source, 0.0), edge.weight)
        _record_best(edge.source, edge.target, target_genome, edge.weight, best_weight, directed_hits)

    threshold_by_query: dict[int, float] = {}
    for edge in iter_initial_network(path):
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        forward = directed_hits.get(pack_directed_pair(edge.source, target_genome))
        reverse = directed_hits.get(pack_directed_pair(edge.target, source_genome))
        if (
            _hit_contains(forward, edge.target)
            and _hit_contains(reverse, edge.source)
        ):
            current = threshold_by_query.get(edge.source)
            if current is None or edge.weight < current:
                threshold_by_query[edge.source] = edge.weight

    epsilon = 1e-12
    retained_best: dict[int, WeightedEdge] = {}
    for edge in iter_initial_network(path):
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        threshold = threshold_by_query.get(edge.source)
        if threshold is None:
            threshold = best_outgoing.get(edge.source, 0.0) + epsilon
        if edge.weight >= threshold:
            _record_undirected_best(edge, retained_best)
    return retained_best.values()


def filter_gbr_mad(edges: list[EdgeRecord], proteins: dict[int, ProteinInfo]) -> list[WeightedEdge]:
    genome_by_protein = _genome_indexes_by_protein(proteins)
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, BestHitTargets] = {}

    for edge in edges:
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        _record_best(edge.source, edge.target, target_genome, edge.weight, best_weight, directed_hits)

    threshold_by_query: dict[int, float] = {}
    for edge in edges:
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        forward = directed_hits.get(pack_directed_pair(edge.source, target_genome))
        reverse = directed_hits.get(pack_directed_pair(edge.target, source_genome))
        if (
            _hit_contains(forward, edge.target)
            and _hit_contains(reverse, edge.source)
        ):
            current = threshold_by_query.get(edge.source)
            if current is None or edge.weight < current:
                threshold_by_query[edge.source] = edge.weight

    weights_by_query: dict[int, list[float]] = {}
    for edge in edges:
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        if edge.source in threshold_by_query:
            continue
        weights_by_query.setdefault(edge.source, []).append(edge.weight)

    mad_threshold_by_query = {
        source: _robust_mad_threshold(weights) for source, weights in weights_by_query.items()
    }

    retained_best: dict[int, WeightedEdge] = {}
    for edge in edges:
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        threshold = threshold_by_query.get(edge.source)
        if threshold is None:
            threshold = mad_threshold_by_query.get(edge.source, 0.0)
        if edge.weight >= threshold:
            _record_undirected_best(edge, retained_best)
    return list(retained_best.values())


def filter_gbr_mad_from_file(path: Path, proteins: dict[int, ProteinInfo]) -> list[WeightedEdge]:
    return list(filter_gbr_mad_from_file_iter(path, proteins))


def filter_gbr_mad_from_file_iter(path: Path, proteins: dict[int, ProteinInfo]) -> Iterable[WeightedEdge]:
    genome_by_protein = _genome_indexes_by_protein(proteins)
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, BestHitTargets] = {}

    for edge in iter_initial_network(path):
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        _record_best(edge.source, edge.target, target_genome, edge.weight, best_weight, directed_hits)

    threshold_by_query: dict[int, float] = {}
    for edge in iter_initial_network(path):
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        forward = directed_hits.get(pack_directed_pair(edge.source, target_genome))
        reverse = directed_hits.get(pack_directed_pair(edge.target, source_genome))
        if (
            _hit_contains(forward, edge.target)
            and _hit_contains(reverse, edge.source)
        ):
            current = threshold_by_query.get(edge.source)
            if current is None or edge.weight < current:
                threshold_by_query[edge.source] = edge.weight

    weights_by_query: dict[int, list[float]] = {}
    for edge in iter_initial_network(path):
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        if edge.source in threshold_by_query:
            continue
        weights_by_query.setdefault(edge.source, []).append(edge.weight)

    mad_threshold_by_query = {
        source: _robust_mad_threshold(weights) for source, weights in weights_by_query.items()
    }

    retained_best: dict[int, WeightedEdge] = {}
    for edge in iter_initial_network(path):
        if edge.source == edge.target:
            continue
        source_genome = genome_by_protein[edge.source]
        target_genome = genome_by_protein[edge.target]
        if source_genome == target_genome:
            continue
        threshold = threshold_by_query.get(edge.source)
        if threshold is None:
            threshold = mad_threshold_by_query.get(edge.source, 0.0)
        if edge.weight >= threshold:
            _record_undirected_best(edge, retained_best)
    return retained_best.values()


def _median(sorted_values: list[float]) -> float:
    count = len(sorted_values)
    middle = count // 2
    if count % 2 == 1:
        return sorted_values[middle]
    return (sorted_values[middle - 1] + sorted_values[middle]) / 2.0


def _robust_mad_threshold(weights: list[float]) -> float:
    """Compute a robust lower-bound threshold for a protein's outgoing edge weights.

    Uses the median and the median absolute deviation (MAD) instead of the mean and
    standard deviation, so a handful of genuinely strong or weak outlier edges do not
    distort the estimate. Edges with weight below ``median - 1.4826 * MAD`` are treated
    as noise; 1.4826 is the standard constant that rescales the MAD to be comparable to
    a standard deviation under a normal-distribution assumption.
    """
    if not weights:
        return 0.0
    if len(weights) == 1:
        return weights[0]
    sorted_weights = sorted(weights)
    median = _median(sorted_weights)
    deviations = sorted(abs(weight - median) for weight in weights)
    mad = _median(deviations)
    if mad == 0.0:
        return min(weights)
    return median - 1.4826 * mad


def _record_undirected_best(edge: WeightedEdge, best: dict[int, WeightedEdge]) -> None:
    if edge.source == edge.target:
        return
    source, target = normalize_edge(edge.source, edge.target)
    key = pack_directed_pair(source, target)
    current = best.get(key)
    if current is None or edge.weight > current.weight:
        best[key] = WeightedEdge(source, target, edge.weight)


def _write_one_rbh_pair(
    index: int,
    forward_job_id: str,
    reverse_job_id: str,
    alignments_dir: Path,
    pair_dir: Path,
) -> tuple[Path, int]:
    output_path = pair_dir / f"{index:08d}.tsv"
    forward_path = alignments_dir / forward_job_id / "hits.tsv"
    reverse_path = alignments_dir / reverse_job_id / "hits.tsv"
    count = 0
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        if forward_path.exists() and reverse_path.exists():
            forward_hits = _best_hits_by_query(forward_path)
            reverse_hits = _best_hits_by_query(reverse_path)
            retained_best: dict[int, WeightedEdge] = {}
            _record_pair_rbh_edges(forward_path, forward_hits, reverse_hits, retained_best)
            _record_pair_rbh_edges(reverse_path, reverse_hits, forward_hits, retained_best)
            for edge in retained_best.values():
                handle.write(f"{edge.source}\t{edge.target}\t{edge.weight:.6g}\n")
                count += 1
    return output_path, count


def _merge_pair_rbh_outputs(output_path: Path, pair_outputs: list[tuple[Path, int]]) -> int:
    count = 0
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("source_protein_index\ttarget_protein_index\tweight\n")
        for pair_path, pair_count in pair_outputs:
            with pair_path.open("r", encoding="utf-8") as pair_handle:
                for line in pair_handle:
                    handle.write(line)
            count += pair_count
    return count


def _iter_completed_bidirectional_jobs(comparison_jobs_tsv: Path) -> Iterable[tuple[str, str]]:
    jobs: dict[tuple[int, int], str] = {}
    with comparison_jobs_tsv.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        required = ["job_id", "source_genome_index", "target_genome_index", "status"]
        index = {field: header.index(field) for field in required}
        for raw_line in handle:
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            if fields[index["status"]] != "done":
                continue
            source = int(fields[index["source_genome_index"]])
            target = int(fields[index["target_genome_index"]])
            jobs[(source, target)] = fields[index["job_id"]]

    emitted: set[tuple[int, int]] = set()
    for source, target in sorted(jobs):
        pair = normalize_edge(source, target)
        if pair in emitted:
            continue
        reverse = (target, source)
        if reverse not in jobs:
            continue
        emitted.add(pair)
        yield jobs[(source, target)], jobs[reverse]


def _best_hits_by_query(path: Path) -> tuple[dict[int, float], dict[int, BestHitTargets]]:
    best_weight: dict[int, float] = {}
    best_targets: dict[int, BestHitTargets] = {}
    for hit in iter_hits(path):
        current = best_weight.get(hit.query_protein_index)
        if current is None or hit.weight > current:
            best_weight[hit.query_protein_index] = hit.weight
            best_targets[hit.query_protein_index] = hit.subject_protein_index
        elif hit.weight == current:
            _append_tied_hit(hit.query_protein_index, hit.subject_protein_index, best_targets)
    return best_weight, best_targets


def _record_pair_rbh_edges(
    path: Path,
    query_hits: tuple[dict[int, float], dict[int, BestHitTargets]],
    reverse_hits: tuple[dict[int, float], dict[int, BestHitTargets]],
    retained_best: dict[int, WeightedEdge],
) -> None:
    _query_weights, query_targets = query_hits
    _reverse_weights, reverse_targets = reverse_hits
    for hit in iter_hits(path):
        if _hit_contains(query_targets.get(hit.query_protein_index), hit.subject_protein_index) and _hit_contains(
            reverse_targets.get(hit.subject_protein_index),
            hit.query_protein_index,
        ):
            _record_undirected_best(
                WeightedEdge(hit.query_protein_index, hit.subject_protein_index, hit.weight),
                retained_best,
            )


def _genome_indexes_by_protein(proteins: dict[int, ProteinInfo]) -> GenomeIndexLookup:
    if not proteins:
        return []
    max_index = max(proteins)
    if max_index <= len(proteins) * 2:
        lookup = [-1] * (max_index + 1)
        for index, protein in proteins.items():
            lookup[index] = protein.genome_index
        return lookup
    return {index: protein.genome_index for index, protein in proteins.items()}


def _record_best(
    query: int,
    target: int,
    target_genome: int,
    weight: float,
    best_weight: dict[int, float],
    directed_hits: dict[int, BestHitTargets],
) -> None:
    key = pack_directed_pair(query, target_genome)
    current = best_weight.get(key)
    if current is None or weight > current:
        best_weight[key] = weight
        directed_hits[key] = target
    elif weight == current:
        _append_tied_hit(key, target, directed_hits)


def _append_tied_hit(key: int, target: int, directed_hits: dict[int, BestHitTargets]) -> None:
    current = directed_hits.get(key)
    if current is None:
        directed_hits[key] = target
    elif isinstance(current, int):
        if current != target:
            directed_hits[key] = (current, target)
    elif target not in current:
        directed_hits[key] = current + (target,)


def _hit_contains(hits: BestHitTargets | None, target: int) -> bool:
    if hits is None:
        return False
    if isinstance(hits, int):
        return hits == target
    return target in hits
