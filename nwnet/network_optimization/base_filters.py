from __future__ import annotations

from collections.abc import Callable, Iterable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from nwnet.alignment.hits import iter_hits
from nwnet.core.progress import log

from .graph_io import (
    EdgeRecord,
    ProteinInfo,
    WeightedEdge,
    iter_initial_network,
    read_edge_columns,
    normalize_edge,
    pack_directed_pair,
    write_weighted_edge_stream,
)


BestHitTargets = int | tuple[int, ...]
GenomeIndexLookup = list[int] | dict[int, int]
# Filters need two or three passes over the edges, so callers supply a factory that
# returns a fresh iterable instead of a single consumable iterator. This lets the same
# implementation serve both an in-memory list and a re-readable file stream.
EdgeSource = Callable[[], Iterable[EdgeRecord]]
# Above this genome count, in-memory global RBH filtering is refused and the job-based
# variant (which streams the per-genome-pair alignment files) is required instead. This is
# a memory guard rather than a tuning knob: the switch is automatic whenever the caller
# supplies alignments_dir and comparison_jobs_tsv.
JOB_BASED_RBH_GENOME_THRESHOLD = 500
# Added to a query's strongest outgoing weight so that the ">= threshold" test can never
# succeed for queries that have no reciprocal best hit at all.
GBR_NO_RBH_EPSILON = 1e-12


def deduplicate_undirected_edges_reference(edges: Iterable[WeightedEdge]) -> list[WeightedEdge]:
    best: dict[int, WeightedEdge] = {}
    for edge in edges:
        _record_undirected_best(edge, best)
    return list(best.values())


def deduplicate_undirected_edges(edges: Iterable[WeightedEdge]) -> list[WeightedEdge]:
    """Drop self-loops and keep the largest weight per undirected pair, ordered by first appearance."""
    if not isinstance(edges, list):
        edges = list(edges)
    count = len(edges)
    if count == 0:
        return []
    source = np.fromiter((edge.source for edge in edges), dtype=np.int64, count=count)
    target = np.fromiter((edge.target for edge in edges), dtype=np.int64, count=count)
    weight = np.fromiter((edge.weight for edge in edges), dtype=np.float64, count=count)
    del edges
    low, high, best = dedupe_undirected_arrays(source, target, weight)
    return [WeightedEdge(a, b, w) for a, b, w in zip(low.tolist(), high.tolist(), best.tolist())]


def dedupe_undirected_arrays(
    source: np.ndarray, target: np.ndarray, weight: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    keep = np.flatnonzero(source != target)
    if keep.shape[0] == 0:
        return source[:0], target[:0], weight[:0]
    low = np.minimum(source[keep], target[keep])
    high = np.maximum(source[keep], target[keep])
    kept_weight = weight[keep]
    pair_key = (low << 32) | high
    order = np.argsort(pair_key, kind="stable")
    sorted_keys = pair_key[order]
    starts = np.flatnonzero(np.concatenate(([True], sorted_keys[1:] != sorted_keys[:-1])))
    pair_max = np.maximum.reduceat(kept_weight[order], starts)
    first_position = order[starts]
    emit = np.argsort(first_position, kind="stable")
    first_position = first_position[emit]
    return low[first_position], high[first_position], pair_max[emit]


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


def apply_base_filter(
    edges: list[EdgeRecord],
    proteins: dict[int, ProteinInfo],
    method: str,
    min_weight: float,
) -> list[WeightedEdge]:
    """Filter an in-memory edge list. The streaming counterpart is write_base_filter_from_file()."""
    return list(_apply_base_filter(lambda: edges, proteins, method, min_weight))


def write_base_filter_from_file(
    input_path: Path,
    output_path: Path,
    proteins: dict[int, ProteinInfo],
    method: str,
    min_weight: float,
) -> int:
    """Filter an initial-network file and stream the result to disk without materializing it."""
    if method == "RBH":
        _ensure_global_rbh_allowed(proteins)
        return _write_rbh_filter_vectorized(input_path, output_path, proteins)
    if method in ("cutoff", "GBR", "GBR_MAD"):
        return _write_filter_vectorized(input_path, output_path, proteins, method, min_weight)
    edges = _apply_base_filter(lambda: iter_initial_network(input_path), proteins, method, min_weight)
    return write_weighted_edge_stream(output_path, edges)


def _apply_base_filter(
    edge_source: EdgeSource,
    proteins: dict[int, ProteinInfo],
    method: str,
    min_weight: float,
) -> Iterable[WeightedEdge]:
    if method == "RBH":
        _ensure_global_rbh_allowed(proteins)
        return _filter_rbh(edge_source, proteins)
    if method == "cutoff":
        return deduplicate_undirected_edges(edge for edge in edge_source() if edge.weight >= min_weight)
    if method == "GBR":
        return _filter_gbr(edge_source, proteins)
    if method == "GBR_MAD":
        return _filter_gbr_mad(edge_source, proteins)
    raise ValueError(f"Unsupported network_method: {method}")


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


def _filter_rbh(edge_source: EdgeSource, proteins: dict[int, ProteinInfo]) -> Iterable[WeightedEdge]:
    """Keep edges that are the mutual best hit between their two proteins' genomes.

    Unlike the GBR filters below, same-genome edges are not skipped: the best hit is
    tracked per (query, target genome) pair, so an in-genome edge simply competes within
    its own genome bucket and can be retained as a within-genome reciprocal best hit.
    """
    genome_by_protein = _genome_indexes_by_protein(proteins)
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, BestHitTargets] = {}

    for edge in edge_source():
        target_genome = genome_by_protein[edge.target]
        _record_best(edge.source, edge.target, target_genome, edge.weight, best_weight, directed_hits)

    retained_best: dict[int, WeightedEdge] = {}
    for edge in edge_source():
        if _is_reciprocal_best(edge, genome_by_protein, directed_hits):
            _record_undirected_best(edge, retained_best)
    return retained_best.values()


def _read_edge_arrays(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Read source, target and weight columns of an initial network into numpy arrays."""
    source, target, weight = read_edge_columns(path, ["source_protein_index", "target_protein_index", "weight"])
    return source.astype(np.int64), target.astype(np.int64), weight


def rbh_filter_arrays(
    source: np.ndarray,
    target: np.ndarray,
    weight: np.ndarray,
    genome_of: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized equivalent of _filter_rbh; returns undirected (source, target, weight) arrays.

    Same semantics as the dict-based filter: the best hit is tracked per (query, target genome),
    all hits tied at the maximum weight count as best, an edge is kept when both directions are
    best hits, and the kept edges are deduplicated per undirected pair keeping the largest weight
    (output ordered by first appearance of each pair).
    """
    count = source.shape[0]
    if count == 0:
        return source, target, weight
    group_key = (source << 32) | genome_of[target]
    order = np.argsort(group_key, kind="stable")
    sorted_keys = group_key[order]
    sorted_weights = weight[order]
    starts = np.flatnonzero(np.concatenate(([True], sorted_keys[1:] != sorted_keys[:-1])))
    group_max = np.maximum.reduceat(sorted_weights, starts)
    group_sizes = np.diff(np.concatenate((starts, [count])))
    is_best_sorted = sorted_weights == np.repeat(group_max, group_sizes)
    best_idx = order[is_best_sorted]
    del order, sorted_keys, sorted_weights, is_best_sorted, group_key

    best_pairs = np.unique((source[best_idx] << 32) | target[best_idx])
    reverse = (target[best_idx] << 32) | source[best_idx]
    position = np.searchsorted(best_pairs, reverse)
    position[position >= best_pairs.shape[0]] = best_pairs.shape[0] - 1
    reciprocal = best_pairs[position] == reverse
    keep = np.sort(best_idx[reciprocal])
    keep = keep[source[keep] != target[keep]]
    if keep.shape[0] == 0:
        return source[:0], target[:0], weight[:0]

    low = np.minimum(source[keep], target[keep])
    high = np.maximum(source[keep], target[keep])
    pair_key = (low << 32) | high
    pair_order = np.argsort(pair_key, kind="stable")
    sorted_pairs = pair_key[pair_order]
    pair_starts = np.flatnonzero(np.concatenate(([True], sorted_pairs[1:] != sorted_pairs[:-1])))
    pair_max = np.maximum.reduceat(weight[keep][pair_order], pair_starts)
    first_position = pair_order[pair_starts]
    emit_order = np.argsort(first_position, kind="stable")
    first_position = first_position[emit_order]
    return low[first_position], high[first_position], pair_max[emit_order]


def _genome_array(proteins: dict[int, ProteinInfo]) -> np.ndarray:
    genome_of = np.full(max(proteins) + 1 if proteins else 1, -1, dtype=np.int64)
    for index, protein in proteins.items():
        genome_of[index] = protein.genome_index
    return genome_of


def _write_edge_arrays(output_path: Path, low: np.ndarray, high: np.ndarray, weight: np.ndarray) -> int:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    chunk = 500_000
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("source_protein_index\ttarget_protein_index\tweight\n")
        for begin in range(0, low.shape[0], chunk):
            end = begin + chunk
            handle.write(
                "".join(
                    f"{a}\t{b}\t{w:.6g}\n"
                    for a, b, w in zip(low[begin:end].tolist(), high[begin:end].tolist(), weight[begin:end].tolist())
                )
            )
    return int(low.shape[0])


def _write_rbh_filter_vectorized(input_path: Path, output_path: Path, proteins: dict[int, ProteinInfo]) -> int:
    source, target, weight = _read_edge_arrays(input_path)
    low, high, kept_weight = rbh_filter_arrays(source, target, weight, _genome_array(proteins))
    del source, target, weight
    return _write_edge_arrays(output_path, low, high, kept_weight)


def _write_filter_vectorized(
    input_path: Path, output_path: Path, proteins: dict[int, ProteinInfo], method: str, min_weight: float
) -> int:
    source, target, weight = _read_edge_arrays(input_path)
    if method == "cutoff":
        keep = weight >= min_weight
        low, high, kept_weight = dedupe_undirected_arrays(source[keep], target[keep], weight[keep])
    elif method == "GBR_MAD":
        low, high, kept_weight = gbr_filter_arrays(source, target, weight, _genome_array(proteins), mad=True)
    else:
        low, high, kept_weight = gbr_filter_arrays(source, target, weight, _genome_array(proteins))
    del source, target, weight
    return _write_edge_arrays(output_path, low, high, kept_weight)


def _group_reduce(keys: np.ndarray, values: np.ndarray, ufunc: np.ufunc) -> tuple[np.ndarray, np.ndarray]:
    order = np.argsort(keys, kind="stable")
    sorted_keys = keys[order]
    starts = np.flatnonzero(np.concatenate(([True], sorted_keys[1:] != sorted_keys[:-1])))
    return sorted_keys[starts], ufunc.reduceat(values[order], starts)


def _reciprocal_best_mask(
    source: np.ndarray, target: np.ndarray, weight: np.ndarray, genome_of: np.ndarray
) -> np.ndarray:
    """Boolean mask of edges that are best hits (ties included) in both directions."""
    group_key = (source << 32) | genome_of[target]
    order = np.argsort(group_key, kind="stable")
    sorted_keys = group_key[order]
    sorted_weights = weight[order]
    starts = np.flatnonzero(np.concatenate(([True], sorted_keys[1:] != sorted_keys[:-1])))
    group_max = np.maximum.reduceat(sorted_weights, starts)
    group_sizes = np.diff(np.concatenate((starts, [source.shape[0]])))
    best_idx = order[sorted_weights == np.repeat(group_max, group_sizes)]
    best_pairs = np.unique((source[best_idx] << 32) | target[best_idx])
    reverse = (target[best_idx] << 32) | source[best_idx]
    position = np.searchsorted(best_pairs, reverse)
    position[position >= best_pairs.shape[0]] = best_pairs.shape[0] - 1
    # Reciprocity is a property of the (source, target) pair: a weaker duplicate edge of a
    # reciprocal pair counts as reciprocal too, exactly like the dict-based filter.
    reciprocal_pairs = np.unique((source[best_idx] << 32)[best_pairs[position] == reverse] | target[best_idx][best_pairs[position] == reverse])
    if reciprocal_pairs.shape[0] == 0:
        return np.zeros(source.shape[0], dtype=bool)
    edge_pairs = (source << 32) | target
    spot = np.minimum(np.searchsorted(reciprocal_pairs, edge_pairs), reciprocal_pairs.shape[0] - 1)
    return reciprocal_pairs[spot] == edge_pairs


def _group_median(sorted_values: np.ndarray, starts: np.ndarray, sizes: np.ndarray) -> np.ndarray:
    low = sorted_values[starts + (sizes - 1) // 2]
    high = sorted_values[starts + sizes // 2]
    return np.where(sizes % 2 == 1, low, (low + high) / 2.0)


def _mad_thresholds(sources: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Per-query robust MAD threshold, same rules as _robust_mad_threshold."""
    order = np.lexsort((weights, sources))
    s, w = sources[order], weights[order]
    starts = np.flatnonzero(np.concatenate(([True], s[1:] != s[:-1])))
    sizes = np.diff(np.concatenate((starts, [s.shape[0]])))
    median = _group_median(w, starts, sizes)
    dev = np.abs(w - np.repeat(median, sizes))
    dev_sorted = dev[np.lexsort((dev, s))]
    mad = _group_median(dev_sorted, starts, sizes)
    threshold = np.where(mad == 0.0, w[starts], median - 1.4826 * mad)
    threshold = np.where(sizes == 1, w[starts], threshold)
    return s[starts], threshold


def gbr_filter_arrays(
    source: np.ndarray, target: np.ndarray, weight: np.ndarray, genome_of: np.ndarray, mad: bool = False
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized equivalent of _filter_gbr; returns undirected (source, target, weight) arrays."""
    cross = (source != target) & (genome_of[source] != genome_of[target])
    s, t, w = source[cross], target[cross], weight[cross]
    if s.shape[0] == 0:
        return s, t, w
    reciprocal = _reciprocal_best_mask(s, t, w, genome_of)
    max_sources, max_out = _group_reduce(s, w, np.maximum)
    threshold = max_out[np.searchsorted(max_sources, s)] + GBR_NO_RBH_EPSILON
    has = np.zeros(s.shape[0], dtype=bool)
    if reciprocal.any():
        min_sources, min_rbh = _group_reduce(s[reciprocal], w[reciprocal], np.minimum)
        position = np.minimum(np.searchsorted(min_sources, s), min_sources.shape[0] - 1)
        has = min_sources[position] == s
        threshold = np.where(has, min_rbh[position], threshold)
    if mad:
        rest = ~has
        threshold = np.where(has, threshold, 0.0)
        if rest.any():
            mad_sources, mad_threshold = _mad_thresholds(s[rest], w[rest])
            threshold[rest] = mad_threshold[np.searchsorted(mad_sources, s[rest])]
    keep = w >= threshold
    return dedupe_undirected_arrays(s[keep], t[keep], w[keep])


def _filter_gbr(edge_source: EdgeSource, proteins: dict[int, ProteinInfo]) -> Iterable[WeightedEdge]:
    """Graph-based refinement: per query, keep every edge at least as strong as its weakest
    reciprocal best hit; queries without any reciprocal best hit keep nothing."""
    genome_by_protein = _genome_indexes_by_protein(proteins)
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, BestHitTargets] = {}
    best_outgoing: dict[int, float] = {}

    for edge in _iter_cross_genome_edges(edge_source, genome_by_protein):
        target_genome = genome_by_protein[edge.target]
        best_outgoing[edge.source] = max(best_outgoing.get(edge.source, 0.0), edge.weight)
        _record_best(edge.source, edge.target, target_genome, edge.weight, best_weight, directed_hits)

    threshold_by_query = _reciprocal_best_thresholds(edge_source, genome_by_protein, directed_hits)

    retained_best: dict[int, WeightedEdge] = {}
    for edge in _iter_cross_genome_edges(edge_source, genome_by_protein):
        threshold = threshold_by_query.get(edge.source)
        if threshold is None:
            # No reciprocal best hit for this query: put the bar just above its strongest
            # outgoing edge so that nothing is retained.
            threshold = best_outgoing.get(edge.source, 0.0) + GBR_NO_RBH_EPSILON
        if edge.weight >= threshold:
            _record_undirected_best(edge, retained_best)
    return retained_best.values()


def _filter_gbr_mad(edge_source: EdgeSource, proteins: dict[int, ProteinInfo]) -> Iterable[WeightedEdge]:
    """GBR with a median/MAD fallback: queries without any reciprocal best hit fall back to a
    robust lower bound on their own weight distribution instead of being dropped entirely."""
    genome_by_protein = _genome_indexes_by_protein(proteins)
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, BestHitTargets] = {}

    for edge in _iter_cross_genome_edges(edge_source, genome_by_protein):
        target_genome = genome_by_protein[edge.target]
        _record_best(edge.source, edge.target, target_genome, edge.weight, best_weight, directed_hits)

    threshold_by_query = _reciprocal_best_thresholds(edge_source, genome_by_protein, directed_hits)

    weights_by_query: dict[int, list[float]] = {}
    for edge in _iter_cross_genome_edges(edge_source, genome_by_protein):
        if edge.source in threshold_by_query:
            continue
        weights_by_query.setdefault(edge.source, []).append(edge.weight)

    mad_threshold_by_query = {
        source: _robust_mad_threshold(weights) for source, weights in weights_by_query.items()
    }

    retained_best: dict[int, WeightedEdge] = {}
    for edge in _iter_cross_genome_edges(edge_source, genome_by_protein):
        threshold = threshold_by_query.get(edge.source)
        if threshold is None:
            threshold = mad_threshold_by_query.get(edge.source, 0.0)
        if edge.weight >= threshold:
            _record_undirected_best(edge, retained_best)
    return retained_best.values()


def _iter_cross_genome_edges(
    edge_source: EdgeSource,
    genome_by_protein: GenomeIndexLookup,
) -> Iterable[EdgeRecord]:
    for edge in edge_source():
        if edge.source == edge.target:
            continue
        if genome_by_protein[edge.source] == genome_by_protein[edge.target]:
            continue
        yield edge


def _is_reciprocal_best(
    edge: EdgeRecord,
    genome_by_protein: GenomeIndexLookup,
    directed_hits: dict[int, BestHitTargets],
) -> bool:
    forward = directed_hits.get(pack_directed_pair(edge.source, genome_by_protein[edge.target]))
    reverse = directed_hits.get(pack_directed_pair(edge.target, genome_by_protein[edge.source]))
    return _hit_contains(forward, edge.target) and _hit_contains(reverse, edge.source)


def _reciprocal_best_thresholds(
    edge_source: EdgeSource,
    genome_by_protein: GenomeIndexLookup,
    directed_hits: dict[int, BestHitTargets],
) -> dict[int, float]:
    thresholds: dict[int, float] = {}
    for edge in _iter_cross_genome_edges(edge_source, genome_by_protein):
        if not _is_reciprocal_best(edge, genome_by_protein, directed_hits):
            continue
        current = thresholds.get(edge.source)
        if current is None or edge.weight < current:
            thresholds[edge.source] = edge.weight
    return thresholds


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
        if not forward_path.exists() or not reverse_path.exists():
            missing = [str(path) for path in (forward_path, reverse_path) if not path.exists()]
            log(f"WARNING: skipping RBH for genome pair {forward_job_id}/{reverse_job_id}; missing {', '.join(missing)}")
        else:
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
