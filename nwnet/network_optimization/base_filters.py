from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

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
    if method == "rbh":
        return filter_rbh(edges, proteins)
    if method == "cutoff":
        return deduplicate_undirected_edges(edge for edge in edges if edge.weight >= min_weight)
    if method == "GBR":
        return filter_gbr(edges, proteins)
    raise ValueError(f"Unsupported network_method: {method}")


def apply_base_filter_from_file(
    path: Path,
    proteins: dict[int, ProteinInfo],
    method: str,
    min_weight: float,
) -> list[WeightedEdge]:
    if method == "rbh":
        return filter_rbh_from_file(path, proteins)
    if method == "cutoff":
        return deduplicate_undirected_edges(edge for edge in iter_initial_network(path) if edge.weight >= min_weight)
    if method == "GBR":
        return filter_gbr_from_file(path, proteins)
    raise ValueError(f"Unsupported network_method: {method}")


def write_base_filter_from_file(
    input_path: Path,
    output_path: Path,
    proteins: dict[int, ProteinInfo],
    method: str,
    min_weight: float,
) -> int:
    if method == "rbh":
        edges = filter_rbh_from_file_iter(input_path, proteins)
    elif method == "cutoff":
        edges = deduplicate_undirected_edges(edge for edge in iter_initial_network(input_path) if edge.weight >= min_weight)
    elif method == "GBR":
        edges = filter_gbr_from_file_iter(input_path, proteins)
    else:
        raise ValueError(f"Unsupported network_method: {method}")
    return write_weighted_edge_stream(output_path, edges)


def filter_rbh(edges: list[EdgeRecord], proteins: dict[int, ProteinInfo]) -> list[WeightedEdge]:
    genome_by_protein = {index: protein.genome_index for index, protein in proteins.items()}
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, set[int]] = {}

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
            forward is not None
            and reverse is not None
            and edge.target in forward
            and edge.source in reverse
        ):
            _record_undirected_best(edge, retained_best)
    return list(retained_best.values())


def filter_rbh_from_file(path: Path, proteins: dict[int, ProteinInfo]) -> list[WeightedEdge]:
    return list(filter_rbh_from_file_iter(path, proteins))


def filter_rbh_from_file_iter(path: Path, proteins: dict[int, ProteinInfo]) -> Iterable[WeightedEdge]:
    genome_by_protein = {index: protein.genome_index for index, protein in proteins.items()}
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, set[int]] = {}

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
            forward is not None
            and reverse is not None
            and edge.target in forward
            and edge.source in reverse
        ):
            _record_undirected_best(edge, retained_best)
    return retained_best.values()


def filter_gbr(edges: list[EdgeRecord], proteins: dict[int, ProteinInfo]) -> list[WeightedEdge]:
    genome_by_protein = {index: protein.genome_index for index, protein in proteins.items()}
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, set[int]] = {}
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
            forward is not None
            and reverse is not None
            and edge.target in forward
            and edge.source in reverse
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
    genome_by_protein = {index: protein.genome_index for index, protein in proteins.items()}
    best_weight: dict[int, float] = {}
    directed_hits: dict[int, set[int]] = {}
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
            forward is not None
            and reverse is not None
            and edge.target in forward
            and edge.source in reverse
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


def _record_undirected_best(edge: WeightedEdge, best: dict[int, WeightedEdge]) -> None:
    if edge.source == edge.target:
        return
    source, target = normalize_edge(edge.source, edge.target)
    key = pack_directed_pair(source, target)
    current = best.get(key)
    if current is None or edge.weight > current.weight:
        best[key] = WeightedEdge(source, target, edge.weight)


def _record_best(
    query: int,
    target: int,
    target_genome: int,
    weight: float,
    best_weight: dict[int, float],
    directed_hits: dict[int, set[int]],
) -> None:
    key = pack_directed_pair(query, target_genome)
    current = best_weight.get(key)
    if current is None or weight > current:
        best_weight[key] = weight
        directed_hits[key] = {target}
    elif weight == current:
        directed_hits[key].add(target)
