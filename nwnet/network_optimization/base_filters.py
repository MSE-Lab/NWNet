from __future__ import annotations

from collections import defaultdict

from .graph_io import EdgeRecord, ProteinInfo, normalize_edge


def deduplicate_undirected_edges(edges: list[EdgeRecord]) -> list[EdgeRecord]:
    best: dict[tuple[int, int], EdgeRecord] = {}
    for edge in edges:
        if edge.source == edge.target:
            continue
        source, target = normalize_edge(edge.source, edge.target)
        normalized = EdgeRecord(source, target, edge.weight, edge.identity, edge.coverage, edge.evalue, edge.bitscore)
        current = best.get((source, target))
        if current is None or normalized.weight > current.weight:
            best[(source, target)] = normalized
    return list(best.values())


def apply_base_filter(
    edges: list[EdgeRecord],
    proteins: dict[int, ProteinInfo],
    method: str,
    min_weight: float,
) -> list[EdgeRecord]:
    if method == "rbh":
        return filter_rbh(edges, proteins)
    if method == "cutoff":
        return deduplicate_undirected_edges([edge for edge in edges if edge.weight >= min_weight])
    if method == "global-best-hit":
        rbh_edges = filter_rbh(edges, proteins)
        if not rbh_edges:
            return []
        threshold = min(edge.weight for edge in rbh_edges)
        return deduplicate_undirected_edges([edge for edge in edges if edge.weight >= threshold])
    if method == "orthofinder":
        return filter_orthofinder_like(edges, proteins)
    raise ValueError(f"Unsupported network_method: {method}")


def filter_rbh(edges: list[EdgeRecord], proteins: dict[int, ProteinInfo]) -> list[EdgeRecord]:
    best_weight: dict[tuple[int, int], float] = {}
    directed_hits: dict[tuple[int, int], set[int]] = defaultdict(set)

    for edge in edges:
        target_genome = proteins[edge.target].genome_index
        _record_best(edge.source, edge.target, target_genome, edge.weight, best_weight, directed_hits)

    retained: list[EdgeRecord] = []
    for edge in edges:
        source_genome = proteins[edge.source].genome_index
        target_genome = proteins[edge.target].genome_index
        if (
            edge.target in directed_hits[(edge.source, target_genome)]
            and edge.source in directed_hits[(edge.target, source_genome)]
        ):
            retained.append(edge)
    return deduplicate_undirected_edges(retained)


def filter_orthofinder_like(edges: list[EdgeRecord], proteins: dict[int, ProteinInfo]) -> list[EdgeRecord]:
    best_weight: dict[tuple[int, int], float] = {}
    directed_hits: dict[tuple[int, int], set[int]] = defaultdict(set)
    best_outgoing: dict[int, float] = {}

    for edge in edges:
        if edge.source == edge.target:
            continue
        source_genome = proteins[edge.source].genome_index
        target_genome = proteins[edge.target].genome_index
        if source_genome == target_genome:
            continue
        best_outgoing[edge.source] = max(best_outgoing.get(edge.source, 0.0), edge.weight)
        _record_best(edge.source, edge.target, target_genome, edge.weight, best_weight, directed_hits)

    threshold_by_query: dict[int, float] = {}
    for edge in edges:
        if edge.source == edge.target:
            continue
        source_genome = proteins[edge.source].genome_index
        target_genome = proteins[edge.target].genome_index
        if source_genome == target_genome:
            continue
        if (
            edge.target in directed_hits[(edge.source, target_genome)]
            and edge.source in directed_hits[(edge.target, source_genome)]
        ):
            current = threshold_by_query.get(edge.source)
            if current is None or edge.weight < current:
                threshold_by_query[edge.source] = edge.weight

    epsilon = 1e-12
    retained: list[EdgeRecord] = []
    for edge in edges:
        if edge.source == edge.target:
            continue
        source_genome = proteins[edge.source].genome_index
        target_genome = proteins[edge.target].genome_index
        if source_genome == target_genome:
            continue
        threshold = threshold_by_query.get(edge.source)
        if threshold is None:
            threshold = best_outgoing.get(edge.source, 0.0) + epsilon
        if edge.weight >= threshold:
            retained.append(edge)
    return deduplicate_undirected_edges(retained)


def _record_best(
    query: int,
    target: int,
    target_genome: int,
    weight: float,
    best_weight: dict[tuple[int, int], float],
    directed_hits: dict[tuple[int, int], set[int]],
) -> None:
    key = (query, target_genome)
    current = best_weight.get(key)
    if current is None or weight > current:
        best_weight[key] = weight
        directed_hits[key] = {target}
    elif weight == current:
        directed_hits[key].add(target)
