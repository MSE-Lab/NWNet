from __future__ import annotations

from dataclasses import dataclass

from .graph_io import WeightedEdge
from .graph_utils import connected_components
from .representatives import ConnectedComponentInfo


@dataclass(frozen=True, slots=True)
class MetaComponentInfo:
    meta_component_id: int
    cc_ids: set[int]
    protein_count: int
    representative_edge_count: int
    skipped: bool
    skip_reason: str


def cc_lookup(components: list[ConnectedComponentInfo]) -> dict[int, int]:
    lookup: dict[int, int] = {}
    for component in components:
        for node in component.nodes:
            lookup[node] = component.cc_id
    return lookup


def bridge_edges_between_components(edges: list[WeightedEdge], protein_to_cc: dict[int, int]) -> list[WeightedEdge]:
    return [edge for edge in edges if protein_to_cc[edge.source] != protein_to_cc[edge.target]]


def meta_components(
    components: list[ConnectedComponentInfo],
    bridge_edges: list[WeightedEdge],
    skip_largest: int,
    max_protein_count: int,
) -> list[MetaComponentInfo]:
    protein_to_cc = cc_lookup(components)
    meta_edges = [
        WeightedEdge(protein_to_cc[edge.source], protein_to_cc[edge.target], edge.weight)
        for edge in bridge_edges
        if protein_to_cc[edge.source] != protein_to_cc[edge.target]
    ]
    cc_sets = connected_components(meta_edges)
    cc_size = {component.cc_id: len(component.nodes) for component in components}
    rep_edge_count: dict[frozenset[int], int] = {}
    for meta_set in cc_sets:
        frozen = frozenset(meta_set)
        rep_edge_count[frozen] = sum(
            1
            for edge in meta_edges
            if edge.source in meta_set and edge.target in meta_set
        )

    ranked = sorted(
        [
            (meta_set, sum(cc_size[cc_id] for cc_id in meta_set), rep_edge_count.get(frozenset(meta_set), 0))
            for meta_set in cc_sets
        ],
        key=lambda item: (-item[1], min(item[0])),
    )

    infos: list[MetaComponentInfo] = []
    for meta_component_id, (cc_ids, protein_count, edge_count) in enumerate(ranked):
        skipped = False
        reason = "none"
        if len(cc_ids) < 2:
            skipped = True
            reason = "single_cc"
        elif meta_component_id < skip_largest:
            skipped = True
            reason = "skip_largest_rank"
        elif protein_count > max_protein_count:
            skipped = True
            reason = "too_large"
        infos.append(
            MetaComponentInfo(
                meta_component_id=meta_component_id,
                cc_ids=set(cc_ids),
                protein_count=protein_count,
                representative_edge_count=edge_count,
                skipped=skipped,
                skip_reason=reason,
            )
        )
    return infos


def cc_pair_jobs(meta_info: list[MetaComponentInfo]) -> list[tuple[int, int, int]]:
    jobs: list[tuple[int, int, int]] = []
    for meta_component in meta_info:
        if meta_component.skipped:
            continue
        cc_ids = sorted(meta_component.cc_ids)
        for left_index, left in enumerate(cc_ids):
            for right in cc_ids[left_index + 1 :]:
                jobs.append((meta_component.meta_component_id, left, right))
    return jobs


def direct_cc_pair_jobs(
    meta_info: list[MetaComponentInfo],
    bridge_edges: list[WeightedEdge],
    protein_to_cc: dict[int, int],
) -> list[tuple[int, int, int]]:
    cc_to_meta: dict[int, int] = {}
    for meta_component in meta_info:
        if meta_component.skipped:
            continue
        for cc_id in meta_component.cc_ids:
            cc_to_meta[cc_id] = meta_component.meta_component_id

    pairs: set[tuple[int, int, int]] = set()
    for edge in bridge_edges:
        left = protein_to_cc[edge.source]
        right = protein_to_cc[edge.target]
        if left == right:
            continue
        meta_id = cc_to_meta.get(left)
        if meta_id is None or cc_to_meta.get(right) != meta_id:
            continue
        source, target = sorted((left, right))
        pairs.add((meta_id, source, target))
    return sorted(pairs)
