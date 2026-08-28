from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

from nwnet.core.signatures import node_signature

from .graph_io import MclEdge
from .louvain import density, louvain_communities, modularity


@dataclass(frozen=True, slots=True)
class CcMclDecision:
    cc_id: int
    node_count: int
    node_signature: str
    edge_count: int
    density: float
    modularity: float
    community_count: int
    inflation: float
    mcl_action: str
    genome_coverage_fraction: float = 0.0
    single_copy_fraction: float = 0.0


def adaptive_inflation(graph_density: float, inflation_min: float, inflation_max: float) -> float:
    value = inflation_max - (inflation_max - inflation_min) * math.sqrt(max(0.0, min(1.0, graph_density)))
    return round(max(inflation_min, min(inflation_max, value)), 2)


def genome_coverage_metrics(
    nodes: set[int],
    protein_to_genome: Sequence[int] | None,
    genome_count: int,
) -> tuple[float, float]:
    """Compute how broadly a CC covers genomes and how "clean" its copy-number pattern is.

    Returns (genome_coverage_fraction, single_copy_fraction):
    - genome_coverage_fraction: fraction of all genomes represented in this CC.
    - single_copy_fraction: among genomes represented in this CC, the fraction that
      contribute exactly one protein (i.e. a clean single-copy pattern).
    """
    if not protein_to_genome or genome_count <= 0 or not nodes:
        return 0.0, 0.0
    copy_counts: dict[int, int] = {}
    for protein_index in nodes:
        genome_index = protein_to_genome[protein_index]
        copy_counts[genome_index] = copy_counts.get(genome_index, 0) + 1
    covered_genomes = len(copy_counts)
    coverage_fraction = covered_genomes / genome_count
    single_copy_genomes = sum(1 for count in copy_counts.values() if count == 1)
    single_copy_fraction = single_copy_genomes / covered_genomes if covered_genomes else 0.0
    return coverage_fraction, single_copy_fraction


def decide_cc_action(
    cc_id: int,
    nodes: set[int],
    edges: list[MclEdge],
    min_cc_size: int,
    modularity_threshold: float,
    default_inflation: float,
    inflation_min: float,
    inflation_max: float,
    protein_to_genome: Sequence[int] | None = None,
    genome_count: int = 0,
    genome_coverage_threshold: float = 0.9,
    single_copy_threshold: float = 0.9,
) -> CcMclDecision:
    graph_density = density(len(nodes), len(edges))
    coverage_fraction, single_copy_fraction = genome_coverage_metrics(nodes, protein_to_genome, genome_count)

    if (
        protein_to_genome is not None
        and genome_count > 0
        and coverage_fraction >= genome_coverage_threshold
        and single_copy_fraction >= single_copy_threshold
    ):
        return CcMclDecision(
            cc_id=cc_id,
            node_count=len(nodes),
            node_signature=node_signature(nodes),
            edge_count=len(edges),
            density=graph_density,
            modularity=0.0,
            community_count=1,
            inflation=default_inflation,
            mcl_action="core_single_copy_override",
            genome_coverage_fraction=coverage_fraction,
            single_copy_fraction=single_copy_fraction,
        )

    if len(nodes) < min_cc_size:
        return CcMclDecision(
            cc_id=cc_id,
            node_count=len(nodes),
            node_signature=node_signature(nodes),
            edge_count=len(edges),
            density=graph_density,
            modularity=0.0,
            community_count=1,
            inflation=default_inflation,
            mcl_action="skip_small_cc",
            genome_coverage_fraction=coverage_fraction,
            single_copy_fraction=single_copy_fraction,
        )

    communities = louvain_communities(edges, nodes)
    q_value = modularity(edges, communities)
    if q_value < modularity_threshold:
        return CcMclDecision(
            cc_id=cc_id,
            node_count=len(nodes),
            node_signature=node_signature(nodes),
            edge_count=len(edges),
            density=graph_density,
            modularity=q_value,
            community_count=len(communities),
            inflation=default_inflation,
            mcl_action="default_inflation",
            genome_coverage_fraction=coverage_fraction,
            single_copy_fraction=single_copy_fraction,
        )

    return CcMclDecision(
        cc_id=cc_id,
        node_count=len(nodes),
        node_signature=node_signature(nodes),
        edge_count=len(edges),
        density=graph_density,
        modularity=q_value,
        community_count=len(communities),
        inflation=adaptive_inflation(graph_density, inflation_min, inflation_max),
        mcl_action="adaptive_inflation",
        genome_coverage_fraction=coverage_fraction,
        single_copy_fraction=single_copy_fraction,
    )
