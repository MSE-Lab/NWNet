from __future__ import annotations

import math
from dataclasses import dataclass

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


def adaptive_inflation(graph_density: float, inflation_min: float, inflation_max: float) -> float:
    value = inflation_max - (inflation_max - inflation_min) * math.sqrt(max(0.0, min(1.0, graph_density)))
    return round(max(inflation_min, min(inflation_max, value)), 2)


def decide_cc_action(
    cc_id: int,
    nodes: set[int],
    edges: list[MclEdge],
    min_cc_size: int,
    modularity_threshold: float,
    default_inflation: float,
    inflation_min: float,
    inflation_max: float,
) -> CcMclDecision:
    graph_density = density(len(nodes), len(edges))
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
    )
