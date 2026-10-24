from __future__ import annotations

import hashlib
import importlib
import random
import threading
from collections import deque

from .graph_io import MclEdge

DEFAULT_SEED = 42

# igraph exposes a single process-wide random number generator, so concurrent
# Louvain calls must not reseed it at the same time.
_IGRAPH_RNG_LOCK = threading.Lock()


class IgraphUnavailableError(RuntimeError):
    pass


def require_igraph():
    try:
        return importlib.import_module("igraph")
    except ModuleNotFoundError as exc:
        raise IgraphUnavailableError("Python package 'igraph' is required for Louvain modularity analysis.") from exc


def derive_seed(seed: int, nodes: set[int]) -> int:
    """Derive a component-specific seed from the global seed.

    Connected components are analysed in parallel, so each one needs its own
    seed to keep the outcome independent of the scheduling order while staying
    reproducible across runs that use the same --seed.
    """
    digest = hashlib.sha256(f"{seed}:{len(nodes)}:{min(nodes)}:{max(nodes)}".encode("utf-8"))
    return int.from_bytes(digest.digest()[:8], "big")


def build_adjacency(edges: list[MclEdge]) -> dict[int, dict[int, float]]:
    adjacency: dict[int, dict[int, float]] = {}
    for edge in edges:
        adjacency.setdefault(edge.source, {})[edge.target] = edge.weight
        adjacency.setdefault(edge.target, {})[edge.source] = edge.weight
    return adjacency


def connected_components(edges: list[MclEdge]) -> list[set[int]]:
    adjacency = build_adjacency(edges)
    remaining = set(adjacency)
    components: list[set[int]] = []
    while remaining:
        start = next(iter(remaining))
        remaining.remove(start)
        component = {start}
        queue = deque([start])
        while queue:
            node = queue.popleft()
            for neighbor in adjacency[node]:
                if neighbor in remaining:
                    remaining.remove(neighbor)
                    component.add(neighbor)
                    queue.append(neighbor)
        components.append(component)
    components.sort(key=lambda item: (-len(item), min(item)))
    return components


def subgraph_edges(edges: list[MclEdge], nodes: set[int]) -> list[MclEdge]:
    return [edge for edge in edges if edge.source in nodes and edge.target in nodes]


def component_edge_lists(edges: list[MclEdge], components: list[set[int]]) -> list[list[MclEdge]]:
    component_by_node: dict[int, int] = {}
    for cc_id, component in enumerate(components):
        for node in component:
            component_by_node[node] = cc_id
    grouped: list[list[MclEdge]] = [[] for _component in components]
    for edge in edges:
        source_cc = component_by_node.get(edge.source)
        if source_cc is not None and source_cc == component_by_node.get(edge.target):
            grouped[source_cc].append(edge)
    return grouped


def density(node_count: int, edge_count: int) -> float:
    if node_count < 2:
        return 0.0
    return (2.0 * edge_count) / (node_count * (node_count - 1))


def louvain_communities(edges: list[MclEdge], nodes: set[int], seed: int = DEFAULT_SEED) -> list[set[int]]:
    if not nodes:
        return []
    graph, ordered_nodes = _build_igraph(edges, nodes)
    if graph.ecount() == 0:
        return [{node} for node in sorted(nodes)]
    weights = graph.es["weight"]
    igraph = require_igraph()
    with _IGRAPH_RNG_LOCK:
        igraph.set_random_number_generator(random.Random(derive_seed(seed, nodes)))
        try:
            clustering = graph.community_multilevel(weights=weights)
        finally:
            igraph.set_random_number_generator(random)
    communities = [{ordered_nodes[index] for index in cluster} for cluster in clustering]
    communities.sort(key=lambda item: min(item))
    return communities


def modularity(edges: list[MclEdge], communities: list[set[int]]) -> float:
    nodes = set().union(*communities) if communities else set()
    if not edges or not nodes:
        return 0.0
    graph, ordered_nodes = _build_igraph(edges, nodes)
    if graph.ecount() == 0:
        return 0.0
    node_to_index = {node: index for index, node in enumerate(ordered_nodes)}
    membership = [0] * len(ordered_nodes)
    for community_index, community in enumerate(communities):
        for node in community:
            membership[node_to_index[node]] = community_index
    return float(graph.modularity(membership, weights=graph.es["weight"]))


def _build_igraph(edges: list[MclEdge], nodes: set[int]):
    igraph = require_igraph()
    ordered_nodes = sorted(nodes)
    node_to_index = {node: index for index, node in enumerate(ordered_nodes)}
    graph_edges = [
        (node_to_index[edge.source], node_to_index[edge.target])
        for edge in edges
        if edge.source in node_to_index and edge.target in node_to_index
    ]
    graph = igraph.Graph(n=len(ordered_nodes), edges=graph_edges, directed=False)
    if graph_edges:
        graph.es["weight"] = [
            edge.weight
            for edge in edges
            if edge.source in node_to_index and edge.target in node_to_index
        ]
    return graph, ordered_nodes
