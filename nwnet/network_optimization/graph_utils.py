from __future__ import annotations

from collections import deque

from .graph_io import EdgeRecord


def build_adjacency(edges: list[EdgeRecord]) -> dict[int, dict[int, float]]:
    adjacency: dict[int, dict[int, float]] = {}
    for edge in edges:
        adjacency.setdefault(edge.source, {})[edge.target] = edge.weight
        adjacency.setdefault(edge.target, {})[edge.source] = edge.weight
    return adjacency


def connected_components(edges: list[EdgeRecord]) -> list[set[int]]:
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
    components.sort(key=lambda component: (-len(component), min(component)))
    return components


def edge_count_for_component(edges: list[EdgeRecord], component: set[int]) -> int:
    return sum(1 for edge in edges if edge.source in component and edge.target in component)


def weighted_degree(edges: list[EdgeRecord]) -> dict[int, float]:
    degree: dict[int, float] = {}
    for edge in edges:
        degree[edge.source] = degree.get(edge.source, 0.0) + edge.weight
        degree[edge.target] = degree.get(edge.target, 0.0) + edge.weight
    return degree


def jaccard_update(edges: list[EdgeRecord]) -> list[EdgeRecord]:
    adjacency = {node: set(neighbors) for node, neighbors in build_adjacency(edges).items()}
    updated: list[EdgeRecord] = []
    for edge in edges:
        source_neighbors = adjacency.get(edge.source, set())
        target_neighbors = adjacency.get(edge.target, set())
        union = source_neighbors | target_neighbors
        jaccard = 0.0 if not union else len(source_neighbors & target_neighbors) / len(union)
        updated.append(
            EdgeRecord(
                source=edge.source,
                target=edge.target,
                weight=edge.weight * (1.0 + jaccard),
                identity=edge.identity,
                coverage=edge.coverage,
                evalue=edge.evalue,
                bitscore=edge.bitscore,
            )
        )
    return updated
