from __future__ import annotations

from collections import deque

from .graph_io import EdgeRecord


def build_adjacency(edges: list[EdgeRecord]) -> dict[int, set[int]]:
    adjacency: dict[int, set[int]] = {}
    for edge in edges:
        adjacency.setdefault(edge.source, set()).add(edge.target)
        adjacency.setdefault(edge.target, set()).add(edge.source)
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
    adjacency = build_adjacency(edges)
    updated: list[EdgeRecord] = []
    for edge in edges:
        source_neighbors = adjacency.get(edge.source, set())
        target_neighbors = adjacency.get(edge.target, set())
        common = _intersection_size(source_neighbors, target_neighbors)
        union_size = len(source_neighbors) + len(target_neighbors) - common
        jaccard = 0.0 if union_size <= 0 else common / union_size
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


def _intersection_size(left: set[int], right: set[int]) -> int:
    if len(left) > len(right):
        left, right = right, left
    return sum(1 for node in left if node in right)
