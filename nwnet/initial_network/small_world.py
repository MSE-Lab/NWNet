from __future__ import annotations

import random
from collections import deque
from dataclasses import dataclass
from pathlib import Path

from nwnet.core.io_utils import write_json, write_tsv
from nwnet.core.models import GenomeRecord


@dataclass(frozen=True, slots=True)
class SmallWorldResult:
    edges: list[tuple[int, int]]
    k: int
    warnings: list[str]
    metrics: dict[str, object]


def default_k(n: int) -> int:
    return max(1, n // 4)


def normalize_k(n: int, k: int | None, user_supplied: bool) -> tuple[int, list[str]]:
    if n < 2:
        raise ValueError("At least two genomes are required.")
    requested = default_k(n) if k is None else k
    if requested < 1:
        raise ValueError("k must be at least 1.")

    warnings: list[str] = []
    adjusted = requested
    if adjusted % 2 == 1:
        if adjusted + 1 < n:
            adjusted += 1
            if user_supplied:
                warnings.append(f"Input k={requested} is odd; adjusted to k={adjusted}.")
        elif user_supplied:
            warnings.append(f"Input k={requested} is odd; kept as k={adjusted} because n={n} has no larger valid k.")

    if adjusted >= n:
        adjusted = n - 1
        if n > 2 and adjusted % 2 == 1:
            adjusted -= 1
        if adjusted != requested:
            warnings.append(f"k={requested} exceeds valid range for n={n}; adjusted to k={adjusted}.")

    return adjusted, warnings


def build_newman_watts_strogatz(
    n: int, k: int | None = None, p: float = 0.2, seed: int = 42, user_supplied_k: bool = False
) -> SmallWorldResult:
    if not 0 <= p <= 1:
        raise ValueError("p must be between 0 and 1.")
    adjusted_k, warnings = normalize_k(n, k, user_supplied_k)
    rng = random.Random(seed)
    edge_set: set[tuple[int, int]] = set()

    if n == 2:
        edge_set.add((0, 1))
    else:
        nodes = list(range(n))
        edge_set, adjacency, ring_edges = _newman_watts_ring(n, adjusted_k)
        for source, _target in ring_edges:
            if rng.random() >= p:
                continue
            target = rng.choice(nodes)
            while target == source or _edge(source, target) in edge_set:
                target = rng.choice(nodes)
                if len(adjacency[source]) >= n - 1:
                    break
            else:
                _add_edge(edge_set, adjacency, source, target)

    edges = sorted(edge_set)
    metrics = compute_graph_metrics(n, edges)
    return SmallWorldResult(edges=edges, k=adjusted_k, warnings=warnings, metrics=metrics)


def write_genome_network(output_dir: Path, genomes: list[GenomeRecord], result: SmallWorldResult) -> None:
    genome_by_index = {genome.genome_index: genome for genome in genomes}
    network_dir = output_dir / "genome_network"
    write_tsv(
        network_dir / "genome_edges.tsv",
        ["source_genome_index", "target_genome_index", "source_genome_id", "target_genome_id"],
        (
            [
                source,
                target,
                genome_by_index[source].genome_id,
                genome_by_index[target].genome_id,
            ]
            for source, target in result.edges
        ),
    )
    metrics = dict(result.metrics)
    metrics["k"] = result.k
    metrics["warnings"] = result.warnings
    write_json(network_dir / "genome_network_metrics.json", metrics)


def compute_graph_metrics(n: int, edges: list[tuple[int, int]]) -> dict[str, object]:
    adjacency = _adjacency(n, edges)
    components = connected_components(adjacency)
    largest = max((len(component) for component in components), default=0)
    connected = len(components) == 1
    path_component = components[0] if connected else max(components, key=len)
    average_shortest_path = _average_shortest_path(adjacency, path_component)

    return {
        "node_count": n,
        "edge_count": len(edges),
        "average_degree": (2 * len(edges) / n) if n else 0,
        "is_connected": connected,
        "component_count": len(components),
        "largest_component_size": largest,
        "average_clustering": _average_clustering(adjacency),
        "average_shortest_path_length": average_shortest_path,
        "average_shortest_path_scope": "all_nodes" if connected else "largest_component",
    }


def connected_components(adjacency: dict[int, set[int]]) -> list[set[int]]:
    remaining = set(adjacency)
    components: list[set[int]] = []
    while remaining:
        start = min(remaining)
        queue = deque([start])
        component = {start}
        remaining.remove(start)
        while queue:
            node = queue.popleft()
            for neighbor in adjacency[node]:
                if neighbor in remaining:
                    remaining.remove(neighbor)
                    component.add(neighbor)
                    queue.append(neighbor)
        components.append(component)
    components.sort(key=lambda c: (min(c), len(c)))
    return components


def _edge(a: int, b: int) -> tuple[int, int]:
    return (a, b) if a < b else (b, a)


def _newman_watts_ring(n: int, k: int) -> tuple[set[tuple[int, int]], dict[int, list[int]], list[tuple[int, int]]]:
    edge_set: set[tuple[int, int]] = set()
    adjacency: dict[int, list[int]] = {node: [] for node in range(n)}
    nodes = list(range(n))

    for distance in range(1, k // 2 + 1):
        targets = nodes[distance:] + nodes[:distance]
        for source, target in zip(nodes, targets):
            _add_edge(edge_set, adjacency, source, target)

    return edge_set, adjacency, _edge_view_order(nodes, adjacency)


def _add_edge(edge_set: set[tuple[int, int]], adjacency: dict[int, list[int]], source: int, target: int) -> None:
    normalized = _edge(source, target)
    if normalized in edge_set:
        return
    edge_set.add(normalized)
    adjacency[source].append(target)
    adjacency[target].append(source)


def _edge_view_order(nodes: list[int], adjacency: dict[int, list[int]]) -> list[tuple[int, int]]:
    seen: set[int] = set()
    edges: list[tuple[int, int]] = []
    for source in nodes:
        seen.add(source)
        for target in adjacency[source]:
            if target not in seen:
                edges.append((source, target))
    return edges


def _adjacency(n: int, edges: list[tuple[int, int]]) -> dict[int, set[int]]:
    adjacency = {node: set() for node in range(n)}
    for source, target in edges:
        adjacency[source].add(target)
        adjacency[target].add(source)
    return adjacency


def _average_clustering(adjacency: dict[int, set[int]]) -> float:
    values: list[float] = []
    for node, neighbors in adjacency.items():
        degree = len(neighbors)
        if degree < 2:
            values.append(0.0)
            continue
        linked = 0
        neighbor_list = sorted(neighbors)
        for index, left in enumerate(neighbor_list):
            for right in neighbor_list[index + 1 :]:
                if right in adjacency[left]:
                    linked += 1
        values.append((2 * linked) / (degree * (degree - 1)))
    return sum(values) / len(values) if values else 0.0


def _average_shortest_path(adjacency: dict[int, set[int]], component: set[int]) -> float | None:
    if len(component) < 2:
        return 0.0
    distances: list[int] = []
    for source in sorted(component):
        seen = {source: 0}
        queue = deque([source])
        while queue:
            node = queue.popleft()
            for neighbor in adjacency[node]:
                if neighbor in component and neighbor not in seen:
                    seen[neighbor] = seen[node] + 1
                    queue.append(neighbor)
        for target, distance in seen.items():
            if target > source:
                distances.append(distance)
    return sum(distances) / len(distances) if distances else None
