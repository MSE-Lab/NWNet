from __future__ import annotations

import gc
import multiprocessing as mp
from collections import deque

from .graph_io import WeightedEdge


def build_adjacency(edges: list[WeightedEdge]) -> dict[int, set[int]]:
    adjacency: dict[int, set[int]] = {}
    for edge in edges:
        adjacency.setdefault(edge.source, set()).add(edge.target)
        adjacency.setdefault(edge.target, set()).add(edge.source)
    return adjacency


def connected_components(edges: list[WeightedEdge]) -> list[set[int]]:
    return connected_components_union_find(edges)


def connected_components_bfs(edges: list[WeightedEdge]) -> list[set[int]]:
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


def connected_components_union_find(edges: list[WeightedEdge]) -> list[set[int]]:
    parent: dict[int, int] = {}
    size: dict[int, int] = {}

    for edge in edges:
        _add_union_find_node(edge.source, parent, size)
        _add_union_find_node(edge.target, parent, size)
        _union(edge.source, edge.target, parent, size)

    components_by_root: dict[int, set[int]] = {}
    for node in parent:
        root = _find(node, parent)
        components_by_root.setdefault(root, set()).add(node)
    components = list(components_by_root.values())
    components.sort(key=lambda component: (-len(component), min(component)))
    return components


def connected_component_labels(edges: list[WeightedEdge]) -> tuple[dict[int, int], int]:
    parent: dict[int, int] = {}
    size: dict[int, int] = {}

    for edge in edges:
        _add_union_find_node(edge.source, parent, size)
        _add_union_find_node(edge.target, parent, size)
        _union(edge.source, edge.target, parent, size)

    root_to_cc: dict[int, int] = {}
    node_to_cc: dict[int, int] = {}
    for node in parent:
        root = _find(node, parent)
        cc_id = root_to_cc.setdefault(root, len(root_to_cc))
        node_to_cc[node] = cc_id
    return node_to_cc, len(root_to_cc)


def weighted_degree(edges: list[WeightedEdge]) -> dict[int, float]:
    degree: dict[int, float] = {}
    for edge in edges:
        degree[edge.source] = degree.get(edge.source, 0.0) + edge.weight
        degree[edge.target] = degree.get(edge.target, 0.0) + edge.weight
    return degree


def jaccard_update(edges: list[WeightedEdge]) -> list[WeightedEdge]:
    adjacency = build_adjacency(edges)
    for index, edge in enumerate(edges):
        source_neighbors = adjacency.get(edge.source, set())
        target_neighbors = adjacency.get(edge.target, set())
        common = _intersection_size(source_neighbors, target_neighbors)
        union_size = len(source_neighbors) + len(target_neighbors) - common
        jaccard = 0.0 if union_size <= 0 else common / union_size
        edges[index] = (
            WeightedEdge(
                source=edge.source,
                target=edge.target,
                weight=edge.weight * (1.0 + jaccard),
            )
        )
    return edges


def jaccard_update_sorted_adjacency(edges: list[WeightedEdge]) -> list[WeightedEdge]:
    adjacency = build_sorted_adjacency(edges)
    for index, edge in enumerate(edges):
        source_neighbors = adjacency.get(edge.source, [])
        target_neighbors = adjacency.get(edge.target, [])
        common = _sorted_intersection_size(source_neighbors, target_neighbors)
        union_size = len(source_neighbors) + len(target_neighbors) - common
        jaccard = 0.0 if union_size <= 0 else common / union_size
        edges[index] = WeightedEdge(
            source=edge.source,
            target=edge.target,
            weight=edge.weight * (1.0 + jaccard),
        )
    return edges


# 并行 worker 通过 fork(写时复制)共享 edges, 避免把整份边表 pickle 给每个进程。
_JACCARD_SHARED_EDGES: list[WeightedEdge] | None = None


def jaccard_update_by_connected_component(
    edges: list[WeightedEdge], num_workers: int = 1
) -> list[WeightedEdge]:
    node_to_cc, cc_count = connected_component_labels(edges)
    edge_indexes_by_cc: list[list[int]] = [[] for _ in range(cc_count)]
    for edge_index, edge in enumerate(edges):
        edge_indexes_by_cc[node_to_cc[edge.source]].append(edge_index)
    non_empty = [indexes for indexes in edge_indexes_by_cc if indexes]

    if num_workers <= 1 or len(non_empty) <= 1:
        for edge_indexes in non_empty:
            _apply_cc_jaccard(edges, edge_indexes)
        return edges

    return _jaccard_update_parallel(edges, non_empty, num_workers)


def _apply_cc_jaccard(edges: list[WeightedEdge], edge_indexes: list[int]) -> None:
    for edge_index, new_edge in _compute_cc_jaccard(edges, edge_indexes):
        edges[edge_index] = new_edge


def _compute_cc_jaccard(
    edges: list[WeightedEdge], edge_indexes: list[int]
) -> list[tuple[int, WeightedEdge]]:
    adjacency: dict[int, list[int]] = {}
    for edge_index in edge_indexes:
        edge = edges[edge_index]
        adjacency.setdefault(edge.source, []).append(edge.target)
        adjacency.setdefault(edge.target, []).append(edge.source)
    for neighbors in adjacency.values():
        neighbors.sort()
        _deduplicate_sorted_in_place(neighbors)

    updated: list[tuple[int, WeightedEdge]] = []
    for edge_index in edge_indexes:
        edge = edges[edge_index]
        source_neighbors = adjacency.get(edge.source, [])
        target_neighbors = adjacency.get(edge.target, [])
        common = _sorted_intersection_size(source_neighbors, target_neighbors)
        union_size = len(source_neighbors) + len(target_neighbors) - common
        jaccard = 0.0 if union_size <= 0 else common / union_size
        updated.append(
            (
                edge_index,
                WeightedEdge(
                    source=edge.source,
                    target=edge.target,
                    weight=edge.weight * (1.0 + jaccard),
                ),
            )
        )
    return updated


def _jaccard_worker(edge_indexes: list[int]) -> tuple[list[int], list[float]]:
    # 只回传 (索引, 权重), 避免 pickle 大量 WeightedEdge 对象。
    assert _JACCARD_SHARED_EDGES is not None
    updated = _compute_cc_jaccard(_JACCARD_SHARED_EDGES, edge_indexes)
    return [i for i, _ in updated], [e.weight for _, e in updated]


def _jaccard_update_parallel(
    edges: list[WeightedEdge], non_empty: list[list[int]], num_workers: int
) -> list[WeightedEdge]:
    if "fork" not in mp.get_all_start_methods():
        for edge_indexes in non_empty:
            _apply_cc_jaccard(edges, edge_indexes)
        return edges

    global _JACCARD_SHARED_EDGES
    _JACCARD_SHARED_EDGES = edges
    workers = min(num_workers, len(non_empty))
    # 大分量优先 + chunksize=1, 避免大小悬殊的任务被打包到同一 worker。
    ordered = sorted(non_empty, key=len, reverse=True)
    ctx = mp.get_context("fork")
    # 冻结 gc, 减少 fork 后 GC 遍历对象导致的写时复制内存膨胀。
    gc.collect()
    gc.freeze()
    try:
        with ctx.Pool(processes=workers) as pool:
            for indexes, weights in pool.imap_unordered(_jaccard_worker, ordered, chunksize=1):
                for edge_index, weight in zip(indexes, weights):
                    edge = edges[edge_index]
                    edges[edge_index] = WeightedEdge(
                        source=edge.source, target=edge.target, weight=weight
                    )
    finally:
        gc.unfreeze()
        _JACCARD_SHARED_EDGES = None
    return edges


def build_sorted_adjacency(edges: list[WeightedEdge]) -> dict[int, list[int]]:
    adjacency: dict[int, list[int]] = {}
    for edge in edges:
        adjacency.setdefault(edge.source, []).append(edge.target)
        adjacency.setdefault(edge.target, []).append(edge.source)
    for neighbors in adjacency.values():
        neighbors.sort()
        _deduplicate_sorted_in_place(neighbors)
    return adjacency


def _intersection_size(left: set[int], right: set[int]) -> int:
    if len(left) > len(right):
        left, right = right, left
    return sum(1 for node in left if node in right)


def _deduplicate_sorted_in_place(values: list[int]) -> None:
    if not values:
        return
    write_index = 1
    previous = values[0]
    for read_index in range(1, len(values)):
        value = values[read_index]
        if value == previous:
            continue
        values[write_index] = value
        write_index += 1
        previous = value
    del values[write_index:]


def _sorted_intersection_size(left: list[int], right: list[int]) -> int:
    left_index = 0
    right_index = 0
    common = 0
    while left_index < len(left) and right_index < len(right):
        left_value = left[left_index]
        right_value = right[right_index]
        if left_value == right_value:
            common += 1
            left_index += 1
            right_index += 1
        elif left_value < right_value:
            left_index += 1
        else:
            right_index += 1
    return common


def _add_union_find_node(node: int, parent: dict[int, int], size: dict[int, int]) -> None:
    if node not in parent:
        parent[node] = node
        size[node] = 1


def _find(node: int, parent: dict[int, int]) -> int:
    root = node
    while parent[root] != root:
        root = parent[root]
    while parent[node] != node:
        next_node = parent[node]
        parent[node] = root
        node = next_node
    return root


def _union(left: int, right: int, parent: dict[int, int], size: dict[int, int]) -> None:
    left_root = _find(left, parent)
    right_root = _find(right, parent)
    if left_root == right_root:
        return
    if size[left_root] < size[right_root]:
        left_root, right_root = right_root, left_root
    parent[right_root] = left_root
    size[left_root] += size[right_root]
