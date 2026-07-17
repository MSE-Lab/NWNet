from __future__ import annotations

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


def edge_count_for_component(edges: list[WeightedEdge], component: set[int]) -> int:
    return sum(1 for edge in edges if edge.source in component and edge.target in component)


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


def jaccard_update_by_connected_component(edges: list[WeightedEdge]) -> list[WeightedEdge]:
    node_to_cc, cc_count = connected_component_labels(edges)
    edge_indexes_by_cc: list[list[int]] = [[] for _ in range(cc_count)]
    for edge_index, edge in enumerate(edges):
        edge_indexes_by_cc[node_to_cc[edge.source]].append(edge_index)

    for edge_indexes in edge_indexes_by_cc:
        _jaccard_update_edge_indexes(edges, edge_indexes)
    return edges


def _jaccard_update_edge_indexes(edges: list[WeightedEdge], edge_indexes: list[int]) -> None:
    adjacency: dict[int, list[int]] = {}
    for edge_index in edge_indexes:
        edge = edges[edge_index]
        adjacency.setdefault(edge.source, []).append(edge.target)
        adjacency.setdefault(edge.target, []).append(edge.source)
    for neighbors in adjacency.values():
        neighbors.sort()
        _deduplicate_sorted_in_place(neighbors)

    for edge_index in edge_indexes:
        edge = edges[edge_index]
        source_neighbors = adjacency.get(edge.source, [])
        target_neighbors = adjacency.get(edge.target, [])
        common = _sorted_intersection_size(source_neighbors, target_neighbors)
        union_size = len(source_neighbors) + len(target_neighbors) - common
        jaccard = 0.0 if union_size <= 0 else common / union_size
        edges[edge_index] = WeightedEdge(
            source=edge.source,
            target=edge.target,
            weight=edge.weight * (1.0 + jaccard),
        )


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
