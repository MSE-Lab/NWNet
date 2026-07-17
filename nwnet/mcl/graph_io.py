from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

from nwnet.core.io_utils import ensure_dir


@dataclass(frozen=True, slots=True)
class MclEdge:
    source: int
    target: int
    weight: float


@dataclass(frozen=True, slots=True)
class NetworkStats:
    node_count: int
    edge_count: int


def read_optimized_network(path: Path) -> list[MclEdge]:
    return list(iter_optimized_network(path))


def iter_optimized_network(path: Path) -> Iterator[MclEdge]:
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        weight_field = "final_weight" if "final_weight" in header else "weight"
        required = ["source_protein_index", "target_protein_index", weight_field]
        missing = [field for field in required if field not in header]
        if missing:
            raise ValueError(f"Missing fields in {path}: {', '.join(missing)}")
        index = {field: header.index(field) for field in header}
        for raw_line in handle:
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            yield MclEdge(
                source=int(fields[index["source_protein_index"]]),
                target=int(fields[index["target_protein_index"]]),
                weight=float(fields[index[weight_field]]),
            )


def read_mcl_abc(path: Path) -> list[MclEdge]:
    edges: list[MclEdge] = []
    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            if not raw_line.strip():
                continue
            source, target, weight = raw_line.rstrip("\n").split("\t")
            edges.append(MclEdge(int(source), int(target), float(weight)))
    return edges


def stream_optimized_network_to_abc(input_path: Path, output_path: Path) -> NetworkStats:
    ensure_dir(output_path.parent)
    nodes: set[int] = set()
    edge_count = 0
    with input_path.open("r", encoding="utf-8") as source, output_path.open("w", encoding="utf-8", newline="") as target:
        header = source.readline().rstrip("\n").split("\t")
        weight_field = "final_weight" if "final_weight" in header else "weight"
        required = ["source_protein_index", "target_protein_index", weight_field]
        missing = [field for field in required if field not in header]
        if missing:
            raise ValueError(f"Missing fields in {input_path}: {', '.join(missing)}")
        index = {field: header.index(field) for field in header}
        for raw_line in source:
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            source_id = int(fields[index["source_protein_index"]])
            target_id = int(fields[index["target_protein_index"]])
            weight = float(fields[index[weight_field]])
            nodes.add(source_id)
            nodes.add(target_id)
            edge_count += 1
            target.write(f"{source_id}\t{target_id}\t{weight:.6g}\n")
    return NetworkStats(node_count=len(nodes), edge_count=edge_count)


def write_mcl_abc(path: Path, edges: list[MclEdge]) -> None:
    ensure_dir(path.parent)
    edges.sort(key=lambda item: (item.source, item.target))
    with path.open("w", encoding="utf-8", newline="") as handle:
        for edge in edges:
            handle.write(f"{edge.source}\t{edge.target}\t{edge.weight:.6g}\n")


def write_clusters(path: Path, clusters: list[list[int]]) -> None:
    ensure_dir(path.parent)
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("cluster_id\tprotein_index\n")
        for cluster_id, cluster in enumerate(clusters):
            for protein_index in sorted(cluster):
                handle.write(f"{cluster_id}\t{protein_index}\n")


def read_clusters(path: Path) -> list[list[int]]:
    cluster_map: dict[int, list[int]] = {}
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        required = ["cluster_id", "protein_index"]
        missing = [field for field in required if field not in header]
        if missing:
            raise ValueError(f"Missing fields in {path}: {', '.join(missing)}")
        index = {field: header.index(field) for field in required}
        for raw_line in handle:
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            cluster_map.setdefault(int(fields[index["cluster_id"]]), []).append(int(fields[index["protein_index"]]))
    return [sorted(cluster_map[key]) for key in sorted(cluster_map)]


def nodes_from_edges(edges: list[MclEdge]) -> set[int]:
    nodes: set[int] = set()
    for edge in edges:
        nodes.add(edge.source)
        nodes.add(edge.target)
    return nodes
