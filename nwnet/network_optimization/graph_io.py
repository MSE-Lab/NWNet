from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path

from nwnet.core.io_utils import write_tsv


@dataclass(frozen=True, slots=True)
class ProteinInfo:
    protein_index: int
    protein_id: str
    genome_index: int
    genome_id: str
    local_protein_id: str


@dataclass(frozen=True, slots=True)
class WeightedEdge:
    source: int
    target: int
    weight: float

    def key(self) -> tuple[int, int]:
        return normalize_edge(self.source, self.target)


@dataclass(frozen=True, slots=True)
class EdgeRecord(WeightedEdge):
    identity: float = 0.0
    coverage: float = 0.0
    evalue: float = 1.0
    bitscore: float = 0.0


def normalize_edge(source: int, target: int) -> tuple[int, int]:
    return (source, target) if source <= target else (target, source)


def pack_directed_pair(source: int, target: int) -> int:
    return (source << 32) | target


def pack_undirected_pair(source: int, target: int) -> int:
    source, target = normalize_edge(source, target)
    return pack_directed_pair(source, target)


def read_proteins(path: Path) -> dict[int, ProteinInfo]:
    proteins: dict[int, ProteinInfo] = {}
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        required = ["protein_index", "protein_id", "genome_index", "genome_id", "local_protein_id"]
        missing = [field for field in required if field not in header]
        if missing:
            raise ValueError(f"Missing fields in {path}: {', '.join(missing)}")
        index = {field: header.index(field) for field in required}
        for raw_line in handle:
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            protein = ProteinInfo(
                protein_index=int(fields[index["protein_index"]]),
                protein_id=fields[index["protein_id"]],
                genome_index=int(fields[index["genome_index"]]),
                genome_id=fields[index["genome_id"]],
                local_protein_id=fields[index["local_protein_id"]],
            )
            proteins[protein.protein_index] = protein
    return proteins


def read_initial_network(path: Path) -> list[EdgeRecord]:
    return list(iter_initial_network(path))


def read_weighted_network(path: Path) -> list[WeightedEdge]:
    return list(iter_weighted_network(path))


def iter_initial_network(path: Path) -> Iterator[EdgeRecord]:
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        required = ["source_protein_index", "target_protein_index", "weight"]
        missing = [field for field in required if field not in header]
        if missing:
            raise ValueError(f"Missing fields in {path}: {', '.join(missing)}")
        index = {field: header.index(field) for field in header}
        for raw_line in handle:
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            yield EdgeRecord(
                source=int(fields[index["source_protein_index"]]),
                target=int(fields[index["target_protein_index"]]),
                weight=float(fields[index["weight"]]),
                identity=_optional_float(fields, index, "identity"),
                coverage=_optional_float(fields, index, "coverage"),
                evalue=_optional_float(fields, index, "evalue", default=1.0),
                bitscore=_optional_float(fields, index, "bitscore"),
            )


def iter_weighted_network(path: Path) -> Iterator[WeightedEdge]:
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
            yield WeightedEdge(
                source=int(fields[index["source_protein_index"]]),
                target=int(fields[index["target_protein_index"]]),
                weight=float(fields[index[weight_field]]),
            )


def write_weighted_network(path: Path, edges: list[WeightedEdge]) -> None:
    edges.sort(key=lambda edge: (edge.source, edge.target, -edge.weight))
    write_tsv(
        path,
        ["source_protein_index", "target_protein_index", "weight"],
        ([edge.source, edge.target, f"{edge.weight:.6g}"] for edge in edges),
    )


def write_weighted_edge_stream(path: Path, edges: Iterable[WeightedEdge]) -> int:
    path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("source_protein_index\ttarget_protein_index\tweight\n")
        for edge in edges:
            handle.write(f"{edge.source}\t{edge.target}\t{edge.weight:.6g}\n")
            count += 1
    return count


def write_optimized_network(path: Path, edges: list[WeightedEdge]) -> None:
    edges.sort(key=lambda edge: (edge.source, edge.target, -edge.weight))
    write_tsv(
        path,
        ["source_protein_index", "target_protein_index", "final_weight"],
        ([edge.source, edge.target, f"{edge.weight:.6g}"] for edge in edges),
    )


def write_edge_details(path: Path, edges: list[EdgeRecord]) -> None:
    edges.sort(key=lambda edge: (edge.source, edge.target, -edge.weight))
    write_tsv(
        path,
        ["source_protein_index", "target_protein_index", "weight", "identity", "coverage", "evalue", "bitscore"],
        (
            [
                edge.source,
                edge.target,
                f"{edge.weight:.6g}",
                f"{edge.identity:.6g}",
                f"{edge.coverage:.6g}",
                f"{edge.evalue:.6g}",
                f"{edge.bitscore:.6g}",
            ]
            for edge in edges
        ),
    )


def sorted_edges(edges: list[WeightedEdge]) -> list[WeightedEdge]:
    return sorted(edges, key=lambda edge: (edge.source, edge.target, -edge.weight))


def _optional_float(fields: list[str], index: dict[str, int], field: str, default: float = 0.0) -> float:
    if field not in index:
        return default
    value = fields[index[field]]
    if value == "":
        return default
    return float(value)
