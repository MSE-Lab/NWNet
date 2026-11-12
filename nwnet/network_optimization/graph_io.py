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
        src_i = index["source_protein_index"]
        dst_i = index["target_protein_index"]
        w_i = index["weight"]
        id_i = index.get("identity")
        cov_i = index.get("coverage")
        ev_i = index.get("evalue")
        bit_i = index.get("bitscore")
        for raw_line in handle:
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            yield EdgeRecord(
                int(fields[src_i]),
                int(fields[dst_i]),
                float(fields[w_i]),
                _field_float(fields, id_i, 0.0),
                _field_float(fields, cov_i, 0.0),
                _field_float(fields, ev_i, 1.0),
                _field_float(fields, bit_i, 0.0),
            )


def iter_weighted_network(path: Path) -> Iterator[WeightedEdge]:
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        weight_field = "final_weight" if "final_weight" in header else "weight"
        required = ["source_protein_index", "target_protein_index", weight_field]
        missing = [field for field in required if field not in header]
        if missing:
            raise ValueError(f"Missing fields in {path}: {', '.join(missing)}")
        src_i = header.index("source_protein_index")
        dst_i = header.index("target_protein_index")
        w_i = header.index(weight_field)
        for raw_line in handle:
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            yield WeightedEdge(int(fields[src_i]), int(fields[dst_i]), float(fields[w_i]))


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


def _optional_float(fields: list[str], index: dict[str, int], field: str, default: float = 0.0) -> float:
    if field not in index:
        return default
    value = fields[index[field]]
    if value == "":
        return default
    return float(value)


def _field_float(fields: list[str], position: int | None, default: float) -> float:
    if position is None:
        return default
    value = fields[position]
    if value == "":
        return default
    return float(value)
