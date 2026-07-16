from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True, slots=True)
class GenomeInfo:
    genome_index: int
    genome_id: str
    fasta_path: str


@dataclass(frozen=True, slots=True)
class ProteinInfo:
    protein_index: int
    protein_id: str
    genome_index: int
    genome_id: str
    local_protein_id: str


def read_genomes(path: Path) -> list[GenomeInfo]:
    genomes: list[GenomeInfo] = []
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        required = ["genome_index", "genome_id", "fasta_path"]
        missing = [field for field in required if field not in header]
        if missing:
            raise ValueError(f"Missing fields in {path}: {', '.join(missing)}")
        index = {field: header.index(field) for field in required}
        for raw_line in handle:
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            genomes.append(
                GenomeInfo(
                    genome_index=int(fields[index["genome_index"]]),
                    genome_id=fields[index["genome_id"]],
                    fasta_path=fields[index["fasta_path"]],
                )
            )
    return sorted(genomes, key=lambda genome: genome.genome_index)


def read_proteins(path: Path) -> dict[int, ProteinInfo]:
    proteins: dict[int, ProteinInfo] = {}
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        required = ["protein_index", "protein_id", "genome_index", "genome_id", "local_protein_id"]
        missing = [field for field in required if field not in header]
        if missing:
            raise ValueError(f"Missing fields in {path}: {', '.join(missing)}")
        index = {field: header.index(field) for field in required}
        seen_ids: set[str] = set()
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
            if protein.protein_id in seen_ids:
                raise ValueError(f"Duplicate protein_id in {path}: {protein.protein_id}")
            seen_ids.add(protein.protein_id)
            proteins[protein.protein_index] = protein
    return proteins


def read_cluster_members(path: Path) -> dict[int, list[int]]:
    clusters: dict[int, list[int]] = {}
    assigned: dict[int, int] = {}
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
            cluster_id = int(fields[index["cluster_id"]])
            protein_index = int(fields[index["protein_index"]])
            if protein_index in assigned:
                raise ValueError(
                    f"protein_index {protein_index} appears in multiple clusters: {assigned[protein_index]} and {cluster_id}"
                )
            assigned[protein_index] = cluster_id
            clusters.setdefault(cluster_id, []).append(protein_index)
    return {cluster_id: sorted(members) for cluster_id, members in clusters.items()}
