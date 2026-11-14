from __future__ import annotations

from pathlib import Path

from nwnet.core.io_utils import ensure_dir, write_tsv
from nwnet.core.models import GenomeRecord, ProteinRecord


def write_mappings(output_dir: Path, genomes: list[GenomeRecord], proteins: list[ProteinRecord]) -> list[GenomeRecord]:
    mapping_dir = output_dir / "mappings"
    ensure_dir(mapping_dir)
    normalized_genomes = write_normalized_genome_fastas(mapping_dir / "genome_fastas", genomes, proteins)
    write_tsv(
        mapping_dir / "genomes.tsv",
        ["genome_index", "genome_id", "fasta_path"],
        (
            [genome.genome_index, genome.genome_id, genome.fasta_path.as_posix()]
            for genome in normalized_genomes
        ),
    )
    write_tsv(
        mapping_dir / "proteins.tsv",
        ["protein_index", "protein_id", "genome_index", "genome_id", "local_protein_id"],
        (
            [
                protein.protein_index,
                protein.protein_id,
                protein.genome_index,
                protein.genome_id,
                protein.local_protein_id,
            ]
            for protein in proteins
        ),
    )
    write_tsv(
        mapping_dir / "genome_map.tsv",
        ["protein_id", "genome_id"],
        ([protein.protein_id, protein.genome_id] for protein in proteins),
    )
    with (mapping_dir / "protein_sequences.faa").open("w", encoding="utf-8", newline="") as handle:
        for protein in proteins:
            handle.write(f">{protein.protein_index}|{protein.protein_id}\n")
            handle.write(_wrap_sequence(protein.sequence))
    return normalized_genomes


def write_normalized_genome_fastas(
    fasta_dir: Path,
    genomes: list[GenomeRecord],
    proteins: list[ProteinRecord],
) -> list[GenomeRecord]:
    ensure_dir(fasta_dir)
    proteins_by_genome: dict[int, list[ProteinRecord]] = {genome.genome_index: [] for genome in genomes}
    for protein in proteins:
        proteins_by_genome[protein.genome_index].append(protein)

    normalized_genomes: list[GenomeRecord] = []
    for genome in genomes:
        path = fasta_dir / f"{genome.genome_index}.faa"
        with path.open("w", encoding="utf-8", newline="") as handle:
            for protein in proteins_by_genome[genome.genome_index]:
                handle.write(f">{protein.protein_id}\n")
                handle.write(_wrap_sequence(protein.sequence))
        normalized_genomes.append(GenomeRecord(genome.genome_index, genome.genome_id, path))
    return normalized_genomes


def protein_lookup(proteins: list[ProteinRecord]) -> dict[str, ProteinRecord]:
    return {protein.protein_id: protein for protein in proteins}


def _wrap_sequence(sequence: str, width: int = 80) -> str:
    return "".join(sequence[start : start + width] + "\n" for start in range(0, len(sequence), width))
