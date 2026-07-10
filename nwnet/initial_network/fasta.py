from __future__ import annotations

from pathlib import Path
from typing import Iterable

from nwnet.core.models import GenomeRecord, ProteinRecord

FASTA_EXTENSIONS = {".faa", ".fa", ".fasta"}


class FastaFormatError(ValueError):
    pass


def discover_fasta_files(input_dir: Path) -> list[Path]:
    if not input_dir.exists() or not input_dir.is_dir():
        raise FileNotFoundError(f"Input FASTA directory does not exist: {input_dir}")
    fasta_files = [
        path
        for path in input_dir.iterdir()
        if path.is_file() and path.suffix.lower() in FASTA_EXTENSIONS
    ]
    fasta_files.sort(key=lambda path: path.name)
    if len(fasta_files) < 2:
        raise ValueError("At least two genome FASTA files are required.")
    return fasta_files


def parse_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    current_id: str | None = None
    chunks: list[str] = []

    with path.open("r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    records.append((current_id, "".join(chunks)))
                current_id = line[1:].split()[0]
                if not current_id:
                    raise FastaFormatError(f"Empty FASTA header in {path} line {line_number}")
                chunks = []
            else:
                if current_id is None:
                    raise FastaFormatError(f"Sequence before first header in {path} line {line_number}")
                chunks.append(line)

    if current_id is not None:
        records.append((current_id, "".join(chunks)))
    if not records:
        raise FastaFormatError(f"No FASTA records found in {path}")
    return records


def split_protein_id(protein_id: str) -> tuple[str, str]:
    if "|" not in protein_id:
        raise FastaFormatError(
            f"Protein ID '{protein_id}' must use 'genome_id|local_protein_id'."
        )
    genome_id, local_protein_id = protein_id.split("|", 1)
    if not genome_id or not local_protein_id:
        raise FastaFormatError(
            f"Protein ID '{protein_id}' must include both genome and local protein IDs."
        )
    return genome_id, local_protein_id


def build_records(fasta_files: Iterable[Path]) -> tuple[list[GenomeRecord], list[ProteinRecord]]:
    genomes: list[GenomeRecord] = []
    proteins: list[ProteinRecord] = []
    seen_proteins: set[str] = set()

    for genome_index, fasta_path in enumerate(fasta_files):
        fasta_records = parse_fasta(fasta_path)
        first_genome_id, _ = split_protein_id(fasta_records[0][0])
        genomes.append(GenomeRecord(genome_index, first_genome_id, fasta_path))

        for protein_id, sequence in fasta_records:
            genome_id, local_protein_id = split_protein_id(protein_id)
            if genome_id != first_genome_id:
                raise FastaFormatError(
                    f"Genome ID mismatch in {fasta_path}: expected {first_genome_id}, got {genome_id}."
                )
            if protein_id in seen_proteins:
                raise FastaFormatError(f"Duplicate protein ID found: {protein_id}")
            seen_proteins.add(protein_id)
            proteins.append(
                ProteinRecord(
                    protein_index=len(proteins),
                    protein_id=protein_id,
                    genome_index=genome_index,
                    genome_id=genome_id,
                    local_protein_id=local_protein_id,
                    sequence=sequence,
                )
            )

    return genomes, proteins
