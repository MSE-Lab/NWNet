from __future__ import annotations

from pathlib import Path
from typing import Iterable

from nwnet.core.progress import log
from nwnet.core.models import GenomeRecord, ProteinRecord

FASTA_EXTENSIONS = {".faa", ".fa", ".fasta"}
UNIPROT_DATABASE_PREFIXES = {"sp", "tr"}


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


def infer_genome_and_protein_ids(fasta_path: Path, raw_ids: list[str]) -> tuple[str, list[tuple[str, str]]]:
    split_ids = [_split_optional(raw_id) for raw_id in raw_ids]
    prefixes = {prefix for prefix, _local in split_ids if prefix}
    use_header_genome = (
        len(prefixes) == 1
        and next(iter(prefixes)) not in UNIPROT_DATABASE_PREFIXES
    )
    if use_header_genome:
        genome_id = next(iter(prefixes))
        return genome_id, [(raw_id, local_id) for raw_id, (_prefix, local_id) in zip(raw_ids, split_ids)]

    genome_id = fasta_path.stem
    return genome_id, [_normalize_accession_id(genome_id, raw_id) for raw_id in raw_ids]


def build_records(
    fasta_files: Iterable[Path],
    keep_original_ids: bool = False,
) -> tuple[list[GenomeRecord], list[ProteinRecord]]:
    fasta_files = list(fasta_files)
    genomes: list[GenomeRecord] = []
    proteins: list[ProteinRecord] = []
    seen_proteins: set[str] = set()

    parsed = [parse_fasta(path) for path in fasta_files]
    inferred = [
        infer_genome_and_protein_ids(path, [pid for pid, _seq in records])
        for path, records in zip(fasta_files, parsed)
    ]
    if keep_original_ids:
        keep_original_ids = _original_ids_are_unique(parsed, inferred)
        if not keep_original_ids:
            log("Original sequence IDs are not globally unique; falling back to '<genome>|<id>' IDs")

    for genome_index, (fasta_path, fasta_records, (genome_id, normalized_ids)) in enumerate(
        zip(fasta_files, parsed, inferred)
    ):
        if keep_original_ids:
            normalized_ids = [
                (raw_id, local_id) if new_id == f"{genome_id}|{raw_id}" else (new_id, local_id)
                for (raw_id, _seq), (new_id, local_id) in zip(fasta_records, normalized_ids)
            ]
        genomes.append(GenomeRecord(genome_index, genome_id, fasta_path))

        for (protein_id, sequence), (normalized_protein_id, local_protein_id) in zip(fasta_records, normalized_ids):
            protein_id = normalized_protein_id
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


def _original_ids_are_unique(parsed, inferred) -> bool:
    seen: set[str] = set()
    for records in parsed:
        for raw_id, _sequence in records:
            if raw_id in seen:
                return False
            seen.add(raw_id)
    return True


def _split_optional(protein_id: str) -> tuple[str | None, str]:
    if "|" not in protein_id:
        return None, protein_id
    prefix, local_protein_id = protein_id.split("|", 1)
    if not prefix or not local_protein_id:
        raise FastaFormatError(
            f"Protein ID '{protein_id}' must not contain empty fields around '|'."
        )
    return prefix, local_protein_id


def _normalize_accession_id(genome_id: str, raw_id: str) -> tuple[str, str]:
    fields = raw_id.split("|")
    if len(fields) >= 3 and fields[0] in UNIPROT_DATABASE_PREFIXES and fields[1]:
        accession = fields[1]
        return accession, accession
    return f"{genome_id}|{raw_id}", raw_id
