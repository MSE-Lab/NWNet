from __future__ import annotations

from pathlib import Path

from nwnet.core.io_utils import ensure_dir

from .graph_io import ProteinInfo


def extract_sequences(sequence_fasta: Path, protein_indices: set[int]) -> dict[int, str]:
    sequences: dict[int, str] = {}
    current_index: int | None = None
    chunks: list[str] = []

    with sequence_fasta.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_index is not None and current_index in protein_indices:
                    sequences[current_index] = "".join(chunks)
                current_index = _parse_index(line[1:])
                chunks = []
            else:
                chunks.append(line)

    if current_index is not None and current_index in protein_indices:
        sequences[current_index] = "".join(chunks)

    missing = sorted(protein_indices - set(sequences))
    if missing:
        raise ValueError(f"Missing sequences for protein indices: {missing[:10]}")
    return sequences


def write_indexed_fasta(path: Path, protein_indices: list[int], proteins: dict[int, ProteinInfo], sequences: dict[int, str]) -> None:
    ensure_dir(path.parent)
    with path.open("w", encoding="utf-8", newline="") as handle:
        for protein_index in protein_indices:
            protein = proteins[protein_index]
            handle.write(f">{protein.protein_index}|{protein.protein_id}\n")
            sequence = sequences[protein_index]
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")


def _parse_index(header_id: str) -> int:
    return int(header_id.split("|", 1)[0])

