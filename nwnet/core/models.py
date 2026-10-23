from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True, slots=True)
class GenomeRecord:
    genome_index: int
    genome_id: str
    fasta_path: Path


@dataclass(frozen=True, slots=True)
class ProteinRecord:
    protein_index: int
    protein_id: str
    genome_index: int
    genome_id: str
    local_protein_id: str
    sequence: str


@dataclass(frozen=True, slots=True)
class AlignmentHit:
    query_protein_index: int
    subject_protein_index: int
    query_genome_index: int
    subject_genome_index: int
    identity: float
    coverage: float
    evalue: float
    bitscore: float
    weight: float
    query_length: float = 0.0
    subject_length: float = 0.0


@dataclass(frozen=True, slots=True)
class ThreadLayout:
    parallel_jobs: int
    threads_per_job: int
    used_threads: int
