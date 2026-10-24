from __future__ import annotations

import shutil
from pathlib import Path

from nwnet.alignment.base import (
    DEFAULT_MAX_TARGET_SEQS,
    BackendUnavailableError,
    SearchBackend,
    run_command,
)
from nwnet.core.io_utils import ensure_dir


class BlastpBackend(SearchBackend):
    name = "blastp"

    def __init__(self, max_target_seqs: int = DEFAULT_MAX_TARGET_SEQS) -> None:
        if max_target_seqs < 1:
            raise ValueError(f"max_target_seqs must be at least 1; got {max_target_seqs}")
        self.max_target_seqs = max_target_seqs

    def check_available(self) -> None:
        if shutil.which("blastp") is None or shutil.which("makeblastdb") is None:
            raise BackendUnavailableError("blastp or makeblastdb executable not found in PATH.")

    def search(self, query_fasta: Path, subject_fasta: Path, work_dir: Path, threads: int, evalue: float) -> Path:
        ensure_dir(work_dir)
        db_prefix = work_dir / "subject_blastdb"
        raw_hits = work_dir / "raw_hits.tsv"
        run_command(["makeblastdb", "-in", str(subject_fasta), "-dbtype", "prot", "-out", str(db_prefix)])
        run_command(
            [
                "blastp",
                "-query",
                str(query_fasta),
                "-db",
                str(db_prefix),
                "-num_threads",
                str(threads),
                "-evalue",
                str(evalue),
                "-max_target_seqs",
                str(self.max_target_seqs),
                "-max_hsps",
                "1",
                "-outfmt",
                "6 qseqid sseqid pident length qlen slen evalue bitscore",
                "-out",
                str(raw_hits),
            ]
        )
        return raw_hits

