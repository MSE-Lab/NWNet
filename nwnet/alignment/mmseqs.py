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


class MmseqsBackend(SearchBackend):
    name = "mmseqs2"

    def __init__(self, max_target_seqs: int = DEFAULT_MAX_TARGET_SEQS) -> None:
        if max_target_seqs < 1:
            raise ValueError(f"max_target_seqs must be at least 1; got {max_target_seqs}")
        self.max_target_seqs = max_target_seqs

    def check_available(self) -> None:
        if shutil.which("mmseqs") is None:
            raise BackendUnavailableError("MMseqs2 executable 'mmseqs' not found in PATH.")

    def search(self, query_fasta: Path, subject_fasta: Path, work_dir: Path, threads: int, evalue: float) -> Path:
        ensure_dir(work_dir)
        tmp_dir = work_dir / "tmp"
        query_db = work_dir / "query_db"
        subject_db = work_dir / "subject_db"
        result_db = work_dir / "result_db"
        raw_hits = work_dir / "raw_hits.tsv"
        run_command(["mmseqs", "createdb", str(query_fasta), str(query_db)])
        run_command(["mmseqs", "createdb", str(subject_fasta), str(subject_db)])
        run_command(
            [
                "mmseqs",
                "search",
                str(query_db),
                str(subject_db),
                str(result_db),
                str(tmp_dir),
                "--threads",
                str(threads),
                "-e",
                str(evalue),
                "--max-seqs",
                str(self.max_target_seqs),
            ]
        )
        run_command(
            [
                "mmseqs",
                "convertalis",
                str(query_db),
                str(subject_db),
                str(result_db),
                str(raw_hits),
                "--format-output",
                "query,target,pident,alnlen,qlen,tlen,evalue,bits",
            ]
        )
        return raw_hits

