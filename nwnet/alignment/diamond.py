from __future__ import annotations

import shutil
from pathlib import Path

from nwnet.alignment.base import BackendUnavailableError, SearchBackend, run_command
from nwnet.core.io_utils import ensure_dir


SENSITIVITY_FLAGS: dict[str, str | None] = {
    "fast": None,
    "mid-sensitive": "--mid-sensitive",
    "sensitive": "--sensitive",
    "more-sensitive": "--more-sensitive",
}


class DiamondBackend(SearchBackend):
    name = "diamond"

    def __init__(self, diamond_mode: str = "more-sensitive") -> None:
        if diamond_mode not in SENSITIVITY_FLAGS:
            raise ValueError(f"Unsupported diamond_mode: {diamond_mode}")
        self.diamond_mode = diamond_mode

    def check_available(self) -> None:
        if shutil.which("diamond") is None:
            raise BackendUnavailableError("DIAMOND executable not found in PATH.")

    def search(self, query_fasta: Path, subject_fasta: Path, work_dir: Path, threads: int, evalue: float) -> Path:
        ensure_dir(work_dir)
        db_prefix = work_dir / "subject"
        raw_hits = work_dir / "raw_hits.tsv"
        return self.search_prebuilt(query_fasta, subject_fasta, db_prefix, raw_hits, threads, evalue)

    def search_prebuilt(
        self,
        query_fasta: Path,
        subject_fasta: Path,
        db_prefix: Path,
        raw_hits: Path,
        threads: int,
        evalue: float,
    ) -> Path:
        self.make_database(subject_fasta, db_prefix)
        try:
            return self.search_database(query_fasta, db_prefix, raw_hits, threads, evalue)
        except RuntimeError as exc:
            if not _is_invalid_database_error(str(exc)):
                raise
            db_path = db_prefix.with_suffix(".dmnd")
            if db_path.exists():
                db_path.unlink()
            self.make_database(subject_fasta, db_prefix)
            return self.search_database(query_fasta, db_prefix, raw_hits, threads, evalue)

    def make_database(self, subject_fasta: Path, db_prefix: Path) -> None:
        ensure_dir(db_prefix.parent)
        db_path = db_prefix.with_suffix(".dmnd")
        if db_path.exists() and db_path.stat().st_mtime >= subject_fasta.stat().st_mtime:
            return
        if db_path.exists():
            db_path.unlink()
        run_command(["diamond", "makedb", "--in", str(subject_fasta), "--db", str(db_prefix)])

    def search_database(self, query_fasta: Path, db_prefix: Path, raw_hits: Path, threads: int, evalue: float) -> Path:
        ensure_dir(raw_hits.parent)
        command = ["diamond", "blastp", "--max-target-seqs", "500"]
        flag = SENSITIVITY_FLAGS[self.diamond_mode]
        if flag is not None:
            command.append(flag)
        command += [
            "--query",
            str(query_fasta),
            "--db",
            str(db_prefix),
            "--threads",
            str(threads),
            "--evalue",
            str(evalue),
            "--out",
            str(raw_hits),
            "--outfmt",
            "6",
            "qseqid",
            "sseqid",
            "pident",
            "length",
            "qlen",
            "slen",
            "evalue",
            "bitscore",
        ]
        run_command(command)
        return raw_hits


def _is_invalid_database_error(message: str) -> bool:
    normalized = message.lower()
    return "not a diamond database" in normalized or "database file is not a diamond database" in normalized
