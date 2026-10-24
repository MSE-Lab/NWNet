from __future__ import annotations

import subprocess
from abc import ABC, abstractmethod
from pathlib import Path


# Upper bound on the number of subject hits reported per query. 500 is large enough
# for the genome counts NWNet targets, but datasets with thousands of genomes may need
# a higher value so that true orthologs are not truncated away.
DEFAULT_MAX_TARGET_SEQS = 500


class BackendUnavailableError(RuntimeError):
    pass


class SearchBackend(ABC):
    name: str
    # Whether the backend can build a subject database once and reuse it across jobs.
    # Callers dispatch on this flag instead of on the backend name, so that a new backend
    # only has to set it to True and implement the three optional methods below.
    supports_prebuilt_databases: bool = False

    @abstractmethod
    def check_available(self) -> None:
        raise NotImplementedError

    @abstractmethod
    def search(self, query_fasta: Path, subject_fasta: Path, work_dir: Path, threads: int, evalue: float) -> Path:
        raise NotImplementedError

    def make_database(self, subject_fasta: Path, db_prefix: Path) -> None:
        """Build a reusable subject database. Only called when supports_prebuilt_databases is True."""
        raise NotImplementedError(f"{self.name} does not support prebuilt databases.")

    def database_path(self, db_prefix: Path) -> Path:
        """File whose presence proves make_database() produced a usable database."""
        raise NotImplementedError(f"{self.name} does not support prebuilt databases.")

    def search_database(
        self,
        query_fasta: Path,
        db_prefix: Path,
        raw_hits: Path,
        threads: int,
        evalue: float,
    ) -> Path:
        """Search against a database built by make_database()."""
        raise NotImplementedError(f"{self.name} does not support prebuilt databases.")

    def search_prebuilt(
        self,
        query_fasta: Path,
        subject_fasta: Path,
        db_prefix: Path,
        raw_hits: Path,
        threads: int,
        evalue: float,
    ) -> Path:
        """Build the database if it is missing or stale, then search against it."""
        raise NotImplementedError(f"{self.name} does not support prebuilt databases.")


def run_command(command: list[str]) -> None:
    completed = subprocess.run(command, text=True, capture_output=True, check=False)
    if completed.returncode != 0:
        message = completed.stderr.strip() or completed.stdout.strip() or "external command failed"
        raise RuntimeError(f"{' '.join(command)}\n{message}")

