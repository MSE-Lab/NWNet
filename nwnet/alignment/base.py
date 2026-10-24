from __future__ import annotations

import hashlib
import subprocess
from abc import ABC, abstractmethod
from pathlib import Path

from nwnet.core.io_utils import read_json, write_json


# Upper bound on the number of subject hits reported per query. 500 is large enough
# for the genome counts NWNet targets, but datasets with thousands of genomes may need
# a higher value so that true orthologs are not truncated away.
DEFAULT_MAX_TARGET_SEQS = 500


class BackendUnavailableError(RuntimeError):
    pass


def subject_signature(subject_fasta: Path) -> str:
    """Content hash of a subject FASTA, used to decide whether a cached database is stale.

    Hashing costs microseconds per megabyte and is immune to the timestamp granularity and
    file-copy pitfalls that an mtime comparison has, while building a database costs orders
    of magnitude more anyway.
    """
    digest = hashlib.sha256()
    with subject_fasta.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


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

    def database_status_path(self, db_prefix: Path) -> Path:
        """Sidecar recording which subject a database was built from."""
        return db_prefix.with_suffix(".status.json")

    def is_database_current(self, db_prefix: Path, signature: str) -> bool:
        """Whether a cached database exists and was built from the given subject."""
        if not self.database_path(db_prefix).exists():
            return False
        try:
            status = read_json(self.database_status_path(db_prefix))
        except (OSError, ValueError):
            return False
        return status.get("status") == "done" and status.get("signature") == signature

    def ensure_database(
        self,
        subject_fasta: Path,
        db_prefix: Path,
        signature: str | None = None,
        force: bool = False,
    ) -> None:
        """Build the database unless a sidecar proves the cached one matches the subject.

        This is the single place where "can this database be reused?" is decided, so that
        every stage shares one semantics instead of mixing mtime checks with sidecars.
        """
        resolved = subject_signature(subject_fasta) if signature is None else signature
        if not force and self.is_database_current(db_prefix, resolved):
            return
        status_path = self.database_status_path(db_prefix)
        status_path.unlink(missing_ok=True)
        self.database_path(db_prefix).unlink(missing_ok=True)
        self.make_database(subject_fasta, db_prefix)
        write_json(status_path, {"signature": resolved, "status": "done"})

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

