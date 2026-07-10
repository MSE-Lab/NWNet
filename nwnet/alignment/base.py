from __future__ import annotations

import subprocess
from abc import ABC, abstractmethod
from pathlib import Path


class BackendUnavailableError(RuntimeError):
    pass


class SearchBackend(ABC):
    name: str

    @abstractmethod
    def check_available(self) -> None:
        raise NotImplementedError

    @abstractmethod
    def search(self, query_fasta: Path, subject_fasta: Path, work_dir: Path, threads: int, evalue: float) -> Path:
        raise NotImplementedError


def run_command(command: list[str]) -> None:
    completed = subprocess.run(command, text=True, capture_output=True, check=False)
    if completed.returncode != 0:
        message = completed.stderr.strip() or completed.stdout.strip() or "external command failed"
        raise RuntimeError(f"{' '.join(command)}\n{message}")

