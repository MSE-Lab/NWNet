from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from nwnet.core.io_utils import read_json, write_json
from nwnet.core.models import GenomeRecord


@dataclass(frozen=True, slots=True)
class ComparisonJob:
    source: GenomeRecord
    target: GenomeRecord

    @property
    def job_id(self) -> str:
        return f"{self.source.genome_index}__{self.target.genome_index}"


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def job_dir(base_dir: Path, job: ComparisonJob) -> Path:
    return base_dir / job.job_id


def is_job_complete(
    path: Path,
    job: ComparisonJob | None = None,
    align_method: str | None = None,
    parameters: dict[str, Any] | None = None,
) -> bool:
    status_path = path / "status.json"
    hits_path = path / "hits.tsv"
    if not status_path.exists() or not hits_path.exists():
        return False
    try:
        status = read_json(status_path)
    except Exception:
        return False
    if status.get("status") != "done":
        return False
    if job is not None:
        expected = {
            "job_id": job.job_id,
            "query_genome_index": job.source.genome_index,
            "subject_genome_index": job.target.genome_index,
            "query_genome_id": job.source.genome_id,
            "subject_genome_id": job.target.genome_id,
        }
        for field, value in expected.items():
            if status.get(field) != value:
                return False
    if align_method is not None and status.get("align_method") != align_method:
        return False
    if parameters is not None and status.get("parameters") != parameters:
        return False
    return True


def write_done_status(
    path: Path,
    job: ComparisonJob,
    align_method: str,
    parameters: dict[str, Any],
    started_at: str,
    num_hits: int,
) -> None:
    write_json(
        path / "status.json",
        {
            "job_id": job.job_id,
            "query_genome_index": job.source.genome_index,
            "subject_genome_index": job.target.genome_index,
            "query_genome_id": job.source.genome_id,
            "subject_genome_id": job.target.genome_id,
            "align_method": align_method,
            "status": "done",
            "started_at": started_at,
            "finished_at": utc_now(),
            "exit_code": 0,
            "hits_file": "hits.tsv",
            "num_hits": num_hits,
            "parameters": parameters,
        },
    )


def write_failed_status(
    path: Path,
    job: ComparisonJob,
    align_method: str,
    parameters: dict[str, Any],
    started_at: str,
    error: str,
) -> None:
    write_json(
        path / "status.json",
        {
            "job_id": job.job_id,
            "query_genome_index": job.source.genome_index,
            "subject_genome_index": job.target.genome_index,
            "query_genome_id": job.source.genome_id,
            "subject_genome_id": job.target.genome_id,
            "align_method": align_method,
            "status": "failed",
            "started_at": started_at,
            "finished_at": utc_now(),
            "exit_code": 1,
            "error": error,
            "parameters": parameters,
        },
    )
