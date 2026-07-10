from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from nwnet.core.io_utils import read_json, write_json


@dataclass(frozen=True)
class CcPairJob:
    meta_component_id: int
    left_cc_id: int
    right_cc_id: int

    @property
    def job_id(self) -> str:
        return f"cc_{self.left_cc_id}__cc_{self.right_cc_id}"


def is_job_complete(path: Path) -> bool:
    status_path = path / "status.json"
    hits_path = path / "hits.tsv"
    if not status_path.exists() or not hits_path.exists():
        return False
    try:
        status = read_json(status_path)
    except Exception:
        return False
    return status.get("status") == "done"


def write_done_status(path: Path, job: CcPairJob, align_method: str, num_hits: int) -> None:
    write_json(
        path / "status.json",
        {
            "job_id": job.job_id,
            "meta_component_id": job.meta_component_id,
            "left_cc_id": job.left_cc_id,
            "right_cc_id": job.right_cc_id,
            "align_method": align_method,
            "status": "done",
            "hits_file": "hits.tsv",
            "num_hits": num_hits,
        },
    )


def write_failed_status(path: Path, job: CcPairJob, align_method: str, error: str) -> None:
    write_json(
        path / "status.json",
        {
            "job_id": job.job_id,
            "meta_component_id": job.meta_component_id,
            "left_cc_id": job.left_cc_id,
            "right_cc_id": job.right_cc_id,
            "align_method": align_method,
            "status": "failed",
            "error": error,
        },
    )

