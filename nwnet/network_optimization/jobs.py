from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from nwnet.core.io_utils import read_json, write_json


@dataclass(frozen=True, slots=True)
class CcPairJob:
    meta_component_id: int
    left_cc_id: int
    right_cc_id: int
    left_signature: str = ""
    right_signature: str = ""

    @property
    def job_id(self) -> str:
        return f"cc_{self.left_cc_id}__cc_{self.right_cc_id}"


def is_job_complete(
    path: Path,
    job: CcPairJob | None = None,
    align_method: str | None = None,
    parameters: dict[str, object] | None = None,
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
            "meta_component_id": job.meta_component_id,
            "left_cc_id": job.left_cc_id,
            "right_cc_id": job.right_cc_id,
            "left_signature": job.left_signature,
            "right_signature": job.right_signature,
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
    job: CcPairJob,
    align_method: str,
    parameters: dict[str, object],
    num_hits: int,
) -> None:
    write_json(
        path / "status.json",
        {
            "job_id": job.job_id,
            "meta_component_id": job.meta_component_id,
            "left_cc_id": job.left_cc_id,
            "right_cc_id": job.right_cc_id,
            "left_signature": job.left_signature,
            "right_signature": job.right_signature,
            "align_method": align_method,
            "parameters": parameters,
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
