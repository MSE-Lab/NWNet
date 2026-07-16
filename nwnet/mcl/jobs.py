from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from nwnet.core.io_utils import read_json, write_json


@dataclass(frozen=True, slots=True)
class AdaptiveMclJob:
    cc_id: int
    node_signature: str
    edge_signature: str
    parameters: dict[str, Any]


def is_job_complete(path: Path, job: AdaptiveMclJob | None = None) -> bool:
    status_path = path / "status.json"
    clusters_path = path / "clusters.tsv"
    if not status_path.exists() or not clusters_path.exists():
        return False
    try:
        status = read_json(status_path)
    except Exception:
        return False
    if status.get("status") != "done":
        return False
    if job is not None:
        expected = {
            "cc_id": job.cc_id,
            "node_signature": job.node_signature,
            "edge_signature": job.edge_signature,
            "parameters": job.parameters,
        }
        for field, value in expected.items():
            if status.get(field) != value:
                return False
    return True


def write_done_status(path: Path, job: AdaptiveMclJob, cluster_count: int) -> None:
    write_json(
        path / "status.json",
        {
            "cc_id": job.cc_id,
            "node_signature": job.node_signature,
            "edge_signature": job.edge_signature,
            "parameters": job.parameters,
            "inflation": job.parameters["inflation"],
            "mcl_action": job.parameters["mcl_action"],
            "status": "done",
            "clusters_file": "clusters.tsv",
            "cluster_count": cluster_count,
        },
    )


def write_failed_status(path: Path, job: AdaptiveMclJob, error: str) -> None:
    write_json(
        path / "status.json",
        {
            "cc_id": job.cc_id,
            "node_signature": job.node_signature,
            "edge_signature": job.edge_signature,
            "parameters": job.parameters,
            "inflation": job.parameters["inflation"],
            "mcl_action": job.parameters["mcl_action"],
            "status": "failed",
            "error": error,
        },
    )

