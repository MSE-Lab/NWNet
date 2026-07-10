from __future__ import annotations

from pathlib import Path

from nwnet.core.io_utils import read_json, write_json


def is_job_complete(path: Path) -> bool:
    status_path = path / "status.json"
    clusters_path = path / "clusters.tsv"
    if not status_path.exists() or not clusters_path.exists():
        return False
    try:
        status = read_json(status_path)
    except Exception:
        return False
    return status.get("status") == "done"


def write_done_status(path: Path, cc_id: int, inflation: float, mcl_action: str, cluster_count: int) -> None:
    write_json(
        path / "status.json",
        {
            "cc_id": cc_id,
            "inflation": inflation,
            "mcl_action": mcl_action,
            "status": "done",
            "clusters_file": "clusters.tsv",
            "cluster_count": cluster_count,
        },
    )


def write_failed_status(path: Path, cc_id: int, inflation: float, mcl_action: str, error: str) -> None:
    write_json(
        path / "status.json",
        {
            "cc_id": cc_id,
            "inflation": inflation,
            "mcl_action": mcl_action,
            "status": "failed",
            "error": error,
        },
    )

