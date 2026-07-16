from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

from .graph_io import MclEdge, write_mcl_abc


class MclUnavailableError(RuntimeError):
    pass


def check_mcl_available(executable: str) -> None:
    if shutil.which(executable) is None and not Path(executable).exists():
        raise MclUnavailableError(f"MCL executable not found: {executable}")


def run_mcl(edges: list[MclEdge], work_dir: Path, executable: str, inflation: float, threads: int = 1) -> list[list[int]]:
    work_dir.mkdir(parents=True, exist_ok=True)
    input_path = work_dir / "input_network.tsv"
    write_mcl_abc(input_path, edges)
    return run_mcl_from_abc(input_path, work_dir, executable, inflation, threads=threads)


def run_mcl_from_abc(input_path: Path, work_dir: Path, executable: str, inflation: float, threads: int = 1) -> list[list[int]]:
    work_dir.mkdir(parents=True, exist_ok=True)
    raw_output_path = work_dir / "mcl_output.txt"
    mcl_threads = max(1, threads)
    command = [
        executable,
        str(input_path),
        "--abc",
        "-I",
        str(inflation),
        "-te",
        str(mcl_threads),
        "-o",
        str(raw_output_path),
    ]
    completed = subprocess.run(command, text=True, capture_output=True, check=False)
    if completed.returncode != 0:
        message = completed.stderr.strip() or completed.stdout.strip() or "mcl command failed"
        raise RuntimeError(f"{' '.join(command)}\n{message}")
    return parse_mcl_output(raw_output_path)


def parse_mcl_output(path: Path) -> list[list[int]]:
    clusters: list[list[int]] = []
    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            clusters.append(sorted(int(token) for token in line.split()))
    clusters.sort(key=lambda cluster: (-len(cluster), cluster[0] if cluster else -1))
    return clusters
