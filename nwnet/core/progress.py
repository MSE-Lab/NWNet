from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

_LOG_FILE: Path | None = None
_ACTIVE_PROGRESS = False


def configure_log_file(path: Path) -> None:
    global _LOG_FILE
    path.parent.mkdir(parents=True, exist_ok=True)
    _LOG_FILE = path
    with _LOG_FILE.open("a", encoding="utf-8") as handle:
        handle.write(f"\n[{timestamp()}] --- log started ---\n")


def timestamp() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def format_elapsed(seconds: float) -> str:
    seconds = max(0.0, seconds)
    hours, remainder = divmod(int(seconds), 3600)
    minutes, whole_seconds = divmod(remainder, 60)
    milliseconds = int((seconds - int(seconds)) * 1000)
    if hours:
        return f"{hours}h {minutes}m {whole_seconds}.{milliseconds:03d}s"
    if minutes:
        return f"{minutes}m {whole_seconds}.{milliseconds:03d}s"
    return f"{whole_seconds}.{milliseconds:03d}s"


def log(message: str) -> None:
    _finish_active_progress()
    _emit(_format_line(message))


def stage(message: str) -> None:
    _finish_active_progress()
    _emit(_format_line(f"=== {message} ==="))


def progress_bar(label: str, completed: int, total: int, width: int = 30) -> None:
    if total <= 0:
        return
    global _ACTIVE_PROGRESS
    completed = min(completed, total)
    filled = round(width * completed / total)
    bar = "#" * filled + "-" * (width - filled)
    percent = 100 * completed / total
    line = _format_line(f"{label}: [{bar}] {completed}/{total} ({percent:5.1f}%)")

    wrote_log = False
    if sys.stdout.isatty():
        print(f"\r{line}", end="" if completed < total else "\n", flush=True)
        _ACTIVE_PROGRESS = completed < total
    elif _should_log_progress(completed, total):
        _emit(line)
        wrote_log = True

    if not wrote_log and _LOG_FILE is not None and _should_log_progress(completed, total):
        _write_log(line)


def _should_log_progress(completed: int, total: int) -> bool:
    if total <= 0:
        return False
    if completed == 1:
        return True
    if completed == total:
        return True
    interval = max(1, (total + 9) // 10)
    return completed % interval == 0


def _emit(line: str) -> None:
    print(line, flush=True)
    _write_log(line)


def _format_line(message: str) -> str:
    return f"[{timestamp()}] {message}"


def _write_log(line: str) -> None:
    global _LOG_FILE
    if _LOG_FILE is None:
        return
    if not _LOG_FILE.parent.exists():
        _LOG_FILE = None
        return
    with _LOG_FILE.open("a", encoding="utf-8") as handle:
        handle.write(f"{line}\n")


def _finish_active_progress() -> None:
    global _ACTIVE_PROGRESS
    if _ACTIVE_PROGRESS and sys.stdout.isatty():
        print()
    _ACTIVE_PROGRESS = False
