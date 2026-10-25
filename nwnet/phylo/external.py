from __future__ import annotations

import shutil
import subprocess
from pathlib import Path


class ExternalToolError(RuntimeError):
    """Raised when an external tool (mafft/trimal/FastTree) is missing or fails."""


def find_executable(name: str, override: str | Path | None = None) -> str:
    """Resolve the path to an external tool executable.

    If `override` is provided, it is used as-is (either a bare command name to
    look up on PATH, or a full/relative path to the binary). Otherwise, `name`
    is looked up on PATH. Raises ExternalToolError with a clear message if the
    executable cannot be found.
    """
    candidate = str(override) if override else name
    resolved = shutil.which(candidate)
    if resolved is None:
        # Allow explicit paths that shutil.which may not resolve (e.g., relative paths).
        candidate_path = Path(candidate)
        if candidate_path.is_file():
            return str(candidate_path)
        raise ExternalToolError(
            f"Could not find required external tool '{candidate}' on PATH. "
            f"Please install it and ensure it is on PATH, or pass an explicit path "
            f"(e.g. --{name}-bin /path/to/{name})."
        )
    return resolved


def run_command(
    cmd: list[str],
    stdin_path: Path | None = None,
    stdout_path: Path | None = None,
    cwd: Path | None = None,
) -> subprocess.CompletedProcess:
    """Run an external command, optionally redirecting stdin/stdout to files.

    Raises ExternalToolError (including captured stderr) on non-zero exit.
    """
    stdin_fh = stdin_path.open("rb") if stdin_path is not None else None
    stdout_fh = stdout_path.open("wb") if stdout_path is not None else subprocess.PIPE
    try:
        result = subprocess.run(
            cmd,
            stdin=stdin_fh,
            stdout=stdout_fh,
            stderr=subprocess.PIPE,
            cwd=str(cwd) if cwd is not None else None,
        )
    finally:
        if stdin_fh is not None:
            stdin_fh.close()
        if stdout_path is not None and stdout_fh is not subprocess.PIPE:
            stdout_fh.close()

    if result.returncode != 0:
        stderr_text = result.stderr.decode("utf-8", errors="replace") if isinstance(result.stderr, bytes) else ""
        raise ExternalToolError(
            f"Command failed (exit code {result.returncode}): {' '.join(cmd)}\n{stderr_text.strip()[-2000:]}"
        )
    return result
