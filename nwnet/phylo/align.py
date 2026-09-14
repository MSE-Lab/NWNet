from __future__ import annotations

from pathlib import Path

from nwnet.phylo.external import find_executable, run_command


def write_fasta(records: dict[str, str], path: Path) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for header, seq in records.items():
            fh.write(f">{header}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i : i + 60] + "\n")


def run_mafft(
    input_fasta: Path,
    output_fasta: Path,
    mafft_bin: str | Path = "mafft",
    threads: int = 1,
    auto: bool = True,
) -> None:
    """Run mafft on `input_fasta`, writing the aligned FASTA to `output_fasta`."""
    resolved = find_executable("mafft", mafft_bin)
    cmd = [resolved, "--quiet"]
    if auto:
        cmd.append("--auto")
    if threads and threads > 1:
        cmd += ["--thread", str(threads)]
    cmd.append(str(input_fasta))
    run_command(cmd, stdout_path=output_fasta)
