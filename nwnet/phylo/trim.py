from __future__ import annotations

from pathlib import Path

from nwnet.phylo.external import find_executable, run_command

VALID_TRIMAL_MODES = ("automated1", "gappyout", "strict", "strictplus", "nogaps", "noallgaps")


def run_trimal(
    input_fasta: Path,
    output_fasta: Path,
    trimal_bin: str | Path = "trimal",
    mode: str = "automated1",
) -> None:
    """Run trimAl on an aligned FASTA, writing the trimmed alignment to `output_fasta`."""
    if mode not in VALID_TRIMAL_MODES:
        raise ValueError(f"Unknown trimal mode '{mode}'. Valid modes: {VALID_TRIMAL_MODES}")
    resolved = find_executable("trimal", trimal_bin)
    cmd = [resolved, "-in", str(input_fasta), "-out", str(output_fasta), f"-{mode}", "-fasta"]
    run_command(cmd)
