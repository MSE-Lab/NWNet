from __future__ import annotations

from pathlib import Path

from nwnet.phylo.external import find_executable, run_command


def run_fasttree(
    supermatrix_fasta: Path,
    output_newick: Path,
    fasttree_bin: str | Path = "FastTree",
    is_nucleotide: bool = False,
    extra_args: list[str] | None = None,
) -> None:
    """Run FastTree on a protein or nucleotide supermatrix FASTA to build a Newick tree."""
    resolved = find_executable("FastTree", fasttree_bin)
    cmd = [resolved]
    if is_nucleotide:
        cmd.append("-nt")
    if extra_args:
        cmd += list(extra_args)
    cmd.append(str(supermatrix_fasta))
    run_command(cmd, stdout_path=output_newick)
