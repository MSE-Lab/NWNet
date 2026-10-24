from __future__ import annotations

from pathlib import Path

from nwnet.alignment import get_backend
from nwnet.core.progress import log, stage
from nwnet.initial_network.fasta import discover_fasta_files
from nwnet.mcl.mcl_runner import check_mcl_available
from nwnet.parameters import PipelineParameters


def check_input_directory(input_dir: Path) -> list[Path]:
    """Validate the input FASTA directory before any output is produced.

    Raises FileNotFoundError when the directory is missing and ValueError when it
    holds fewer than two genome FASTA files.
    """
    return discover_fasta_files(input_dir)


def check_preflight(parameters: PipelineParameters) -> None:
    stage("Preflight checks")
    log(f"Checking input FASTA directory: {parameters.input_dir}")
    fasta_files = check_input_directory(parameters.input_dir)
    log(f"Found {len(fasta_files)} genome FASTA files")
    # The selected alignment method is used by stage 1, and may also be reused by stage 2.
    log(f"Checking alignment tool for --align-method {parameters.align_method}")
    get_backend(parameters.align_method, parameters.diamond_mode, parameters.max_target_seqs).check_available()
    log(f"Checking MCL executable: {parameters.mcl_executable}")
    check_mcl_available(parameters.mcl_executable)
    log("Preflight checks passed")
