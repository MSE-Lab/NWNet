from __future__ import annotations

from nwnet.alignment import get_backend
from nwnet.core.progress import log, stage
from nwnet.mcl.mcl_runner import check_mcl_available
from nwnet.parameters import PipelineParameters


def check_preflight(parameters: PipelineParameters) -> None:
    stage("Preflight checks")
    # The selected alignment method is used by stage 1, and may also be reused by stage 2.
    log(f"Checking alignment tool for --align-method {parameters.align_method}")
    get_backend(parameters.align_method).check_available()
    if parameters.mcl_mode == "global":
        log(f"Checking MCL executable: {parameters.mcl_executable}")
        check_mcl_available(parameters.mcl_executable)
    log("Preflight checks passed")
