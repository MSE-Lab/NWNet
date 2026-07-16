from __future__ import annotations

import shutil
from pathlib import Path
from time import perf_counter

from nwnet.initial_network.pipeline import run_pipeline as run_initial_network_pipeline
from nwnet.mcl.pipeline import run_pipeline as run_mcl_pipeline
from nwnet.network_optimization.pipeline import run_pipeline as run_network_optimization_pipeline
from nwnet.orthogroups.pipeline import run_pipeline as run_orthogroup_pipeline
from nwnet.core.memory import release_memory
from nwnet.core.progress import configure_log_file, log, stage
from nwnet.parameters import (
    PipelineParameters,
    initial_parameters,
    mcl_parameters,
    network_optimization_parameters,
    orthogroup_parameters,
)
from nwnet.preflight import check_preflight


class ExistingResultsError(RuntimeError):
    pass


def run_pipeline(parameters: PipelineParameters) -> dict[str, object]:
    configure_log_file(parameters.output_dir / "nwnet.log")
    check_final_results_guard(parameters)
    total_started = perf_counter()
    timings: dict[str, float] = {}
    stage("NWNet pipeline started")
    log(f"Log file: {parameters.output_dir / 'nwnet.log'}")
    log(f"Input FASTA directory: {parameters.input_dir}")
    log(f"Output directory: {parameters.output_dir}")
    log(f"CPUs: {parameters.cpus}")
    log(f"Alignment method: {parameters.align_method}")
    log(f"MCL mode: {parameters.mcl_mode}")
    log(f"Keep intermediates: {parameters.keep_intermediates}")
    _preflight_result, timings["Preflight checks"] = timed_step("Preflight checks", lambda: check_preflight(parameters))
    initial_summary, timings["Stage 1 initial network"] = timed_step(
        "Stage 1 initial network",
        lambda: run_initial_network_pipeline(initial_parameters(parameters)),
    )
    optimization_summary, timings["Stage 2 network optimization"] = timed_step(
        "Stage 2 network optimization",
        lambda: run_network_optimization_pipeline(network_optimization_parameters(parameters)),
    )
    mcl_summary, timings["Stage 3 MCL"] = timed_step(
        "Stage 3 MCL",
        lambda: run_mcl_pipeline(mcl_parameters(parameters)),
    )
    orthogroup_summary, timings["Stage 4 orthogroup output"] = timed_step(
        "Stage 4 orthogroup output",
        lambda: run_orthogroup_pipeline(orthogroup_parameters(parameters)),
    )
    if not parameters.keep_intermediates:
        _, timings["Cleanup intermediates"] = timed_step(
            "Cleanup intermediates",
            lambda: cleanup_intermediates(parameters.output_dir),
        )
    total_elapsed = perf_counter() - total_started
    stage("NWNet pipeline finished")
    log(f"Final orthogroups: {orthogroup_summary['orthogroup_count']}")
    log(f"Final output directory: {parameters.output_dir / 'Orthogroups'}")
    log("Runtime summary:")
    for name, elapsed in timings.items():
        log(f"  {name}: {format_elapsed(elapsed)}")
    log(f"  Total: {format_elapsed(total_elapsed)}")
    return {
        "initial_network": initial_summary,
        "network_optimization": optimization_summary,
        "mcl": mcl_summary,
        "orthogroups": orthogroup_summary,
        "output_dir": str(parameters.output_dir),
        "timings": timings | {"total": total_elapsed},
    }


def cleanup_intermediates(output_dir: Path) -> None:
    keep_names = {"Orthogroups", "nwnet.log"}
    removed = 0
    log("Cleaning intermediate outputs; preserving Orthogroups/ and nwnet.log")
    for path in output_dir.iterdir():
        if path.name in keep_names:
            continue
        if path.is_dir():
            shutil.rmtree(path, ignore_errors=True)
            removed += 1
        else:
            try:
                path.unlink()
                removed += 1
            except FileNotFoundError:
                pass
    log(f"Removed intermediate top-level entries: {removed}")


def check_final_results_guard(parameters: PipelineParameters) -> None:
    result_dir = parameters.output_dir / "Orthogroups"
    if parameters.force or not result_dir.exists():
        return
    existing_files = sorted(path for path in result_dir.rglob("*") if path.is_file())
    if not existing_files:
        return
    preview = ", ".join(str(path) for path in existing_files[:3])
    if len(existing_files) > 3:
        preview += f", ... ({len(existing_files)} files)"
    message = (
        "Existing final results were detected under "
        f"{result_dir}. To avoid reusing or overwriting completed output, "
        "rerun with --force or choose a new --output-dir. "
        f"Detected files: {preview}"
    )
    log(message)
    raise ExistingResultsError(message)


def timed_step(name: str, func):
    started = perf_counter()
    result = func()
    release_memory()
    elapsed = perf_counter() - started
    log(f"{name} finished in {format_elapsed(elapsed)}")
    return result, elapsed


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
