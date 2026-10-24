from __future__ import annotations

import dataclasses
import subprocess
import shutil
import sys
from pathlib import Path
from time import perf_counter

from nwnet.initial_network.pipeline import run_pipeline as run_initial_network_pipeline
from nwnet.mcl.pipeline import run_pipeline as run_mcl_pipeline
from nwnet.network_optimization.pipeline import run_pipeline as run_network_optimization_pipeline
from nwnet.orthogroups.pipeline import run_pipeline as run_orthogroup_pipeline
from nwnet.core.memory import release_memory
from nwnet.core.progress import configure_log_file, log, stage
from nwnet.core.io_utils import read_json, write_json
from nwnet.parameters import (
    MclParameters,
    NetworkOptimizationParameters,
    PipelineParameters,
    initial_parameters,
    intermediates_dir,
    mcl_parameters,
    network_optimization_parameters,
    orthogroup_parameters,
)
from nwnet.preflight import check_input_directory, check_preflight


class ExistingResultsError(RuntimeError):
    pass


def run_pipeline(parameters: PipelineParameters) -> dict[str, object]:
    # Validated before the log file and output directory are created, so an invalid
    # input directory does not leave an empty output tree behind.
    check_input_directory(parameters.input_dir)
    configure_log_file(parameters.output_dir / "nwnet.log")
    check_final_results_guard(parameters)
    total_started = perf_counter()
    timings: dict[str, float] = {}
    stage("NWNet pipeline started")
    log(f"Log file: {parameters.output_dir / 'nwnet.log'}")
    log(f"Input FASTA directory: {parameters.input_dir}")
    log(f"Output directory: {parameters.output_dir}")
    log(f"threads: {parameters.threads}")
    log(f"Alignment method: {parameters.align_method}")
    log(f"MCL mode: {parameters.mcl_mode}")
    log(f"Intermediates directory: {intermediates_dir(parameters)}")
    log(f"Clean intermediates after success: {parameters.clean_intermediates}")
    _preflight_result, timings["Preflight checks"] = timed_step("Preflight checks", lambda: check_preflight(parameters))
    initial_summary, timings["Stage 1 initial network"] = timed_step(
        "Stage 1 initial network",
        lambda: run_initial_network_pipeline(initial_parameters(parameters)),
    )
    optimization_summary, timings["Stage 2 network optimization"] = timed_step(
        "Stage 2 network optimization",
        lambda: run_stage_subprocess(
            "Stage 2 network optimization",
            "network_optimization",
            network_optimization_parameters(parameters),
            parameters.output_dir / "nwnet.log",
        ),
    )
    mcl_summary, timings["Stage 3 MCL"] = timed_step(
        "Stage 3 MCL",
        lambda: run_stage_subprocess(
            "Stage 3 MCL",
            "mcl",
            mcl_parameters(parameters),
            parameters.output_dir / "nwnet.log",
        ),
    )
    orthogroup_summary, timings["Stage 4 orthogroup output"] = timed_step(
        "Stage 4 orthogroup output",
        lambda: run_orthogroup_pipeline(orthogroup_parameters(parameters)),
    )
    if parameters.clean_intermediates:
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
    path = output_dir / "intermediates"
    log("Cleaning intermediate outputs; preserving Orthogroups/ and nwnet.log")
    if not path.exists():
        log("No intermediates directory found")
        return
    shutil.rmtree(path, ignore_errors=True)
    log(f"Removed intermediates directory: {path}")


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


def run_stage_subprocess(
    stage_name: str,
    stage_key: str,
    stage_parameters: NetworkOptimizationParameters | MclParameters,
    log_file: Path,
) -> dict[str, object]:
    run_dir = stage_parameters.output_dir / "_stage_runner"
    request_path = run_dir / f"{stage_key}_request.json"
    summary_path = run_dir / f"{stage_key}_summary.json"
    write_json(
        request_path,
        {
            "stage_name": stage_name,
            "stage_key": stage_key,
            "parameters": serialize_stage_parameters(stage_parameters),
            "log_file": str(log_file),
            "summary_path": str(summary_path),
        },
    )
    command = [sys.executable, "-m", "nwnet.stage_runner", str(request_path)]
    log(f"Launching subprocess for {stage_name}")
    completed = subprocess.run(command, text=True, check=False)
    if completed.returncode != 0:
        raise RuntimeError(f"{stage_name} subprocess failed with exit code {completed.returncode}")
    summary = read_json(summary_path)
    log(f"{stage_name} subprocess completed")
    return summary


def serialize_stage_parameters(parameters: NetworkOptimizationParameters | MclParameters) -> dict[str, object]:
    serialized: dict[str, object] = {}
    for field in dataclasses.fields(parameters):
        value = getattr(parameters, field.name)
        serialized[field.name] = str(value) if isinstance(value, Path) else value
    return serialized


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
