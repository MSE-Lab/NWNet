from __future__ import annotations

import sys
from pathlib import Path

from nwnet.alignment import DEFAULT_MAX_TARGET_SEQS
from nwnet.core.io_utils import read_json, write_json
from nwnet.core.progress import configure_log_file, log
from nwnet.mcl.pipeline import run_pipeline as run_mcl_pipeline
from nwnet.network_optimization.pipeline import run_pipeline as run_network_optimization_pipeline
from nwnet.parameters import MclParameters, NetworkOptimizationParameters


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) != 1:
        print("Usage: python -m nwnet.stage_runner <request.json>", file=sys.stderr)
        return 2
    request = read_json(Path(args[0]))
    log_file = request.get("log_file")
    if log_file:
        configure_log_file(Path(str(log_file)))
    stage_key = str(request["stage_key"])
    summary_path = Path(str(request["summary_path"]))
    log(f"Subprocess stage started: {request.get('stage_name', stage_key)}")
    if stage_key == "network_optimization":
        summary = run_network_optimization_pipeline(network_optimization_parameters_from_json(request["parameters"]))
    elif stage_key == "mcl":
        summary = run_mcl_pipeline(mcl_parameters_from_json(request["parameters"]))
    else:
        raise ValueError(f"Unsupported subprocess stage: {stage_key}")
    write_json(summary_path, summary)
    log(f"Subprocess stage finished: {request.get('stage_name', stage_key)}")
    return 0


def network_optimization_parameters_from_json(data: dict[str, object]) -> NetworkOptimizationParameters:
    raw_rbh_parallel_jobs = data.get("rbh_parallel_jobs")
    return NetworkOptimizationParameters(
        input_network=Path(str(data["input_network"])),
        proteins_tsv=Path(str(data["proteins_tsv"])),
        sequence_fasta=Path(str(data["sequence_fasta"])),
        output_dir=Path(str(data["output_dir"])),
        alignments_dir=Path(str(data["alignments_dir"])) if data.get("alignments_dir") is not None else None,
        comparison_jobs_tsv=Path(str(data["comparison_jobs_tsv"])) if data.get("comparison_jobs_tsv") is not None else None,
        align_method=str(data.get("align_method", "diamond")),
        diamond_mode=str(data.get("diamond_mode", "fast")),
        max_target_seqs=int(data.get("max_target_seqs", DEFAULT_MAX_TARGET_SEQS)),
        threads=int(data.get("threads", 1)),
        network_method=str(data.get("network_method", "GBR_MAD")),
        rbh_parallel_jobs=int(raw_rbh_parallel_jobs) if raw_rbh_parallel_jobs is not None else None,
        min_weight=float(data.get("min_weight", 0.2)),
        min_cc_size_for_representatives=int(data.get("min_cc_size_for_representatives", 5)),
        min_representatives=int(data.get("min_representatives", 1)),
        max_representatives=int(data.get("max_representatives", 5)),
        skip_largest_meta_components=int(data.get("skip_largest_meta_components", 3)),
        max_meta_component_protein_count=int(data.get("max_meta_component_protein_count", 5000)),
        cross_cc_weight_discount=float(data.get("cross_cc_weight_discount", 0.01)),
        jaccard_update=bool(data.get("jaccard_update", False)),
        min_identity=float(data.get("min_identity", 20.0)),
        min_coverage=float(data.get("min_coverage", 0.5)),
        max_evalue=float(data.get("max_evalue", 1e-5)),
        weighting=str(data.get("weighting", "identity")),
        force=bool(data.get("force", False)),
    )


def mcl_parameters_from_json(data: dict[str, object]) -> MclParameters:
    raw_proteins_tsv = data.get("proteins_tsv")
    return MclParameters(
        input_network=Path(str(data["input_network"])),
        output_dir=Path(str(data["output_dir"])),
        mcl_mode=str(data.get("mcl_mode", "adaptive")),
        mcl_executable=str(data.get("mcl_executable", "mcl")),
        inflation=float(data.get("inflation", 1.2)),
        min_cc_size_for_adaptive_mcl=int(data.get("min_cc_size_for_adaptive_mcl", 10)),
        modularity_threshold=float(data.get("modularity_threshold", 0.3)),
        inflation_min=float(data.get("inflation_min", 1.2)),
        inflation_max=float(data.get("inflation_max", 1.5)),
        proteins_tsv=Path(str(raw_proteins_tsv)) if raw_proteins_tsv is not None else None,
        genome_coverage_threshold=float(data.get("genome_coverage_threshold", 0.9)),
        single_copy_threshold=float(data.get("single_copy_threshold", 0.9)),
        copy_number_threshold=float(data.get("copy_number_threshold", 2.0)),
        post_mcl_refinement=bool(data.get("post_mcl_refinement", True)),
        post_mcl_min_connectivity=float(data.get("post_mcl_min_connectivity", 0.5)),
        post_mcl_min_genome_jaccard=float(data.get("post_mcl_min_genome_jaccard", 0.8)),
        threads=int(data.get("threads", 1)),
        seed=int(data.get("seed", 42)),
        force=bool(data.get("force", False)),
    )


if __name__ == "__main__":
    raise SystemExit(main())
