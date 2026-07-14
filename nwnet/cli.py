from __future__ import annotations

import argparse

from nwnet.parameters import add_pipeline_arguments, pipeline_parameters_from_args
from nwnet.pipeline import ExistingResultsError, run_pipeline


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="nwnet", description="NWNet orthogroup inference pipeline")
    subparsers = parser.add_subparsers(dest="command", required=True)
    add_pipeline_arguments(subparsers)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "run":
        try:
            summary = run_pipeline(pipeline_parameters_from_args(args))
        except ExistingResultsError:
            return 1
        initial_summary = summary["initial_network"]
        optimization_summary = summary["network_optimization"]
        mcl_summary = summary["mcl"]
        orthogroup_summary = summary["orthogroups"]
        for warning in initial_summary["small_world_warnings"]:
            print(f"WARNING: {warning}")
        metrics = initial_summary["small_world_metrics"]
        print("NWNet pipeline finished.")
        print(f"Output directory: {summary['output_dir']}")
        print(f"Genomes: {initial_summary['genome_count']}")
        print(f"Proteins: {initial_summary['protein_count']}")
        print(f"Genome-pair jobs: {initial_summary['comparison_job_count']}")
        print(f"Initial protein edges: {initial_summary['initial_edge_count']}")
        print(
            "Small-world metrics: "
            f"connected={metrics['is_connected']}, "
            f"components={metrics['component_count']}, "
            f"average_path={metrics['average_shortest_path_length']}, "
            f"clustering={metrics['average_clustering']}"
        )
        print(f"Base edges: {optimization_summary['base_edge_count']}")
        print(f"Base CCs: {optimization_summary['base_cc_count']}")
        print(f"Representatives: {optimization_summary['representative_count']}")
        print(f"Optimized edges: {optimization_summary['optimized_edge_count']}")
        print(f"MCL mode: {mcl_summary['mcl_mode']}")
        print(f"MCL clusters: {mcl_summary['cluster_count']}")
        print(f"Orthogroups: {orthogroup_summary['orthogroup_count']}")
        print(f"Unassigned genes: {orthogroup_summary['unassigned_gene_count']}")
        print(f"Single-copy OGs: {orthogroup_summary['singlecopy_orthogroup_count']}")
        return 0

    parser.error(f"Unknown command: {args.command}")
    return 2
