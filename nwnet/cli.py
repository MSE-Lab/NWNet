from __future__ import annotations

import argparse
from pathlib import Path

from nwnet import __version__
from nwnet.alignment import BackendUnavailableError
from nwnet.compare import (
    format_terminal_summary,
    load_cluster_set,
    run_comparison,
    write_comparison_reports,
)
from nwnet.core.progress import log, stage
from nwnet.pan import format_terminal_summary as pan_format_terminal_summary
from nwnet.pan import load_pan_input, run_pan_analysis, write_pan_reports
from nwnet.parameters import (
    add_compare_arguments,
    add_pan_arguments,
    add_phylo_arguments,
    add_pipeline_arguments,
    compare_parameters_from_args,
    pan_parameters_from_args,
    phylo_parameters_from_args,
    pipeline_parameters_from_args,
)
from nwnet.phylo import ExternalToolError
from nwnet.phylo import format_terminal_summary as phylo_format_terminal_summary
from nwnet.phylo import run_phylo_analysis, write_phylo_reports
from nwnet.pipeline import ExistingResultsError, run_pipeline


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="nwnet", description="NWNet orthogroup inference pipeline")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)
    add_pipeline_arguments(subparsers)
    add_compare_arguments(subparsers)
    add_pan_arguments(subparsers)
    add_phylo_arguments(subparsers)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "run":
        try:
            summary = run_pipeline(pipeline_parameters_from_args(args))
        except ExistingResultsError:
            return 1
        except (BackendUnavailableError, FileNotFoundError, ValueError) as exc:
            print(f"ERROR: {exc}")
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

    if args.command == "compare":
        params = compare_parameters_from_args(args)
        if params.output_dir is not None and params.output_dir.exists() and not params.force:
            if any(params.output_dir.iterdir()):
                print(f"ERROR: Output directory {params.output_dir} already exists and is not empty. Use --force to overwrite.")
                return 1

        try:
            set_a = load_cluster_set(params.input_a, name=params.name_a, file_format=params.format_a)
            set_b = load_cluster_set(params.input_b, name=params.name_b, file_format=params.format_b)
        except Exception as exc:
            print(f"ERROR loading orthogroup files: {exc}")
            return 1

        res = run_comparison(
            set_a=set_a,
            set_b=set_b,
            unassigned_mode=params.unassigned_mode,
            min_split_genes=params.min_split_genes,
            min_split_ratio=params.min_split_ratio,
        )

        print(format_terminal_summary(res))

        if params.output_dir is not None:
            write_comparison_reports(res, params.output_dir)
            print(f"Detailed comparison reports written to: {params.output_dir}")

        return 0

    if args.command == "pan":
        params = pan_parameters_from_args(args)
        if not (1.0 >= params.core_threshold >= params.softcore_threshold >= params.shell_threshold >= 0.0):
            print(
                "ERROR: thresholds must satisfy "
                f"1.0 >= --core-threshold ({params.core_threshold}) >= --softcore-threshold ({params.softcore_threshold}) "
                f">= --shell-threshold ({params.shell_threshold}) >= 0.0."
            )
            return 1
        if params.output_dir.exists() and not params.force:
            if any(params.output_dir.iterdir()):
                print(f"ERROR: Output directory {params.output_dir} already exists and is not empty. Use --force to overwrite.")
                return 1

        try:
            data = load_pan_input(
                params.input,
                name=params.input.stem,
                file_format=params.format,
                genome_map_path=params.genome_map,
                genome_delimiter=params.genome_delimiter,
            )
        except Exception as exc:
            print(f"ERROR loading orthogroup file: {exc}")
            return 1

        res = run_pan_analysis(
            data,
            core_threshold=params.core_threshold,
            softcore_threshold=params.softcore_threshold,
            shell_threshold=params.shell_threshold,
            curve_permutations=params.curve_permutations,
            seed=params.seed,
            fit_heaps=params.fit_heaps,
            fit_core_decay=params.fit_core_decay,
            bootstrap_saturation=params.bootstrap_saturation,
            n_bootstrap=params.bootstrap_n,
            extrapolation_factor=params.extrapolation_factor,
            run_pca=params.run_pca,
            run_mds=params.run_mds,
            ordination_components=params.ordination_components,
            mds_metric=params.mds_metric,
        )

        print(pan_format_terminal_summary(res))

        write_pan_reports(
            res,
            params.output_dir,
            plots=params.plots,
            plot_format=params.plot_format,
            heatmap_sample_frac=params.heatmap_sample_frac,
            heatmap_core_cap=params.heatmap_core_cap,
            seed=params.seed,
        )
        print(f"Pan-genome analysis reports written to: {params.output_dir}")

        return 0

    if args.command == "phylo":
        params = phylo_parameters_from_args(args)
        if params.output_dir.exists() and not params.force:
            if any(params.output_dir.iterdir()):
                print(f"ERROR: Output directory {params.output_dir} already exists and is not empty. Use --force to overwrite.")
                return 1

        stage("Phylo: loading orthogroup input")
        try:
            data = load_pan_input(
                params.input,
                name=params.input.stem,
                file_format=params.format,
                genome_map_path=params.genome_map,
                genome_delimiter=params.genome_delimiter,
            )
        except Exception as exc:
            print(f"ERROR loading orthogroup file: {exc}")
            return 1
        log(f"Loaded {len(data.genomes)} genomes from {params.input}")

        try:
            res = run_phylo_analysis(
                data,
                fasta_dir=params.fasta_dir,
                output_dir=params.output_dir,
                core_threshold=params.core_threshold,
                max_genes=params.max_genes,
                min_genes=params.min_genes,
                trimal_mode=params.trimal_mode,
                mafft_bin=params.mafft_bin,
                trimal_bin=params.trimal_bin,
                fasttree_bin=params.fasttree_bin,
                threads=params.threads,
                jobs=params.jobs,
                keep_intermediates=params.keep_intermediates,
                seed=params.seed,
            )
        except (ExternalToolError, ValueError, FileNotFoundError) as exc:
            print(f"ERROR: {exc}")
            return 1

        print(phylo_format_terminal_summary(res))

        write_phylo_reports(res, params.output_dir)
        print(f"Phylogenetic analysis reports written to: {params.output_dir}")

        return 0

    parser.error(f"Unknown command: {args.command}")
    return 2
