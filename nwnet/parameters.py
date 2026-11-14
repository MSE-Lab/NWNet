from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

from nwnet.alignment.base import DEFAULT_MAX_TARGET_SEQS


@dataclass(frozen=True, slots=True)
class InitialNetworkParameters:
    input_dir: Path
    output_dir: Path
    align_method: str = "diamond"
    diamond_mode: str = "fast"
    keep_original_ids: bool = False
    max_target_seqs: int = DEFAULT_MAX_TARGET_SEQS
    threads: int = 1
    k: int | None = None
    p: float = 0.2
    seed: int = 42
    min_identity: float = 20.0
    min_coverage: float = 0.5
    max_evalue: float = 1e-5
    weighting: str = "normbitscore"
    force: bool = False
    unassigned_makeup: bool = True


@dataclass(frozen=True, slots=True)
class NetworkOptimizationParameters:
    input_network: Path
    proteins_tsv: Path
    sequence_fasta: Path
    output_dir: Path
    alignments_dir: Path | None = None
    comparison_jobs_tsv: Path | None = None
    align_method: str = "diamond"
    diamond_mode: str = "fast"
    max_target_seqs: int = DEFAULT_MAX_TARGET_SEQS
    threads: int = 1
    network_method: str = "RBH"
    rbh_parallel_jobs: int | None = None
    min_weight: float = 0.2
    min_cc_size_for_representatives: int = 5
    min_representatives: int = 1
    max_representatives: int = 5
    skip_largest_meta_components: int = 3
    max_meta_component_protein_count: int = 5000
    cross_cc_weight_discount: float = 0.01
    jaccard_update: bool = False
    min_identity: float = 20.0
    min_coverage: float = 0.5
    max_evalue: float = 1e-5
    weighting: str = "normbitscore"
    force: bool = False


@dataclass(frozen=True, slots=True)
class MclParameters:
    input_network: Path
    output_dir: Path
    mcl_mode: str = "adaptive"
    mcl_executable: str = "mcl"
    inflation: float = 1.2
    min_cc_size_for_adaptive_mcl: int = 10
    modularity_threshold: float = 0.3
    inflation_min: float = 1.2
    inflation_max: float = 1.5
    proteins_tsv: Path | None = None
    genome_coverage_threshold: float = 0.9
    single_copy_threshold: float = 0.9
    copy_number_threshold: float = 2.0
    post_mcl_refinement: bool = True
    post_mcl_min_connectivity: float = 0.5
    post_mcl_min_genome_jaccard: float = 0.8
    threads: int = 1
    seed: int = 42
    force: bool = False


@dataclass(frozen=True, slots=True)
class OrthogroupParameters:
    clusters_tsv: Path
    genomes_tsv: Path
    proteins_tsv: Path
    output_dir: Path
    sequence_fasta: Path | None = None
    align_method: str = "diamond"
    diamond_mode: str = "fast"
    max_target_seqs: int = DEFAULT_MAX_TARGET_SEQS
    threads: int = 1
    benchmark_export: str = "none"
    softcore_rescue: bool = True
    softcore_coverage_threshold: float = 0.95
    softcore_single_copy_threshold: float = 0.90
    softcore_min_identity: float = 20.0
    softcore_min_coverage: float = 0.5
    softcore_max_evalue: float = 1e-5


@dataclass(frozen=True, slots=True)
class CompareParameters:
    input_a: Path
    input_b: Path
    output_dir: Path | None = None
    name_a: str = "Dataset_A"
    name_b: str = "Dataset_B"
    format_a: str = "auto"
    format_b: str = "auto"
    unassigned_mode: str = "ignore"
    min_split_genes: int = 2
    min_split_ratio: float = 0.1
    force: bool = False


@dataclass(frozen=True, slots=True)
class PanParameters:
    input: Path
    output_dir: Path
    format: str = "auto"
    genome_map: Path | None = None
    genome_delimiter: str = "_"
    core_threshold: float = 0.99
    softcore_threshold: float = 0.95
    shell_threshold: float = 0.15
    curve_permutations: int = 100
    seed: int = 42
    fit_heaps: bool = True
    fit_core_decay: bool = True
    bootstrap_saturation: bool = True
    bootstrap_n: int = 200
    extrapolation_factor: float = 2.0
    run_pca: bool = True
    run_mds: bool = True
    ordination_components: int = 2
    mds_metric: str = "jaccard"
    heatmap_sample_frac: float = 0.2
    heatmap_core_cap: int | None = None
    plots: str = "all"
    plot_format: str = "png"
    force: bool = False


@dataclass(frozen=True, slots=True)
class PhyloParameters:
    input: Path
    fasta_dir: Path
    output_dir: Path
    format: str = "auto"
    genome_map: Path | None = None
    genome_delimiter: str = "_"
    core_threshold: float = 0.99
    max_genes: int | None = None
    min_genes: int = 4
    trimal_mode: str = "automated1"
    mafft_bin: str = "mafft"
    trimal_bin: str = "trimal"
    fasttree_bin: str = "FastTree"
    threads: int = 1
    jobs: int = 1
    keep_intermediates: bool = True
    seed: int = 42
    force: bool = False


@dataclass(frozen=True, slots=True)
class PipelineParameters:
    input_dir: Path
    output_dir: Path
    align_method: str = "diamond"
    diamond_mode: str = "fast"
    max_target_seqs: int = DEFAULT_MAX_TARGET_SEQS
    threads: int = 1
    k: int | None = None
    p: float = 0.2
    seed: int = 42
    min_identity: float = 20.0
    min_coverage: float = 0.5
    max_evalue: float = 1e-5
    weighting: str = "normbitscore"
    force: bool = False
    unassigned_makeup: bool = True
    network_method: str = "RBH"
    rbh_parallel_jobs: int | None = None
    min_weight: float = 0.2
    min_cc_size_for_representatives: int = 5
    min_representatives: int = 1
    max_representatives: int = 5
    skip_largest_meta_components: int = 3
    max_meta_component_protein_count: int = 5000
    cross_cc_weight_discount: float = 0.01
    jaccard_update: bool = False
    keep_original_ids: bool = False
    mcl_mode: str = "adaptive"
    mcl_executable: str = "mcl"
    inflation: float = 1.2
    min_cc_size_for_adaptive_mcl: int = 10
    modularity_threshold: float = 0.3
    inflation_min: float = 1.2
    inflation_max: float = 1.5
    genome_coverage_threshold: float = 0.9
    single_copy_threshold: float = 0.9
    copy_number_threshold: float = 2.0
    post_mcl_refinement: bool = True
    post_mcl_min_connectivity: float = 0.5
    post_mcl_min_genome_jaccard: float = 0.8
    benchmark_export: str = "none"
    softcore_rescue: bool = True
    softcore_coverage_threshold: float = 0.95
    softcore_single_copy_threshold: float = 0.90
    softcore_min_identity: float = 20.0
    softcore_min_coverage: float = 0.5
    softcore_max_evalue: float = 1e-5
    clean_intermediates: bool = False


def add_pipeline_arguments(subparsers: argparse._SubParsersAction[argparse.ArgumentParser]) -> None:
    run = subparsers.add_parser(
        "run",
        help="Run the NWNet pipeline from FASTA input through orthogroup output.",
        description="Run initial network construction, network optimization, MCL clustering, and orthogroup result output in one workflow.",
    )
    run.set_defaults(command="run")
    run.add_argument("--input-dir", required=True, type=Path, help="Directory containing protein FASTA files; each file represents one genome.")
    run.add_argument("--output-dir", required=True, type=Path, help="Pipeline output directory.")
    run.add_argument("--align-method", default="diamond", choices=["diamond", "blastp"], help="Alignment method used wherever sequence comparison is needed. Default: diamond.")
    run.add_argument(
        "--diamond-mode",
        default="fast",
        choices=["fast", "mid-sensitive", "sensitive", "more-sensitive"],
        help=(
            "DIAMOND sensitivity mode (only used when --align-method diamond). "
            "'fast' uses DIAMOND's default (no sensitivity flag); the other modes pass the "
            "matching --mid-sensitive/--sensitive/--more-sensitive flag to DIAMOND. "
            "Default: fast."
        ),
    )
    run.add_argument(
        "--max-target-seqs",
        default=DEFAULT_MAX_TARGET_SEQS,
        type=int,
        help=(
            "Maximum number of subject hits reported per query by the alignment backend "
            "(DIAMOND --max-target-seqs / blastp -max_target_seqs). Raise it for datasets with "
            f"many genomes so that true orthologs are not truncated away. Default: {DEFAULT_MAX_TARGET_SEQS}."
        ),
    )
    run.add_argument("--threads", default=1, type=int, help="Total thread budget shared by pipeline stages. Default: 1.")
    run.add_argument("--k", default=None, type=int, help="Small-world neighborhood size. Default: n/4; odd values are adjusted when possible.")
    run.add_argument("--p", default=0.2, type=float, help="Newman-Watts-Strogatz random long-range edge probability. Default: 0.2.")
    run.add_argument("--seed", default=42, type=int, help="Random seed for small-world genome graph construction and Louvain community detection. Default: 42.")
    run.add_argument("--min-identity", default=20.0, type=float, help="Minimum percent identity retained as a hit. Default: 20.0.")
    run.add_argument("--min-coverage", default=0.5, type=float, help="Minimum coverage retained as a hit. Default: 0.5.")
    run.add_argument("--max-evalue", default=1e-5, type=float, help="Maximum e-value retained as a hit. Default: 1e-5.")
    run.add_argument(
        "--weighting",
        default="normbitscore",
        choices=["identity", "bitscore", "evalue", "normbitscore"],
        help=(
            "Edge weighting strategy. 'normbitscore' applies a length- and genome-pair-bias-corrected "
            "bitscore (fit per directed genome pair "
            "on the initial network, then reused for cross-CC edges in Stage 2); it is most "
            "useful for datasets with large length/evolutionary-distance differences across "
            "genomes (e.g. cross-domain QfO-style references), and may be ineffective or "
            "even harmful on closely related genomes. Default: normbitscore."
        ),
    )
    run.add_argument("--force", action="store_true", help="Rerun completed resumable jobs and allow reuse of an output directory with existing final results.")
    run.add_argument(
        "--unassigned-makeup",
        dest="unassigned_makeup",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Perform makeup alignment for unassigned/orphan proteins after small-world genome-pair alignment. Default: true.",
    )
    run.add_argument("--network-method", default="RBH", type=parse_network_method, metavar="{RBH,cutoff,GBR,GBR_MAD}", help="Base network filtering method. RBH keeps only reciprocal best hits; GBR uses dynamic per-query thresholds; GBR_MAD is GBR with a robust median/MAD fallback threshold for queries without any RBH. Default: RBH.")
    run.add_argument(
        "--rbh-parallel-jobs",
        default=None,
        type=int,
        help="Genome-pair RBH jobs to process at once when completed alignment jobs are available. Default: half of --threads.",
    )
    run.add_argument("--min-weight", default=0.2, type=float, help="Minimum weight for cutoff filtering. Default: 0.2.")
    run.add_argument("--min-cc-size-for-representatives", default=5, type=int, help="CCs smaller than this do not select representatives. Default: 5.")
    run.add_argument("--min-representatives", default=1, type=int, help="Minimum representatives selected from one CC. Default: 1.")
    run.add_argument("--max-representatives", default=5, type=int, help="Maximum representatives selected from one CC. Default: 5.")
    run.add_argument("--skip-largest-meta-components", default=3, type=int, help="Skip this many largest meta-components before cross-CC all-to-all. Default: 3.")
    run.add_argument("--max-meta-component-protein-count", default=5000, type=int, help="Skip cross-CC all-to-all for meta-components larger than this. Default: 5000.")
    run.add_argument("--keep-original-ids", action="store_true", help="Keep original sequence IDs unchanged when they lack a '|' genome prefix and are globally unique; otherwise (or by default) IDs are rewritten as <genome_file_stem>|<id>.")
    run.add_argument("--jaccard-update", action="store_true", help="Enable the Jaccard weight update by connected component during network optimization. Disabled by default.")
    run.add_argument("--cross-cc-weight-discount", default=0.01, type=float, help="Multiplicative discount applied to cross-CC bridging edges (representative and CC-pair alignment edges) before merging with the base network, to reflect their lower confidence relative to direct/paralog-free hits. 1.0 disables the discount. Default: 0.01.")
    run.add_argument("--mcl-mode", default="adaptive", choices=["global", "adaptive"], help="MCL mode. Default: adaptive.")
    run.add_argument("--mcl-executable", default="mcl", help="Path or name of the MCL executable. Default: mcl.")
    run.add_argument("--inflation", default=1.2, type=float, help="Default/global MCL inflation value. Default: 1.2.")
    run.add_argument("--min-cc-size-for-adaptive-mcl", default=10, type=int, help="Adaptive MCL skips CCs smaller than this and outputs them as one cluster. Default: 10.")
    run.add_argument("--modularity-threshold", default=0.3, type=float, help="Louvain modularity threshold for adaptive inflation. Default: 0.3.")
    run.add_argument("--inflation-min", default=1.2, type=float, help="Minimum adaptive inflation. Default: 1.2.")
    run.add_argument("--inflation-max", default=1.5, type=float, help="Maximum adaptive inflation. Default: 1.5.")
    run.add_argument("--genome-coverage-threshold", default=0.9, type=float, help="Minimum fraction of genomes a CC must cover to be considered a core family for the single-copy override. Default: 0.9.")
    run.add_argument("--single-copy-threshold", default=0.9, type=float, help="Minimum fraction of covered genomes contributing exactly one copy for the core single-copy override to trigger (skips Louvain, uses default inflation). Default: 0.9.")
    run.add_argument("--copy-number-threshold", default=2.0, type=float, help="Average copy-number ratio per covered genome in a CC at which adaptive inflation reaches --inflation-max. Default: 2.0.")
    run.add_argument(
        "--post-mcl-refinement",
        dest="post_mcl_refinement",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Perform post-MCL topological and genome-profile refinement (merge-back) for subclusters within a connected component. Default: true.",
    )
    run.add_argument(
        "--post-mcl-min-connectivity",
        default=0.5,
        type=float,
        help="Minimum inter-cluster relative connectivity threshold to merge subclusters back during post-MCL refinement. Default: 0.5.",
    )
    run.add_argument(
        "--post-mcl-min-genome-jaccard",
        default=0.8,
        type=float,
        help="Minimum genome presence Jaccard index to merge subclusters back during post-MCL refinement. Default: 0.8.",
    )
    run.add_argument("--benchmark-export", default="none", choices=["none", "pairwise"], help="Optional benchmark export format. Default: none.")
    run.add_argument(
        "--softcore-rescue",
        dest="softcore_rescue",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Perform targeted representative validation and rescue for SoftCore clusters (missing 1-3 genomes) before final output. Default: true.",
    )
    run.add_argument(
        "--softcore-coverage-threshold",
        default=0.95,
        type=float,
        help="Minimum genome coverage fraction for a cluster to be considered a candidate for SoftCore rescue. Default: 0.95.",
    )
    run.add_argument(
        "--softcore-single-copy-threshold",
        default=0.90,
        type=float,
        help="Minimum single-copy fraction for a cluster to be considered a candidate for SoftCore rescue. Default: 0.90.",
    )
    run.add_argument(
        "--softcore-min-identity",
        default=20.0,
        type=float,
        help="Minimum percent identity for SoftCore rescue hits. Default: 20.0.",
    )
    run.add_argument(
        "--softcore-min-coverage",
        default=0.5,
        type=float,
        help="Minimum sequence coverage for SoftCore rescue hits. Default: 0.5.",
    )
    run.add_argument(
        "--softcore-max-evalue",
        default=1e-5,
        type=float,
        help="Maximum e-value for SoftCore rescue hits. Default: 1e-5.",
    )
    run.add_argument(
        "--clean-intermediates",
        action="store_true",
        help="Remove <output-dir>/intermediates after a successful full pipeline run. Default: false.",
    )


def add_pan_arguments(subparsers: argparse._SubParsersAction[argparse.ArgumentParser]) -> None:
    pan = subparsers.add_parser(
        "pan",
        help="Analyze pan-genome structure (Core/SoftCore/Shell/Cloud) from an orthogroup result.",
        description="Classify orthogroups into Core/SoftCore/Shell/Cloud, compute genome-level statistics, "
        "fit a pan-genome rarefaction curve with Heaps' Law, and generate plots and reports.",
    )
    pan.set_defaults(command="pan")
    pan.add_argument(
        "-i",
        "--input",
        required=True,
        type=Path,
        help="Path to orthogroups result (directory or file: Orthogroups.txt, Orthogroups.tsv, or two-column tsv).",
    )
    pan.add_argument(
        "-o",
        "--output-dir",
        required=True,
        type=Path,
        help="Directory to write pan-genome analysis reports (report.md, summary.json, csv/tsv files, and plots/).",
    )
    pan.add_argument(
        "--format",
        default="auto",
        choices=["auto", "txt", "nwnet_txt", "orthofinder_tsv", "two_column_tsv"],
        help="File format of the input. Default: auto.",
    )
    pan.add_argument(
        "--genome-map",
        default=None,
        type=Path,
        help="Optional gene_id -> genome two-column TSV, overriding automatic genome inference.",
    )
    pan.add_argument(
        "--genome-delimiter",
        default="_",
        help="Delimiter used to infer genome name from gene id prefix when --genome-map is not given "
        "(ignored for orthofinder_tsv format, where genome names come from column headers). Default: '_'.",
    )
    pan.add_argument("--core-threshold", default=0.99, type=float, help="Minimum genome presence ratio for Core classification. Default: 0.99.")
    pan.add_argument("--softcore-threshold", default=0.95, type=float, help="Minimum genome presence ratio for SoftCore classification. Default: 0.95.")
    pan.add_argument("--shell-threshold", default=0.15, type=float, help="Minimum genome presence ratio for Shell classification (below this is Cloud). Default: 0.15.")
    pan.add_argument("--curve-permutations", default=100, type=int, help="Number of random genome-order permutations for the rarefaction curve. Default: 100.")
    pan.add_argument("--seed", default=42, type=int, help="Random seed for rarefaction curve sampling and heatmap sub-sampling. Default: 42.")
    pan.add_argument(
        "--fit-heaps",
        dest="fit_heaps",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Fit Heaps' Law to the rarefaction curve to classify the pan-genome as open/closed. Default: true.",
    )
    pan.add_argument(
        "--fit-core-decay",
        dest="fit_core_decay",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Fit an exponential decay (saturation) model to the core-genome depletion curve to estimate the "
        "asymptotic core-genome size. Default: true.",
    )
    pan.add_argument(
        "--bootstrap-saturation",
        dest="bootstrap_saturation",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Estimate confidence intervals for pan/core genome saturation via bootstrap resampling of the "
        "rarefaction permutations. Default: true.",
    )
    pan.add_argument(
        "--bootstrap-n",
        default=200,
        type=int,
        help="Number of bootstrap resamples used for saturation confidence intervals (0 disables). Default: 200.",
    )
    pan.add_argument(
        "--extrapolation-factor",
        default=2.0,
        type=float,
        help="Multiplier applied to the current genome count to extrapolate pan-genome size for the saturation "
        "estimate (e.g. 2.0 extrapolates to twice as many genomes). Default: 2.0.",
    )
    pan.add_argument(
        "--pca",
        dest="run_pca",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Run PCA on the gene presence/absence matrix to visualize genome clustering by gene content. Default: true.",
    )
    pan.add_argument(
        "--mds",
        dest="run_mds",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Run classical MDS/PCoA on genome-genome distances derived from the presence/absence matrix. Default: true.",
    )
    pan.add_argument(
        "--ordination-components",
        default=2,
        type=int,
        help="Number of components to retain for PCA/MDS. Default: 2.",
    )
    pan.add_argument(
        "--mds-metric",
        default="jaccard",
        choices=["jaccard", "hamming"],
        help="Distance metric used for MDS/PCoA between genomes. Default: jaccard.",
    )
    pan.add_argument("--heatmap-sample-frac", default=0.2, type=float, help="Random sampling fraction for Shell/Cloud orthogroups in the presence/absence heatmap. Default: 0.2.")
    pan.add_argument("--heatmap-core-cap", default=None, type=int, help="Maximum number of Core/SoftCore orthogroups shown in the heatmap (random sample if exceeded). Default: no cap.")
    pan.add_argument(
        "--plots",
        default="all",
        help="Which plots to generate: 'all', 'none', or a comma-separated subset of {curve,pie,freq,heatmap,private,pca,mds}. Default: all.",
    )
    pan.add_argument("--plot-format", default="png", choices=["png", "pdf", "svg"], help="Image format for generated plots. Default: png.")
    pan.add_argument(
        "-f",
        "--force",
        action="store_true",
        help="Overwrite existing output directory if it already exists.",
    )


def add_phylo_arguments(subparsers: argparse._SubParsersAction[argparse.ArgumentParser]) -> None:
    phylo = subparsers.add_parser(
        "phylo",
        help="Build a simple supermatrix species tree from single-copy core orthogroups.",
        description="Extract single-copy core orthogroup sequences, align each with mafft, trim with trimAl, "
        "concatenate the trimmed alignments into a supermatrix, and build a tree with FastTree.",
    )
    phylo.set_defaults(command="phylo")
    phylo.add_argument(
        "-i",
        "--input",
        required=True,
        type=Path,
        help="Path to orthogroups result (directory or file: Orthogroups.txt, Orthogroups.tsv, or two-column tsv).",
    )
    phylo.add_argument(
        "--fasta-dir",
        required=True,
        type=Path,
        help="Directory containing the original per-genome protein (or nucleotide) FASTA files referenced by the orthogroup file.",
    )
    phylo.add_argument(
        "-o",
        "--output-dir",
        required=True,
        type=Path,
        help="Directory to write phylogenetic analysis outputs (supermatrix.fasta, tree.nwk, partitions.txt, report.md, summary.json).",
    )
    phylo.add_argument(
        "--format",
        default="auto",
        choices=["auto", "txt", "nwnet_txt", "orthofinder_tsv", "two_column_tsv"],
        help="File format of the input. Default: auto.",
    )
    phylo.add_argument(
        "--genome-map",
        default=None,
        type=Path,
        help="Optional gene_id -> genome two-column TSV, overriding automatic genome inference.",
    )
    phylo.add_argument(
        "--genome-delimiter",
        default="_",
        help="Delimiter used to infer genome name from gene id prefix when --genome-map is not given "
        "(ignored for orthofinder_tsv format, where genome names come from column headers). Default: '_'.",
    )
    phylo.add_argument(
        "--core-threshold",
        default=0.99,
        type=float,
        help="Minimum genome presence ratio for Core classification, used to derive single-copy core orthogroups. Default: 0.99.",
    )
    phylo.add_argument(
        "--max-genes",
        default=None,
        type=int,
        help="Maximum number of single-copy core orthogroups to use for the supermatrix (random subsample if exceeded). Default: use all.",
    )
    phylo.add_argument(
        "--min-genes",
        default=4,
        type=int,
        help="Minimum number of usable single-copy core orthogroups required to build the supermatrix. Default: 4.",
    )
    phylo.add_argument(
        "--trimal-mode",
        default="automated1",
        choices=["automated1", "gappyout", "strict", "strictplus", "nogaps", "noallgaps"],
        help="trimAl trimming mode applied to each single-gene alignment. Default: automated1.",
    )
    phylo.add_argument("--mafft-bin", default="mafft", help="Path to the mafft executable, or bare command name if on PATH. Default: mafft.")
    phylo.add_argument("--trimal-bin", default="trimal", help="Path to the trimal executable, or bare command name if on PATH. Default: trimal.")
    phylo.add_argument("--fasttree-bin", default="FastTree", help="Path to the FastTree executable, or bare command name if on PATH. Default: FastTree.")
    phylo.add_argument("--threads", default=1, type=int, help="Threads passed to mafft for each single-gene alignment (mafft --thread). Default: 1.")
    phylo.add_argument("--jobs", default=1, type=int, help="Number of single-gene alignment/trimming jobs to run concurrently. Default: 1.")
    phylo.add_argument(
        "--keep-intermediates",
        dest="keep_intermediates",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Keep per-gene raw/aligned/trimmed FASTA files under <output-dir>/gene_alignments/ for QC. Default: true.",
    )
    phylo.add_argument("--seed", default=42, type=int, help="Random seed used when --max-genes triggers subsampling of single-copy core orthogroups. Default: 42.")
    phylo.add_argument(
        "-f",
        "--force",
        action="store_true",
        help="Overwrite existing output directory if it already exists.",
    )


def add_compare_arguments(subparsers: argparse._SubParsersAction[argparse.ArgumentParser]) -> None:
    compare = subparsers.add_parser(
        "compare",
        help="Compare two orthogroup clustering results (e.g. NWNet vs OrthoFinder).",
        description="Calculate partition agreement metrics (ARI, AMI, NMI, FMI, V-measure), Jaccard overlap, and detect split/merge events between two clustering outputs.",
    )
    compare.set_defaults(command="compare")
    compare.add_argument(
        "-a",
        "--input-a",
        required=True,
        type=Path,
        help="Path to first orthogroups result (directory or file: Orthogroups.txt, Orthogroups.tsv, or two-column tsv).",
    )
    compare.add_argument(
        "-b",
        "--input-b",
        required=True,
        type=Path,
        help="Path to second orthogroups result (directory or file: Orthogroups.txt, Orthogroups.tsv, or two-column tsv).",
    )
    compare.add_argument(
        "-o",
        "--output-dir",
        default=None,
        type=Path,
        help="Directory to write detailed comparison reports (report.md, summary.json, and tsv files). If omitted, summary is printed to terminal only.",
    )
    compare.add_argument(
        "--name-a",
        default="Dataset_A",
        help="Display name for dataset A. Default: Dataset_A.",
    )
    compare.add_argument(
        "--name-b",
        default="Dataset_B",
        help="Display name for dataset B. Default: Dataset_B.",
    )
    compare.add_argument(
        "--format-a",
        default="auto",
        choices=["auto", "txt", "nwnet_txt", "orthofinder_tsv", "two_column_tsv"],
        help="File format of dataset A. Default: auto.",
    )
    compare.add_argument(
        "--format-b",
        default="auto",
        choices=["auto", "txt", "nwnet_txt", "orthofinder_tsv", "two_column_tsv"],
        help="File format of dataset B. Default: auto.",
    )
    compare.add_argument(
        "--unassigned-mode",
        default="ignore",
        choices=["ignore", "singleton"],
        help="How to evaluate genes present in only one dataset. 'ignore' evaluates common intersection; 'singleton' treats unassigned genes as singletons. Default: ignore.",
    )
    compare.add_argument(
        "--min-split-genes",
        default=2,
        type=int,
        help="Minimum overlapping gene count to report a split or merge event component. Default: 2.",
    )
    compare.add_argument(
        "--min-split-ratio",
        default=0.1,
        type=float,
        help="Minimum overlapping fraction to report a split or merge event component. Default: 0.1.",
    )
    compare.add_argument(
        "-f",
        "--force",
        action="store_true",
        help="Overwrite existing output directory if it already exists.",
    )


def _validate_phylo_parameters(args: argparse.Namespace) -> None:
    """Validate numeric ranges for the phylo command's parameters."""
    _require_fraction(args.core_threshold, "--core-threshold")
    _require_positive_int(args.threads, "--threads")
    _require_positive_int(args.jobs, "--jobs")
    _require_positive_int(args.min_genes, "--min-genes")
    if args.max_genes is not None:
        _require_positive_int(args.max_genes, "--max-genes")
        if args.max_genes < args.min_genes:
            raise ValueError(
                f"--max-genes ({args.max_genes}) must be >= --min-genes ({args.min_genes})."
            )


def phylo_parameters_from_args(args: argparse.Namespace) -> PhyloParameters:
    _validate_phylo_parameters(args)
    return PhyloParameters(
        input=args.input,
        fasta_dir=args.fasta_dir,
        output_dir=args.output_dir,
        format=args.format,
        genome_map=args.genome_map,
        genome_delimiter=args.genome_delimiter,
        core_threshold=args.core_threshold,
        max_genes=args.max_genes,
        min_genes=args.min_genes,
        trimal_mode=args.trimal_mode,
        mafft_bin=args.mafft_bin,
        trimal_bin=args.trimal_bin,
        fasttree_bin=args.fasttree_bin,
        threads=args.threads,
        jobs=args.jobs,
        keep_intermediates=args.keep_intermediates,
        seed=args.seed,
        force=args.force,
    )


def _validate_pan_parameters(args: argparse.Namespace) -> None:
    """Validate numeric ranges for the pan command's parameters."""
    if not (1.0 >= args.core_threshold >= args.softcore_threshold >= args.shell_threshold >= 0.0):
        raise ValueError(
            "thresholds must satisfy "
            f"1.0 >= --core-threshold ({args.core_threshold}) >= --softcore-threshold ({args.softcore_threshold}) "
            f">= --shell-threshold ({args.shell_threshold}) >= 0.0."
        )
    _require_positive_int(args.curve_permutations, "--curve-permutations")
    _require_positive_int(args.bootstrap_n, "--bootstrap-n")
    _require_positive_int(args.ordination_components, "--ordination-components")
    if args.extrapolation_factor < 1.0:
        raise ValueError(f"--extrapolation-factor must be at least 1; got {args.extrapolation_factor}.")
    if not (0.0 < args.heatmap_sample_frac <= 1.0):
        raise ValueError(
            f"--heatmap-sample-frac must be greater than 0 and at most 1; got {args.heatmap_sample_frac}."
        )
    if args.heatmap_core_cap is not None and args.heatmap_core_cap < 0:
        raise ValueError(f"--heatmap-core-cap must be non-negative; got {args.heatmap_core_cap}.")


def pan_parameters_from_args(args: argparse.Namespace) -> PanParameters:
    _validate_pan_parameters(args)
    return PanParameters(
        input=args.input,
        output_dir=args.output_dir,
        format=args.format,
        genome_map=args.genome_map,
        genome_delimiter=args.genome_delimiter,
        core_threshold=args.core_threshold,
        softcore_threshold=args.softcore_threshold,
        shell_threshold=args.shell_threshold,
        curve_permutations=args.curve_permutations,
        seed=args.seed,
        fit_heaps=args.fit_heaps,
        fit_core_decay=args.fit_core_decay,
        bootstrap_saturation=args.bootstrap_saturation,
        bootstrap_n=args.bootstrap_n,
        extrapolation_factor=args.extrapolation_factor,
        run_pca=args.run_pca,
        run_mds=args.run_mds,
        ordination_components=args.ordination_components,
        mds_metric=args.mds_metric,
        heatmap_sample_frac=args.heatmap_sample_frac,
        heatmap_core_cap=args.heatmap_core_cap,
        plots=args.plots,
        plot_format=args.plot_format,
        force=args.force,
    )


def _validate_compare_parameters(args: argparse.Namespace) -> None:
    """Validate numeric ranges for the compare command's parameters."""
    _require_positive_int(args.min_split_genes, "--min-split-genes")
    _require_fraction(args.min_split_ratio, "--min-split-ratio")


def compare_parameters_from_args(args: argparse.Namespace) -> CompareParameters:
    _validate_compare_parameters(args)
    return CompareParameters(
        input_a=args.input_a,
        input_b=args.input_b,
        output_dir=args.output_dir,
        name_a=args.name_a,
        name_b=args.name_b,
        format_a=args.format_a,
        format_b=args.format_b,
        unassigned_mode=args.unassigned_mode,
        min_split_genes=args.min_split_genes,
        min_split_ratio=args.min_split_ratio,
        force=args.force,
    )


def _require_positive_int(value: int, option: str) -> None:
    if value < 1:
        raise ValueError(f"{option} must be at least 1; got {value}.")


def _require_fraction(value: float, option: str) -> None:
    if not (0.0 <= value <= 1.0):
        raise ValueError(f"{option} must be between 0 and 1; got {value}.")


def _validate_run_parameters(args: argparse.Namespace) -> None:
    """Validate numeric ranges for the run command's parameters."""
    _require_positive_int(args.threads, "--threads")
    _require_positive_int(args.max_target_seqs, "--max-target-seqs")
    if args.k is not None:
        _require_positive_int(args.k, "--k")
    if args.rbh_parallel_jobs is not None:
        _require_positive_int(args.rbh_parallel_jobs, "--rbh-parallel-jobs")
    _require_positive_int(args.min_cc_size_for_representatives, "--min-cc-size-for-representatives")
    _require_positive_int(args.min_cc_size_for_adaptive_mcl, "--min-cc-size-for-adaptive-mcl")
    _require_positive_int(args.max_meta_component_protein_count, "--max-meta-component-protein-count")
    if args.skip_largest_meta_components < 0:
        raise ValueError(
            f"--skip-largest-meta-components must be non-negative; got {args.skip_largest_meta_components}."
        )
    if args.min_weight < 0.0:
        # Weights are not necessarily normalized (bitscore/evalue weighting), so only
        # non-negativity can be required here.
        raise ValueError(f"--min-weight must be non-negative; got {args.min_weight}.")
    if not (0.0 < args.cross_cc_weight_discount <= 1.0):
        raise ValueError(
            f"--cross-cc-weight-discount must be greater than 0 and at most 1; got {args.cross_cc_weight_discount}."
        )
    _require_fraction(args.modularity_threshold, "--modularity-threshold")
    if args.copy_number_threshold <= 1.0:
        raise ValueError(f"--copy-number-threshold must be greater than 1; got {args.copy_number_threshold}.")
    _require_fraction(args.genome_coverage_threshold, "--genome-coverage-threshold")
    _require_fraction(args.single_copy_threshold, "--single-copy-threshold")
    _require_fraction(args.post_mcl_min_connectivity, "--post-mcl-min-connectivity")
    _require_fraction(args.post_mcl_min_genome_jaccard, "--post-mcl-min-genome-jaccard")
    _require_fraction(args.softcore_coverage_threshold, "--softcore-coverage-threshold")
    _require_fraction(args.softcore_single_copy_threshold, "--softcore-single-copy-threshold")
    if args.softcore_max_evalue <= 0.0:
        raise ValueError(f"--softcore-max-evalue must be positive; got {args.softcore_max_evalue}.")
    if not (0.0 <= args.min_identity <= 100.0):
        raise ValueError(f"--min-identity must be between 0 and 100; got {args.min_identity}.")
    if not (0.0 <= args.min_coverage <= 1.0):
        raise ValueError(f"--min-coverage must be between 0 and 1; got {args.min_coverage}.")
    if not (0.0 <= args.p <= 1.0):
        raise ValueError(f"--p must be between 0 and 1; got {args.p}.")
    if args.max_evalue <= 0.0:
        raise ValueError(f"--max-evalue must be positive; got {args.max_evalue}.")
    if args.inflation < 1.0:
        raise ValueError(f"--inflation must be at least 1.0; got {args.inflation}.")
    if args.inflation_min < 1.0:
        raise ValueError(f"--inflation-min must be at least 1.0; got {args.inflation_min}.")
    if args.inflation_max < args.inflation_min:
        raise ValueError(
            f"--inflation-max ({args.inflation_max}) must be >= --inflation-min ({args.inflation_min})."
        )
    if not (0.0 <= args.softcore_min_identity <= 100.0):
        raise ValueError(f"--softcore-min-identity must be between 0 and 100; got {args.softcore_min_identity}.")
    if not (0.0 <= args.softcore_min_coverage <= 1.0):
        raise ValueError(f"--softcore-min-coverage must be between 0 and 1; got {args.softcore_min_coverage}.")
    if args.min_representatives < 1:
        raise ValueError(f"--min-representatives must be at least 1; got {args.min_representatives}.")
    if args.max_representatives < args.min_representatives:
        raise ValueError(
            f"--max-representatives ({args.max_representatives}) must be >= "
            f"--min-representatives ({args.min_representatives})."
        )


def pipeline_parameters_from_args(args: argparse.Namespace) -> PipelineParameters:
    _validate_run_parameters(args)
    return PipelineParameters(
        input_dir=args.input_dir,
        output_dir=args.output_dir,
        align_method=args.align_method,
        diamond_mode=args.diamond_mode,
        max_target_seqs=args.max_target_seqs,
        threads=args.threads,
        k=args.k,
        p=args.p,
        seed=args.seed,
        min_identity=args.min_identity,
        min_coverage=args.min_coverage,
        max_evalue=args.max_evalue,
        weighting=args.weighting,
        force=args.force,
        unassigned_makeup=args.unassigned_makeup,
        network_method=args.network_method,
        rbh_parallel_jobs=max(1, args.rbh_parallel_jobs) if args.rbh_parallel_jobs is not None else None,
        min_weight=args.min_weight,
        min_cc_size_for_representatives=args.min_cc_size_for_representatives,
        min_representatives=args.min_representatives,
        max_representatives=args.max_representatives,
        skip_largest_meta_components=args.skip_largest_meta_components,
        max_meta_component_protein_count=args.max_meta_component_protein_count,
        cross_cc_weight_discount=args.cross_cc_weight_discount,
        jaccard_update=args.jaccard_update,
        keep_original_ids=args.keep_original_ids,
        mcl_mode=args.mcl_mode,
        mcl_executable=args.mcl_executable,
        inflation=args.inflation,
        min_cc_size_for_adaptive_mcl=args.min_cc_size_for_adaptive_mcl,
        modularity_threshold=args.modularity_threshold,
        inflation_min=args.inflation_min,
        inflation_max=args.inflation_max,
        genome_coverage_threshold=args.genome_coverage_threshold,
        single_copy_threshold=args.single_copy_threshold,
        copy_number_threshold=args.copy_number_threshold,
        post_mcl_refinement=args.post_mcl_refinement,
        post_mcl_min_connectivity=args.post_mcl_min_connectivity,
        post_mcl_min_genome_jaccard=args.post_mcl_min_genome_jaccard,
        benchmark_export=args.benchmark_export,
        softcore_rescue=args.softcore_rescue,
        softcore_coverage_threshold=args.softcore_coverage_threshold,
        softcore_single_copy_threshold=args.softcore_single_copy_threshold,
        softcore_min_identity=args.softcore_min_identity,
        softcore_min_coverage=args.softcore_min_coverage,
        softcore_max_evalue=args.softcore_max_evalue,
        clean_intermediates=args.clean_intermediates,
    )


def intermediates_dir(parameters: PipelineParameters) -> Path:
    return parameters.output_dir / "intermediates"


def parse_network_method(value: str) -> str:
    normalized = value.lower()
    if normalized == "gbr":
        return "GBR"
    if normalized == "gbr_mad":
        return "GBR_MAD"
    if normalized == "rbh":
        return "RBH"
    if normalized == "cutoff":
        return normalized
    raise argparse.ArgumentTypeError("network method must be one of: RBH, cutoff, GBR, GBR_MAD")


def mcl_parameters(parameters: PipelineParameters) -> MclParameters:
    intermediate_root = intermediates_dir(parameters)
    return MclParameters(
        input_network=intermediate_root / "network_optimization" / "optimized_network.tsv",
        output_dir=intermediate_root / "mcl",
        mcl_mode=parameters.mcl_mode,
        mcl_executable=parameters.mcl_executable,
        inflation=parameters.inflation,
        min_cc_size_for_adaptive_mcl=parameters.min_cc_size_for_adaptive_mcl,
        modularity_threshold=parameters.modularity_threshold,
        inflation_min=parameters.inflation_min,
        inflation_max=parameters.inflation_max,
        proteins_tsv=intermediate_root / "mappings" / "proteins.tsv",
        genome_coverage_threshold=parameters.genome_coverage_threshold,
        single_copy_threshold=parameters.single_copy_threshold,
        copy_number_threshold=parameters.copy_number_threshold,
        post_mcl_refinement=parameters.post_mcl_refinement,
        post_mcl_min_connectivity=parameters.post_mcl_min_connectivity,
        post_mcl_min_genome_jaccard=parameters.post_mcl_min_genome_jaccard,
        threads=parameters.threads,
        seed=parameters.seed,
        force=parameters.force,
    )


def orthogroup_parameters(parameters: PipelineParameters) -> OrthogroupParameters:
    intermediate_root = intermediates_dir(parameters)
    return OrthogroupParameters(
        clusters_tsv=intermediate_root / "mcl" / parameters.mcl_mode / "clusters.tsv",
        genomes_tsv=intermediate_root / "mappings" / "genomes.tsv",
        proteins_tsv=intermediate_root / "mappings" / "proteins.tsv",
        output_dir=parameters.output_dir / "Orthogroups",
        sequence_fasta=intermediate_root / "mappings" / "protein_sequences.faa",
        align_method=parameters.align_method,
        diamond_mode=parameters.diamond_mode,
        max_target_seqs=parameters.max_target_seqs,
        threads=parameters.threads,
        benchmark_export=parameters.benchmark_export,
        softcore_rescue=parameters.softcore_rescue,
        softcore_coverage_threshold=parameters.softcore_coverage_threshold,
        softcore_single_copy_threshold=parameters.softcore_single_copy_threshold,
        softcore_min_identity=parameters.softcore_min_identity,
        softcore_min_coverage=parameters.softcore_min_coverage,
        softcore_max_evalue=parameters.softcore_max_evalue,
    )


def initial_parameters(parameters: PipelineParameters) -> InitialNetworkParameters:
    return InitialNetworkParameters(
        input_dir=parameters.input_dir,
        keep_original_ids=parameters.keep_original_ids,
        output_dir=intermediates_dir(parameters),
        align_method=parameters.align_method,
        diamond_mode=parameters.diamond_mode,
        max_target_seqs=parameters.max_target_seqs,
        threads=parameters.threads,
        k=parameters.k,
        p=parameters.p,
        seed=parameters.seed,
        min_identity=parameters.min_identity,
        min_coverage=parameters.min_coverage,
        max_evalue=parameters.max_evalue,
        weighting=parameters.weighting,
        force=parameters.force,
        unassigned_makeup=parameters.unassigned_makeup,
    )


def network_optimization_parameters(parameters: PipelineParameters) -> NetworkOptimizationParameters:
    intermediate_root = intermediates_dir(parameters)
    return NetworkOptimizationParameters(
        input_network=intermediate_root / "initial_network" / "initial_protein_network.tsv",
        proteins_tsv=intermediate_root / "mappings" / "proteins.tsv",
        sequence_fasta=intermediate_root / "mappings" / "protein_sequences.faa",
        output_dir=intermediate_root / "network_optimization",
        alignments_dir=intermediate_root / "alignments",
        comparison_jobs_tsv=intermediate_root / "manifests" / "comparison_jobs.tsv",
        align_method=parameters.align_method,
        diamond_mode=parameters.diamond_mode,
        max_target_seqs=parameters.max_target_seqs,
        threads=parameters.threads,
        network_method=parameters.network_method,
        rbh_parallel_jobs=parameters.rbh_parallel_jobs,
        min_weight=parameters.min_weight,
        min_cc_size_for_representatives=parameters.min_cc_size_for_representatives,
        min_representatives=parameters.min_representatives,
        max_representatives=parameters.max_representatives,
        skip_largest_meta_components=parameters.skip_largest_meta_components,
        max_meta_component_protein_count=parameters.max_meta_component_protein_count,
        cross_cc_weight_discount=parameters.cross_cc_weight_discount,
        jaccard_update=parameters.jaccard_update,
        min_identity=parameters.min_identity,
        min_coverage=parameters.min_coverage,
        max_evalue=parameters.max_evalue,
        weighting=parameters.weighting,
        force=parameters.force,
    )
