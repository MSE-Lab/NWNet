from __future__ import annotations

from nwnet.core.io_utils import ensure_dir
from nwnet.core.progress import log, stage
from nwnet.parameters import OrthogroupParameters

from .benchmark import write_pairwise_benchmark
from .loader import read_cluster_members, read_genomes, read_proteins
from .rescue import rescue_softcore_clusters, write_softcore_rescued_tsv
from .summary import build_orthogroups
from .writer import (
    write_gene_count,
    write_orthogroups,
    write_output_stats,
    write_singlecopy,
    write_summary,
    write_unassigned,
)


def run_pipeline(parameters: OrthogroupParameters) -> dict[str, object]:
    stage("Stage 4: orthogroup output")
    log(f"Reading genomes: {parameters.genomes_tsv}")
    genomes = read_genomes(parameters.genomes_tsv)
    log(f"Genomes: {len(genomes)}")
    log(f"Reading proteins: {parameters.proteins_tsv}")
    proteins = read_proteins(parameters.proteins_tsv)
    log(f"Proteins: {len(proteins)}")
    log(f"Reading clusters: {parameters.clusters_tsv}")
    clusters = read_cluster_members(parameters.clusters_tsv)
    log(f"MCL clusters: {len(clusters)}")
    validate_clusters(clusters, proteins)

    rescued_records = []
    if parameters.softcore_rescue and parameters.sequence_fasta is not None and parameters.sequence_fasta.exists():
        rescue_dir = parameters.output_dir.parent / "intermediates" / "orthogroups" / "softcore_rescue"
        clusters, rescued_records = rescue_softcore_clusters(
            clusters=clusters,
            genomes=genomes,
            proteins=proteins,
            sequence_fasta=parameters.sequence_fasta,
            rescue_dir=rescue_dir,
            align_method=parameters.align_method,
            diamond_mode=parameters.diamond_mode,
            max_target_seqs=parameters.max_target_seqs,
            threads=parameters.threads,
            coverage_threshold=parameters.softcore_coverage_threshold,
            single_copy_threshold=parameters.softcore_single_copy_threshold,
            min_identity=parameters.softcore_min_identity,
            min_coverage=parameters.softcore_min_coverage,
            max_evalue=parameters.softcore_max_evalue,
        )

    proper_clusters = {cluster_id: members for cluster_id, members in clusters.items() if len(members) > 1}
    orthogroups = build_orthogroups(proper_clusters)
    assigned = {protein_index for members in proper_clusters.values() for protein_index in members}
    unassigned = sorted(set(proteins) - assigned)
    log(f"Orthogroups: {len(orthogroups)}")
    log(f"Unassigned genes: {len(unassigned)}")

    ensure_dir(parameters.output_dir)
    if rescued_records:
        write_softcore_rescued_tsv(parameters.output_dir / "SoftCore_Rescued.tsv", rescued_records)
    write_orthogroups(parameters.output_dir / "Orthogroups.txt", orthogroups, proteins)
    summary = write_summary(parameters.output_dir / "Summary.txt", orthogroups, genomes, proteins)
    singlecopy_count = write_singlecopy(parameters.output_dir / "Singlecopy.csv", orthogroups, genomes, proteins)
    write_unassigned(parameters.output_dir / "UnassignedGenes.txt", unassigned, proteins)
    write_gene_count(parameters.output_dir / "Orthogroups.GeneCount.tsv", orthogroups, genomes, proteins)

    benchmark_pair_count = 0
    if parameters.benchmark_export == "pairwise":
        log("Writing pairwise benchmark export")
        benchmark_pair_count = write_pairwise_benchmark(
            parameters.output_dir / "Benchmark" / "ortholog_pairs.tsv",
            orthogroups,
            proteins,
        )
        log(f"Benchmark pairs: {benchmark_pair_count}")

    write_output_stats(
        parameters.output_dir / "OutputStats.json",
        genome_count=len(genomes),
        protein_count=len(proteins),
        cluster_count=len(clusters),
        orthogroup_count=len(orthogroups),
        unassigned_count=len(unassigned),
        summary=summary,
        singlecopy_count=singlecopy_count,
        softcore_rescued_count=len(rescued_records),
        benchmark_export=parameters.benchmark_export,
        benchmark_pair_count=benchmark_pair_count,
    )
    log(f"Wrote Orthogroups directory: {parameters.output_dir}")

    return {
        "orthogroup_count": len(orthogroups),
        "unassigned_gene_count": len(unassigned),
        "singlecopy_orthogroup_count": singlecopy_count,
        "softcore_rescued_count": len(rescued_records),
        "benchmark_export": parameters.benchmark_export,
        "benchmark_pair_count": benchmark_pair_count,
    }


def validate_clusters(clusters: dict[int, list[int]], proteins: dict[int, object]) -> None:
    missing = sorted(
        protein_index
        for members in clusters.values()
        for protein_index in members
        if protein_index not in proteins
    )
    if missing:
        raise ValueError(f"Cluster file contains protein_index not found in proteins.tsv: {missing[:10]}")
