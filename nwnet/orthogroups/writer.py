from __future__ import annotations

import csv
from pathlib import Path

from nwnet.core.io_utils import ensure_dir, write_json, write_tsv

from .loader import GenomeInfo, ProteinInfo
from .summary import (
    OrthogroupRecord,
    gene_counts_by_genome,
    singlecopy_orthogroups,
    sort_members_by_genome,
    summary_counts,
)


def write_orthogroups(path: Path, orthogroups: list[OrthogroupRecord], proteins: dict[int, ProteinInfo]) -> None:
    ensure_dir(path.parent)
    with path.open("w", encoding="utf-8", newline="") as handle:
        for og in orthogroups:
            members = [proteins[index].protein_id for index in sort_members_by_genome(og, proteins)]
            handle.write(f"{og.og_id}: {' '.join(members)}\n")


def write_summary(path: Path, orthogroups: list[OrthogroupRecord], genomes: list[GenomeInfo], proteins: dict[int, ProteinInfo]) -> dict[str, int]:
    counts = summary_counts(orthogroups, genomes, proteins)
    rows = [
        ["Core", ">=99%", counts["Core"]],
        ["SoftCore", ">=95% and <99%", counts["SoftCore"]],
        ["Shell", ">=15% and <95%", counts["Shell"]],
        ["Cloud", "<15%", counts["Cloud"]],
    ]
    write_tsv(path, ["Type", "Coverage", "OrthogroupCount"], rows)
    return counts


def write_singlecopy(path: Path, orthogroups: list[OrthogroupRecord], genomes: list[GenomeInfo], proteins: dict[int, ProteinInfo]) -> int:
    rows: list[list[str]] = []
    genome_columns = [genome.genome_id for genome in genomes]
    for og in singlecopy_orthogroups(orthogroups, genomes, proteins):
        by_genome = {proteins[index].genome_index: proteins[index].protein_id for index in og.protein_indices}
        rows.append([og.og_id] + [by_genome[genome.genome_index] for genome in genomes])

    ensure_dir(path.parent)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Orthogroup"] + genome_columns)
        writer.writerows(rows)
    return len(rows)


def write_unassigned(path: Path, unassigned: list[int], proteins: dict[int, ProteinInfo]) -> None:
    ordered = sorted(unassigned, key=lambda index: (proteins[index].genome_index, proteins[index].protein_index))
    ensure_dir(path.parent)
    with path.open("w", encoding="utf-8", newline="") as handle:
        for protein_index in ordered:
            handle.write(proteins[protein_index].protein_id + "\n")


def write_gene_count(path: Path, orthogroups: list[OrthogroupRecord], genomes: list[GenomeInfo], proteins: dict[int, ProteinInfo]) -> None:
    rows = []
    for og in orthogroups:
        counts = gene_counts_by_genome(og, genomes, proteins)
        total = sum(counts.values())
        rows.append([og.og_id] + [counts[genome.genome_index] for genome in genomes] + [total])
    write_tsv(path, ["Orthogroup"] + [genome.genome_id for genome in genomes] + ["Total"], rows)


def write_output_stats(
    path: Path,
    genome_count: int,
    protein_count: int,
    cluster_count: int,
    orthogroup_count: int,
    unassigned_count: int,
    summary: dict[str, int],
    singlecopy_count: int,
    softcore_rescued_count: int,
    benchmark_export: str,
    benchmark_pair_count: int,
) -> None:
    write_json(
        path,
        {
            "genome_count": genome_count,
            "protein_count": protein_count,
            "mcl_cluster_count": cluster_count,
            "orthogroup_count": orthogroup_count,
            "unassigned_gene_count": unassigned_count,
            "core_orthogroup_count": summary["Core"],
            "softcore_orthogroup_count": summary["SoftCore"],
            "shell_orthogroup_count": summary["Shell"],
            "cloud_orthogroup_count": summary["Cloud"],
            "singlecopy_orthogroup_count": singlecopy_count,
            "softcore_rescued_count": softcore_rescued_count,
            "benchmark_export": benchmark_export,
            "benchmark_pair_count": benchmark_pair_count,
        },
    )

