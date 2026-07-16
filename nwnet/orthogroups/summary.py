from __future__ import annotations

from dataclasses import dataclass

from .loader import GenomeInfo, ProteinInfo


@dataclass(frozen=True, slots=True)
class OrthogroupRecord:
    og_id: str
    original_cluster_id: int
    protein_indices: list[int]


def build_orthogroups(clusters: dict[int, list[int]]) -> list[OrthogroupRecord]:
    ordered = sorted(clusters.items(), key=lambda item: (-len(item[1]), item[0]))
    return [
        OrthogroupRecord(f"OG{rank:07d}", cluster_id, sorted(members))
        for rank, (cluster_id, members) in enumerate(ordered)
    ]


def sort_members_by_genome(og: OrthogroupRecord, proteins: dict[int, ProteinInfo]) -> list[int]:
    return sorted(og.protein_indices, key=lambda index: (proteins[index].genome_index, proteins[index].protein_index))


def gene_counts_by_genome(og: OrthogroupRecord, genomes: list[GenomeInfo], proteins: dict[int, ProteinInfo]) -> dict[int, int]:
    counts = {genome.genome_index: 0 for genome in genomes}
    for protein_index in og.protein_indices:
        counts[proteins[protein_index].genome_index] += 1
    return counts


def classify_presence(presence_ratio: float) -> str:
    if presence_ratio >= 0.99:
        return "Core"
    if presence_ratio >= 0.95:
        return "SoftCore"
    if presence_ratio >= 0.15:
        return "Shell"
    return "Cloud"


def summary_counts(orthogroups: list[OrthogroupRecord], genomes: list[GenomeInfo], proteins: dict[int, ProteinInfo]) -> dict[str, int]:
    counts = {"Core": 0, "SoftCore": 0, "Shell": 0, "Cloud": 0}
    total_genomes = len(genomes)
    for og in orthogroups:
        per_genome = gene_counts_by_genome(og, genomes, proteins)
        presence_ratio = sum(1 for count in per_genome.values() if count > 0) / total_genomes if total_genomes else 0
        counts[classify_presence(presence_ratio)] += 1
    return counts


def singlecopy_orthogroups(orthogroups: list[OrthogroupRecord], genomes: list[GenomeInfo], proteins: dict[int, ProteinInfo]) -> list[OrthogroupRecord]:
    result: list[OrthogroupRecord] = []
    for og in orthogroups:
        counts = gene_counts_by_genome(og, genomes, proteins)
        if all(count == 1 for count in counts.values()):
            result.append(og)
    return result
