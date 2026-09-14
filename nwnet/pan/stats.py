from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, field

from nwnet.pan.loader import PanGenomeData


@dataclass(slots=True)
class ClusterClassification:
    core: list[str] = field(default_factory=list)
    softcore: list[str] = field(default_factory=list)
    shell: list[str] = field(default_factory=list)
    cloud: list[str] = field(default_factory=list)
    _category_map: dict[str, str] | None = field(default=None, repr=False, compare=False)

    def _build_category_map(self) -> dict[str, str]:
        mapping: dict[str, str] = {}
        for cat, ids in (
            ("Core", self.core),
            ("SoftCore", self.softcore),
            ("Shell", self.shell),
            ("Cloud", self.cloud),
        ):
            for cid in ids:
                mapping[cid] = cat
        return mapping

    def category_of(self, cluster_id: str) -> str | None:
        if self._category_map is None:
            self._category_map = self._build_category_map()
        return self._category_map.get(cluster_id)


@dataclass(slots=True)
class GenomeStats:
    genome: str
    total_genes: int
    orthogroup_count: int
    private_genes: int
    private_orthogroups: int


@dataclass(slots=True)
class PanStatsResult:
    genomes: list[str]
    total_clusters: int
    total_genes: int
    presence_matrix: dict[str, dict[str, int]]  # cluster_id -> genome -> count
    presence_ratio: dict[str, float]
    classification: ClusterClassification
    single_copy_core: list[str]
    genome_stats: list[GenomeStats]
    size_distribution: dict[str, int]
    singleton_count: int
    core_threshold: float
    softcore_threshold: float
    shell_threshold: float


def build_presence_matrix(data: PanGenomeData) -> dict[str, dict[str, int]]:
    matrix: dict[str, dict[str, int]] = {}
    for cid, genes in data.cluster_set.clusters.items():
        per_genome: dict[str, int] = defaultdict(int)
        for gene in genes:
            genome = data.gene_to_genome.get(gene)
            if genome is not None:
                per_genome[genome] += 1
        matrix[cid] = dict(per_genome)
    return matrix


def classify_clusters(
    presence_matrix: dict[str, dict[str, int]],
    total_genomes: int,
    core_threshold: float = 0.99,
    softcore_threshold: float = 0.95,
    shell_threshold: float = 0.15,
) -> tuple[dict[str, float], ClusterClassification]:
    presence_ratio: dict[str, float] = {}
    classification = ClusterClassification()
    for cid, per_genome in presence_matrix.items():
        present = sum(1 for c in per_genome.values() if c > 0)
        ratio = present / total_genomes if total_genomes else 0.0
        presence_ratio[cid] = ratio
        if ratio >= core_threshold:
            classification.core.append(cid)
        elif ratio >= softcore_threshold:
            classification.softcore.append(cid)
        elif ratio >= shell_threshold:
            classification.shell.append(cid)
        else:
            classification.cloud.append(cid)
    return presence_ratio, classification


def find_single_copy_core(presence_matrix: dict[str, dict[str, int]], core_ids: list[str], genomes: list[str]) -> list[str]:
    result = []
    for cid in core_ids:
        per_genome = presence_matrix.get(cid, {})
        if all(per_genome.get(g, 0) == 1 for g in genomes):
            result.append(cid)
    return result


def compute_genome_stats(data: PanGenomeData, presence_matrix: dict[str, dict[str, int]]) -> list[GenomeStats]:
    genome_gene_count: Counter[str] = Counter(data.gene_to_genome.values())
    genome_og_count: Counter[str] = Counter()
    private_genes: Counter[str] = Counter()
    private_ogs: Counter[str] = Counter()

    for cid, per_genome in presence_matrix.items():
        present_genomes = [g for g, c in per_genome.items() if c > 0]
        for g in present_genomes:
            genome_og_count[g] += 1
        if len(present_genomes) == 1:
            only_genome = present_genomes[0]
            private_ogs[only_genome] += 1
            private_genes[only_genome] += per_genome[only_genome]

    stats = []
    for genome in sorted(data.genomes):
        stats.append(
            GenomeStats(
                genome=genome,
                total_genes=genome_gene_count.get(genome, 0),
                orthogroup_count=genome_og_count.get(genome, 0),
                private_genes=private_genes.get(genome, 0),
                private_orthogroups=private_ogs.get(genome, 0),
            )
        )
    return stats


def compute_size_distribution(clusters: dict[str, list[str]]) -> tuple[dict[str, int], int]:
    bins = {"1 (singleton)": 0, "2-5": 0, "6-20": 0, "21-100": 0, ">100": 0}
    singleton_count = 0
    for genes in clusters.values():
        size = len(genes)
        if size == 1:
            bins["1 (singleton)"] += 1
            singleton_count += 1
        elif size <= 5:
            bins["2-5"] += 1
        elif size <= 20:
            bins["6-20"] += 1
        elif size <= 100:
            bins["21-100"] += 1
        else:
            bins[">100"] += 1
    return bins, singleton_count


def compute_pan_stats(
    data: PanGenomeData,
    core_threshold: float = 0.99,
    softcore_threshold: float = 0.95,
    shell_threshold: float = 0.15,
) -> PanStatsResult:
    genomes = sorted(data.genomes)
    presence_matrix = build_presence_matrix(data)
    presence_ratio, classification = classify_clusters(
        presence_matrix,
        total_genomes=len(genomes),
        core_threshold=core_threshold,
        softcore_threshold=softcore_threshold,
        shell_threshold=shell_threshold,
    )
    single_copy_core = find_single_copy_core(presence_matrix, classification.core, genomes)
    genome_stats = compute_genome_stats(data, presence_matrix)
    size_distribution, singleton_count = compute_size_distribution(data.cluster_set.clusters)

    return PanStatsResult(
        genomes=genomes,
        total_clusters=data.cluster_set.cluster_count,
        total_genes=data.cluster_set.gene_count,
        presence_matrix=presence_matrix,
        presence_ratio=presence_ratio,
        classification=classification,
        single_copy_core=single_copy_core,
        genome_stats=genome_stats,
        size_distribution=size_distribution,
        singleton_count=singleton_count,
        core_threshold=core_threshold,
        softcore_threshold=softcore_threshold,
        shell_threshold=shell_threshold,
    )
