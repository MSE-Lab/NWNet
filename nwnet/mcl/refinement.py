from __future__ import annotations

import csv
from dataclasses import dataclass
from math import sqrt
from pathlib import Path
from typing import Sequence

from nwnet.core.io_utils import ensure_dir


@dataclass(slots=True)
class MergeRecord:
    cc_id: int
    cluster_a: int
    cluster_b: int
    size_a: int
    size_b: int
    connectivity: float
    genome_jaccard: float
    reason: str


def refine_subclusters(
    cc_id: int,
    subclusters: list[list[int]],
    edges: Sequence[tuple[int, int, float]],
    protein_to_genome: Sequence[int] | None = None,
    min_connectivity: float = 0.5,
    min_genome_jaccard: float = 0.8,
) -> tuple[list[list[int]], list[MergeRecord]]:
    """Refine MCL subclusters within a single connected component (CC).

    If MCL splits a CC into subclusters that exhibit very high inter-cluster connectivity
    or complementary/overlapping single-copy patterns without genuine biological separation,
    this function merges them back.
    """
    if len(subclusters) <= 1:
        return subclusters, []

    node_to_cluster = {}
    for cluster_idx, cluster in enumerate(subclusters):
        for node in cluster:
            node_to_cluster[node] = cluster_idx

    k = len(subclusters)
    inter_weights: dict[tuple[int, int], float] = {}
    intra_weights: list[float] = [0.0] * k

    for u, v, w in edges:
        c_u = node_to_cluster.get(u)
        c_v = node_to_cluster.get(v)
        if c_u is None or c_v is None:
            continue
        if c_u == c_v:
            intra_weights[c_u] += w
        else:
            pair = (min(c_u, c_v), max(c_u, c_v))
            inter_weights[pair] = inter_weights.get(pair, 0.0) + w

    # Compute genome coverage sets for each subcluster if genome mapping is available
    cluster_genomes: list[set[int]] = []
    if protein_to_genome:
        for cluster in subclusters:
            gset = set()
            for node in cluster:
                if node < len(protein_to_genome) and protein_to_genome[node] >= 0:
                    gset.add(protein_to_genome[node])
            cluster_genomes.append(gset)

    # Union-Find data structure for merging subclusters
    parent = list(range(k))

    def find(i: int) -> int:
        path = []
        while parent[i] != i:
            path.append(i)
            i = parent[i]
        for node in path:
            parent[node] = i
        return i

    def union(i: int, j: int) -> None:
        root_i = find(i)
        root_j = find(j)
        if root_i != root_j:
            parent[root_i] = root_j

    merges: list[MergeRecord] = []

    # Evaluate all pairs with inter-cluster edges
    for (i, j), inter_w in inter_weights.items():
        w_i = intra_weights[i]
        w_j = intra_weights[j]
        # Geometric mean connectivity
        denom = sqrt(max(w_i, 1e-6) * max(w_j, 1e-6))
        connectivity = inter_w / denom if denom > 0 else 0.0

        genome_jaccard = 0.0
        if cluster_genomes:
            g_i = cluster_genomes[i]
            g_j = cluster_genomes[j]
            union_len = len(g_i | g_j)
            inter_len = len(g_i & g_j)
            genome_jaccard = (inter_len / union_len) if union_len > 0 else 0.0

        should_merge = False
        reason = ""

        # Condition 1: High topological connectivity (MCL mechanistically cut a bottleneck in a single entity)
        if connectivity >= min_connectivity:
            should_merge = True
            reason = f"high_connectivity (conn={connectivity:.3f} >= {min_connectivity})"
        # Condition 2: High genome overlap with high connectivity fallback
        elif min_genome_jaccard > 0 and genome_jaccard >= min_genome_jaccard and connectivity >= (min_connectivity * 0.5):
            should_merge = True
            reason = f"genome_overlap_connectivity (jaccard={genome_jaccard:.3f}, conn={connectivity:.3f})"

        if should_merge:
            union(i, j)
            merges.append(
                MergeRecord(
                    cc_id=cc_id,
                    cluster_a=i,
                    cluster_b=j,
                    size_a=len(subclusters[i]),
                    size_b=len(subclusters[j]),
                    connectivity=connectivity,
                    genome_jaccard=genome_jaccard,
                    reason=reason,
                )
            )

    if not merges:
        return subclusters, []

    # Group merged clusters
    merged_groups: dict[int, list[int]] = {}
    for idx, cluster in enumerate(subclusters):
        root = find(idx)
        merged_groups.setdefault(root, []).extend(cluster)

    refined_clusters = [sorted(nodes) for nodes in merged_groups.values()]
    refined_clusters.sort(key=lambda item: (-len(item), min(item)))
    return refined_clusters, merges


def write_merge_records(path: Path, records: Sequence[MergeRecord]) -> None:
    ensure_dir(path.parent)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "cc_id",
                "cluster_a",
                "cluster_b",
                "size_a",
                "size_b",
                "connectivity",
                "genome_jaccard",
                "reason",
            ]
        )
        for r in records:
            writer.writerow(
                [
                    r.cc_id,
                    r.cluster_a,
                    r.cluster_b,
                    r.size_a,
                    r.size_b,
                    f"{r.connectivity:.4f}",
                    f"{r.genome_jaccard:.4f}",
                    r.reason,
                ]
            )
