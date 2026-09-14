from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path

from nwnet.compare.loader import ClusterSet
from nwnet.compare.metrics import (
    JaccardDistribution,
    MergeEvent,
    OgMatch,
    PartitionMetrics,
    SplitEvent,
    compute_jaccard_distribution,
    compute_og_matches,
    compute_partition_metrics,
    detect_merge_events,
    detect_split_events,
)


@dataclass(slots=True)
class ComparisonResult:
    name_a: str
    name_b: str
    source_a: str
    source_b: str
    total_genes_a: int
    total_genes_b: int
    total_clusters_a: int
    total_clusters_b: int
    common_genes_count: int
    unassigned_mode: str
    evaluated_genes_count: int
    partition_metrics: PartitionMetrics
    jaccard_a_to_b: JaccardDistribution
    jaccard_b_to_a: JaccardDistribution
    matches_a_to_b: list[OgMatch]
    matches_b_to_a: list[OgMatch]
    split_events: list[SplitEvent]
    merge_events: list[MergeEvent]


def run_comparison(
    set_a: ClusterSet,
    set_b: ClusterSet,
    unassigned_mode: str = "ignore",
    min_split_genes: int = 2,
    min_split_ratio: float = 0.1,
) -> ComparisonResult:
    genes_a = set(set_a.gene_to_cluster.keys())
    genes_b = set(set_b.gene_to_cluster.keys())
    common_genes = sorted(genes_a & genes_b)

    if unassigned_mode == "singleton":
        all_genes = sorted(genes_a | genes_b)
        evaluated_genes = all_genes
        labels_a: list[str] = [
            set_a.gene_to_cluster.get(g, f"__UNASSIGNED_A_{g}__") for g in all_genes
        ]
        labels_b: list[str] = [
            set_b.gene_to_cluster.get(g, f"__UNASSIGNED_B_{g}__") for g in all_genes
        ]
    else:  # "ignore" - evaluate on intersection of genes
        evaluated_genes = common_genes
        labels_a = [set_a.gene_to_cluster[g] for g in common_genes]
        labels_b = [set_b.gene_to_cluster[g] for g in common_genes]

    if not evaluated_genes:
        partition_metrics = PartitionMetrics(
            ari=0.0, ami=0.0, nmi=0.0, fmi=0.0,
            homogeneity=0.0, completeness=0.0, v_measure=0.0, mutual_info=0.0
        )
    else:
        partition_metrics = compute_partition_metrics(labels_a, labels_b)

    matches_a = compute_og_matches(set_a.clusters, set_b.clusters, set_b.gene_to_cluster)
    matches_b = compute_og_matches(set_b.clusters, set_a.clusters, set_a.gene_to_cluster)

    jaccard_a = compute_jaccard_distribution(matches_a)
    jaccard_b = compute_jaccard_distribution(matches_b)

    splits = detect_split_events(
        set_a.clusters,
        set_b.gene_to_cluster,
        min_split_genes=min_split_genes,
        min_split_ratio=min_split_ratio,
    )
    merges = detect_merge_events(
        set_a.clusters,
        set_a.gene_to_cluster,
        set_b.clusters,
        min_merge_genes=min_split_genes,
        min_merge_ratio=min_split_ratio,
    )

    return ComparisonResult(
        name_a=set_a.name,
        name_b=set_b.name,
        source_a=str(set_a.source_path or ""),
        source_b=str(set_b.source_path or ""),
        total_genes_a=set_a.gene_count,
        total_genes_b=set_b.gene_count,
        total_clusters_a=set_a.cluster_count,
        total_clusters_b=set_b.cluster_count,
        common_genes_count=len(common_genes),
        unassigned_mode=unassigned_mode,
        evaluated_genes_count=len(evaluated_genes),
        partition_metrics=partition_metrics,
        jaccard_a_to_b=jaccard_a,
        jaccard_b_to_a=jaccard_b,
        matches_a_to_b=matches_a,
        matches_b_to_a=matches_b,
        split_events=splits,
        merge_events=merges,
    )


def format_terminal_summary(res: ComparisonResult) -> str:
    pm = res.partition_metrics
    ja = res.jaccard_a_to_b
    lines = [
        "==================== Orthogroup Comparison Summary ====================",
        f"Dataset A ({res.name_a}): {res.total_genes_a:,} genes across {res.total_clusters_a:,} clusters",
        f"Dataset B ({res.name_b}): {res.total_genes_b:,} genes across {res.total_clusters_b:,} clusters",
        f"Common genes: {res.common_genes_count:,} | Evaluated genes ({res.unassigned_mode}): {res.evaluated_genes_count:,}",
        "",
        "[Partition Agreement Metrics]",
        f"  Adjusted Rand Index (ARI):            {pm.ari:.4f}",
        f"  Adjusted Mutual Information (AMI):    {pm.ami:.4f}",
        f"  Normalized Mutual Information (NMI):  {pm.nmi:.4f}",
        f"  Fowlkes-Mallows Index (FMI):          {pm.fmi:.4f}",
        f"  Homogeneity (B clusters pure w.r.t. A):  {pm.homogeneity:.4f}",
        f"  Completeness (A classes captured by B):  {pm.completeness:.4f}",
        f"  V-Measure:                            {pm.v_measure:.4f}",
        "  (A = Dataset A treated as reference classes, B = Dataset B treated as clusters)",
        "",
        f"[Cluster Overlap Distribution ({res.name_a} -> {res.name_b})]",
        f"  Exact Matches (Jaccard = 1.0):        {ja.exact_match_count:,} ({ja.exact_match_count / max(1, res.total_clusters_a) * 100:.1f}%)",
        f"  High Overlap (0.9 <= Jaccard < 1.0):  {ja.high_similarity_count:,} ({ja.high_similarity_count / max(1, res.total_clusters_a) * 100:.1f}%)",
        f"  Moderate Overlap (0.5 <= Jaccard < 0.9): {ja.moderate_similarity_count:,} ({ja.moderate_similarity_count / max(1, res.total_clusters_a) * 100:.1f}%)",
        f"  Low Overlap (0 < Jaccard < 0.5):      {ja.low_similarity_count:,} ({ja.low_similarity_count / max(1, res.total_clusters_a) * 100:.1f}%)",
        f"  Mean / Median Jaccard:                {ja.mean_jaccard:.4f} / {ja.median_jaccard:.4f}",
        "",
        "[Granularity / Topology Differences]",
        f"  Split Events ({res.name_a} split in {res.name_b}):   {len(res.split_events):,}",
        f"  Merge Events ({res.name_a} merged in {res.name_b}):  {len(res.merge_events):,}",
        "=======================================================================",
    ]
    return "\n".join(lines)


def generate_markdown_report(res: ComparisonResult) -> str:
    pm = res.partition_metrics
    ja = res.jaccard_a_to_b
    jb = res.jaccard_b_to_a

    lines = [
        "# Orthogroup Comparison Report",
        "",
        "## 1. Overview",
        "",
        "| Attribute | Dataset A | Dataset B |",
        "| :--- | :--- | :--- |",
        f"| **Name** | {res.name_a} | {res.name_b} |",
        f"| **Source File** | `{res.source_a}` | `{res.source_b}` |",
        f"| **Total Genes** | {res.total_genes_a:,} | {res.total_genes_b:,} |",
        f"| **Total Clusters (OGs)** | {res.total_clusters_a:,} | {res.total_clusters_b:,} |",
        "",
        f"- **Common Genes in both datasets**: {res.common_genes_count:,}",
        f"- **Evaluated Genes**: {res.evaluated_genes_count:,} (Mode: `{res.unassigned_mode}`)",
        "",
        "---",
        "",
        "## 2. Partition Similarity Metrics",
        "",
        "| Metric | Score | Description |",
        "| :--- | :--- | :--- |",
        f"| **Adjusted Rand Index (ARI)** | **{pm.ari:.4f}** | Pairwise cluster consistency adjusted for chance (-1.0 to 1.0) |",
        f"| **Adjusted Mutual Information (AMI)** | **{pm.ami:.4f}** | Information sharing adjusted for chance |",
        f"| **Normalized Mutual Information (NMI)** | {pm.nmi:.4f} | Normalized mutual information |",
        f"| **Fowlkes-Mallows Index (FMI)** | {pm.fmi:.4f} | Geometric mean of precision and recall |",
        f"| **Homogeneity** | {pm.homogeneity:.4f} | Each {res.name_b} cluster contains only members from a single {res.name_a} class (treating {res.name_a} as reference) |",
        f"| **Completeness** | {pm.completeness:.4f} | All members of a given {res.name_a} class fall into the same {res.name_b} cluster |",
        f"| **V-Measure** | {pm.v_measure:.4f} | Harmonic mean of homogeneity and completeness |",
        "",
        f"> Note: Homogeneity/Completeness treat {res.name_a} as the reference classes and {res.name_b} as the predicted clusters. "
        f"A high Completeness with lower Homogeneity typically indicates that multiple {res.name_a} OGs were merged into a single {res.name_b} OG "
        f"(see Merge Events below); the reverse pattern indicates {res.name_a} OGs being split apart in {res.name_b}.",
        "",
        "---",
        "",
        "## 3. Orthogroup Jaccard Overlap Distribution",
        "",
        f"### {res.name_a} compared against {res.name_b}",
        "",
        "| Jaccard Similarity Range | Count | Percentage |",
        "| :--- | :--- | :--- |",
        f"| Exact Match (`Jaccard = 1.0`) | {ja.exact_match_count:,} | {ja.exact_match_count / max(1, res.total_clusters_a) * 100:.2f}% |",
        f"| High Overlap (`0.9 <= Jaccard < 1.0`) | {ja.high_similarity_count:,} | {ja.high_similarity_count / max(1, res.total_clusters_a) * 100:.2f}% |",
        f"| Moderate Overlap (`0.5 <= Jaccard < 0.9`) | {ja.moderate_similarity_count:,} | {ja.moderate_similarity_count / max(1, res.total_clusters_a) * 100:.2f}% |",
        f"| Low Overlap (`0.0 < Jaccard < 0.5`) | {ja.low_similarity_count:,} | {ja.low_similarity_count / max(1, res.total_clusters_a) * 100:.2f}% |",
        f"| No Overlap (`Jaccard = 0.0`) | {ja.no_match_count:,} | {ja.no_match_count / max(1, res.total_clusters_a) * 100:.2f}% |",
        f"| **Mean Jaccard** | **{ja.mean_jaccard:.4f}** | - |",
        f"| **Median Jaccard** | **{ja.median_jaccard:.4f}** | - |",
        "",
        f"### {res.name_b} compared against {res.name_a}",
        "",
        "| Jaccard Similarity Range | Count | Percentage |",
        "| :--- | :--- | :--- |",
        f"| Exact Match (`Jaccard = 1.0`) | {jb.exact_match_count:,} | {jb.exact_match_count / max(1, res.total_clusters_b) * 100:.2f}% |",
        f"| High Overlap (`0.9 <= Jaccard < 1.0`) | {jb.high_similarity_count:,} | {jb.high_similarity_count / max(1, res.total_clusters_b) * 100:.2f}% |",
        f"| Moderate Overlap (`0.5 <= Jaccard < 0.9`) | {jb.moderate_similarity_count:,} | {jb.moderate_similarity_count / max(1, res.total_clusters_b) * 100:.2f}% |",
        f"| Low Overlap (`0.0 < Jaccard < 0.5`) | {jb.low_similarity_count:,} | {jb.low_similarity_count / max(1, res.total_clusters_b) * 100:.2f}% |",
        f"| No Overlap (`Jaccard = 0.0`) | {jb.no_match_count:,} | {jb.no_match_count / max(1, res.total_clusters_b) * 100:.2f}% |",
        f"| **Mean Jaccard** | **{jb.mean_jaccard:.4f}** | - |",
        f"| **Median Jaccard** | **{jb.median_jaccard:.4f}** | - |",
        "",
        "---",
        "",
        "## 4. Top Split & Merge Events",
        "",
        f"- **Total Split Events ({res.name_a} split into multiple {res.name_b} OGs)**: {len(res.split_events):,}",
        f"- **Total Merge Events ({res.name_a} OGs fused into single {res.name_b} OG)**: {len(res.merge_events):,}",
        "",
    ]

    if res.split_events:
        lines.append(f"### Example Split Events ({res.name_a} -> {res.name_b})")
        lines.append("")
        lines.append(f"| {res.name_a} OG | Size | Partitioned Into ({res.name_b} OG : Count : Fraction) |")
        lines.append("| :--- | :--- | :--- |")
        for s in res.split_events[:10]:
            parts_str = ", ".join(f"`{t[0]}` ({t[1]}g, {t[2]*100:.1f}%)" for t in s.target_ogs)
            lines.append(f"| `{s.source_og}` | {s.source_size} | {parts_str} |")
        lines.append("")

    if res.merge_events:
        lines.append(f"### Example Merge Events ({res.name_b} <- {res.name_a})")
        lines.append("")
        lines.append(f"| {res.name_b} Target OG | Target Size | Composed Of ({res.name_a} OG : Count : Fraction) |")
        lines.append("| :--- | :--- | :--- |")
        for m in res.merge_events[:10]:
            sources_str = ", ".join(f"`{s[0]}` ({s[1]}g, {s[2]*100:.1f}%)" for s in m.source_ogs)
            lines.append(f"| `{m.target_og}` | {m.target_size} | {sources_str} |")
        lines.append("")

    return "\n".join(lines)


def write_comparison_reports(res: ComparisonResult, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)

    # 1. Markdown report
    md_content = generate_markdown_report(res)
    (output_dir / "report.md").write_text(md_content, encoding="utf-8")

    # 2. JSON summary
    summary_dict = {
        "dataset_a": {
            "name": res.name_a,
            "source": res.source_a,
            "genes": res.total_genes_a,
            "clusters": res.total_clusters_a,
        },
        "dataset_b": {
            "name": res.name_b,
            "source": res.source_b,
            "genes": res.total_genes_b,
            "clusters": res.total_clusters_b,
        },
        "common_genes": res.common_genes_count,
        "evaluated_genes": res.evaluated_genes_count,
        "unassigned_mode": res.unassigned_mode,
        "partition_metrics": asdict(res.partition_metrics),
        "jaccard_a_to_b": asdict(res.jaccard_a_to_b),
        "jaccard_b_to_a": asdict(res.jaccard_b_to_a),
        "split_event_count": len(res.split_events),
        "merge_event_count": len(res.merge_events),
    }
    with (output_dir / "summary.json").open("w", encoding="utf-8") as fh:
        json.dump(summary_dict, fh, indent=2)

    # 3. OG matches TSV
    with (output_dir / "og_matches_a_to_b.tsv").open("w", encoding="utf-8") as fh:
        fh.write(f"og_id_{res.name_a}\tsize_{res.name_a}\tbest_match_og_{res.name_b}\tsize_{res.name_b}\tintersection\tjaccard\toverlap_ratio\n")
        for m in res.matches_a_to_b:
            fh.write(
                f"{m.og_id}\t{m.size}\t{m.best_match_og_id or '-'}\t{m.best_match_size}\t"
                f"{m.intersection_size}\t{m.jaccard:.6f}\t{m.overlap_ratio:.6f}\n"
            )

    # 4. Splits TSV
    with (output_dir / "split_events.tsv").open("w", encoding="utf-8") as fh:
        fh.write(f"source_og_{res.name_a}\tsource_size\ttarget_og_{res.name_b}\tgene_count\tfraction\n")
        for s in res.split_events:
            for t in s.target_ogs:
                fh.write(f"{s.source_og}\t{s.source_size}\t{t[0]}\t{t[1]}\t{t[2]:.6f}\n")

    # 5. Merges TSV
    with (output_dir / "merge_events.tsv").open("w", encoding="utf-8") as fh:
        fh.write(f"target_og_{res.name_b}\ttarget_size\tsource_og_{res.name_a}\tgene_count\tfraction\n")
        for m in res.merge_events:
            for s in m.source_ogs:
                fh.write(f"{m.target_og}\t{m.target_size}\t{s[0]}\t{s[1]}\t{s[2]:.6f}\n")
