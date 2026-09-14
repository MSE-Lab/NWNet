from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

from nwnet.pan.curve import HeapsFit, RarefactionCurve, compute_rarefaction_curve, fit_heaps_law
from nwnet.pan.loader import PanGenomeData
from nwnet.pan.plot import (
    plot_og_size_distribution,
    plot_pan_categories,
    plot_presence_heatmap,
    plot_private_genes,
    plot_rarefaction,
)
from nwnet.pan.stats import PanStatsResult, compute_pan_stats

ALL_PLOTS = ("curve", "pie", "freq", "heatmap", "private")


@dataclass(slots=True)
class PanResult:
    name: str
    source: str
    stats: PanStatsResult
    curve: RarefactionCurve | None
    heaps: HeapsFit | None


def run_pan_analysis(
    data: PanGenomeData,
    core_threshold: float = 0.99,
    softcore_threshold: float = 0.95,
    shell_threshold: float = 0.15,
    curve_permutations: int = 100,
    seed: int = 42,
    fit_heaps: bool = True,
    compute_curve: bool = True,
) -> PanResult:
    stats = compute_pan_stats(
        data,
        core_threshold=core_threshold,
        softcore_threshold=softcore_threshold,
        shell_threshold=shell_threshold,
    )

    curve = None
    heaps = None
    if compute_curve:
        curve = compute_rarefaction_curve(data, permutations=curve_permutations, seed=seed)
        if fit_heaps:
            heaps = fit_heaps_law(curve)

    return PanResult(
        name=data.cluster_set.name,
        source=str(data.cluster_set.source_path or ""),
        stats=stats,
        curve=curve,
        heaps=heaps,
    )


def format_terminal_summary(res: PanResult) -> str:
    s = res.stats
    cls = s.classification
    total = s.total_clusters or 1

    lines = [
        "==================== Pan-genome Analysis Summary ====================",
        f"Dataset ({res.name}): {s.total_genes:,} genes across {s.total_clusters:,} orthogroups, {len(s.genomes):,} genomes",
        "",
        "[Orthogroup Category Distribution]",
        f"  Core (>= {s.core_threshold:.0%}):       {len(cls.core):,} ({len(cls.core) / total * 100:.1f}%)",
        f"  SoftCore (>= {s.softcore_threshold:.0%}):   {len(cls.softcore):,} ({len(cls.softcore) / total * 100:.1f}%)",
        f"  Shell (>= {s.shell_threshold:.0%}):      {len(cls.shell):,} ({len(cls.shell) / total * 100:.1f}%)",
        f"  Cloud (< {s.shell_threshold:.0%}):       {len(cls.cloud):,} ({len(cls.cloud) / total * 100:.1f}%)",
        f"  Single-copy Core OGs:          {len(s.single_copy_core):,}",
        f"  Singleton OGs (size = 1):      {s.singleton_count:,}",
        "",
        "[Orthogroup Size Distribution]",
    ]
    for label, count in s.size_distribution.items():
        lines.append(f"  {label:<16} {count:,}")

    if res.heaps is not None:
        lines += [
            "",
            "[Pan-genome Openness (Heaps' Law fit)]",
            f"  kappa = {res.heaps.kappa:.3f}, gamma = {res.heaps.gamma:.4f}, R^2 = {res.heaps.r_squared:.4f}",
            f"  Pan-genome appears to be: {'OPEN' if res.heaps.is_open else 'CLOSED'}",
        ]

    top_private = sorted(s.genome_stats, key=lambda g: -g.private_genes)[:5]
    if top_private:
        lines += ["", "[Top Genomes by Private Gene Count]"]
        for g in top_private:
            lines.append(f"  {g.genome:<20} private_genes={g.private_genes:,}  private_OGs={g.private_orthogroups:,}")

    lines.append("=======================================================================")
    return "\n".join(lines)


def generate_markdown_report(res: PanResult) -> str:
    s = res.stats
    cls = s.classification
    total = s.total_clusters or 1

    lines = [
        "# Pan-genome Analysis Report",
        "",
        "## 1. Overview",
        "",
        f"- **Dataset**: {res.name}",
        f"- **Source**: `{res.source}`",
        f"- **Total genes**: {s.total_genes:,}",
        f"- **Total orthogroups**: {s.total_clusters:,}",
        f"- **Genomes**: {len(s.genomes):,}",
        "",
        "---",
        "",
        "## 2. Orthogroup Category Distribution",
        "",
        "| Category | Threshold | Count | Percentage |",
        "| :--- | :--- | :--- | :--- |",
        f"| Core | presence >= {s.core_threshold:.0%} | {len(cls.core):,} | {len(cls.core) / total * 100:.2f}% |",
        f"| SoftCore | presence >= {s.softcore_threshold:.0%} | {len(cls.softcore):,} | {len(cls.softcore) / total * 100:.2f}% |",
        f"| Shell | presence >= {s.shell_threshold:.0%} | {len(cls.shell):,} | {len(cls.shell) / total * 100:.2f}% |",
        f"| Cloud | presence < {s.shell_threshold:.0%} | {len(cls.cloud):,} | {len(cls.cloud) / total * 100:.2f}% |",
        "",
        f"- **Single-copy Core orthogroups**: {len(s.single_copy_core):,}",
        f"- **Singleton orthogroups** (size = 1): {s.singleton_count:,}",
        "",
        "---",
        "",
        "## 3. Orthogroup Size Distribution",
        "",
        "| Size Range | Count |",
        "| :--- | :--- |",
    ]
    for label, count in s.size_distribution.items():
        lines.append(f"| {label} | {count:,} |")
    lines.append("")
    lines.append("---")
    lines.append("")

    if res.heaps is not None:
        lines += [
            "## 4. Pan-genome Openness (Heaps' Law)",
            "",
            f"Fitted model: `pan_size(N) = kappa * N^gamma`, with `kappa={res.heaps.kappa:.4f}`, "
            f"`gamma={res.heaps.gamma:.4f}`, `R^2={res.heaps.r_squared:.4f}`.",
            "",
            f"> gamma > ~0.05 indicates an **open** pan-genome (new orthogroups keep appearing as more genomes are "
            f"added); gamma close to 0 indicates a **closed** pan-genome. This dataset is classified as "
            f"**{'OPEN' if res.heaps.is_open else 'CLOSED'}**.",
            "",
            "---",
            "",
        ]

    lines += [
        "## 5. Genome-level Statistics",
        "",
        "| Genome | Total Genes | Orthogroups | Private Genes | Private OGs |",
        "| :--- | :--- | :--- | :--- | :--- |",
    ]
    for g in sorted(s.genome_stats, key=lambda x: x.genome):
        lines.append(f"| {g.genome} | {g.total_genes:,} | {g.orthogroup_count:,} | {g.private_genes:,} | {g.private_orthogroups:,} |")
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append("## 6. Plots")
    lines.append("")
    lines.append("See the `plots/` subdirectory for rarefaction curve, category distribution, size distribution, "
                  "presence/absence heatmap, and private-gene bar chart (if generated).")
    lines.append("")

    return "\n".join(lines)


def write_pan_reports(
    res: PanResult,
    output_dir: Path,
    plots: str = "all",
    plot_format: str = "png",
    heatmap_sample_frac: float = 0.2,
    heatmap_core_cap: int | None = None,
    seed: int = 42,
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)

    md_content = generate_markdown_report(res)
    (output_dir / "report.md").write_text(md_content, encoding="utf-8")

    s = res.stats
    summary_dict = {
        "dataset": {"name": res.name, "source": res.source},
        "total_genes": s.total_genes,
        "total_clusters": s.total_clusters,
        "genomes": s.genomes,
        "thresholds": {
            "core": s.core_threshold,
            "softcore": s.softcore_threshold,
            "shell": s.shell_threshold,
        },
        "category_counts": {
            "Core": len(s.classification.core),
            "SoftCore": len(s.classification.softcore),
            "Shell": len(s.classification.shell),
            "Cloud": len(s.classification.cloud),
        },
        "single_copy_core_count": len(s.single_copy_core),
        "singleton_count": s.singleton_count,
        "size_distribution": s.size_distribution,
        "genome_stats": [asdict(g) for g in s.genome_stats],
        "heaps_fit": asdict(res.heaps) if res.heaps is not None else None,
    }
    with (output_dir / "summary.json").open("w", encoding="utf-8") as fh:
        json.dump(summary_dict, fh, indent=2)

    with (output_dir / "gene_presence_absence.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(["Orthogroup", "Category", *s.genomes])
        for cid in sorted(s.presence_matrix.keys()):
            row = s.presence_matrix[cid]
            category = s.classification.category_of(cid) or "-"
            writer.writerow([cid, category, *[row.get(g, 0) for g in s.genomes]])

    with (output_dir / "private_genes_per_genome.tsv").open("w", encoding="utf-8") as fh:
        fh.write("genome\ttotal_genes\torthogroup_count\tprivate_genes\tprivate_orthogroups\n")
        for g in sorted(s.genome_stats, key=lambda x: -x.private_genes):
            fh.write(f"{g.genome}\t{g.total_genes}\t{g.orthogroup_count}\t{g.private_genes}\t{g.private_orthogroups}\n")

    if plots == "none":
        return

    wanted = set(ALL_PLOTS) if plots == "all" else {p.strip() for p in plots.split(",") if p.strip()}
    plots_dir = output_dir / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    if "curve" in wanted and res.curve is not None:
        plot_rarefaction(res.curve, res.heaps, plots_dir / "rarefaction_curve", fmt=plot_format)
    if "pie" in wanted:
        plot_pan_categories(s, plots_dir / "pan_categories", fmt=plot_format)
    if "freq" in wanted:
        plot_og_size_distribution(s, plots_dir / "og_size_distribution", fmt=plot_format)
    if "heatmap" in wanted:
        plot_presence_heatmap(
            s,
            plots_dir / "presence_heatmap",
            fmt=plot_format,
            sample_frac=heatmap_sample_frac,
            core_cap=heatmap_core_cap,
            seed=seed,
        )
    if "private" in wanted:
        plot_private_genes(s, plots_dir / "private_genes_per_genome", fmt=plot_format)
