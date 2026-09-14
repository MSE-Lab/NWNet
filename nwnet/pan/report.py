from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

from nwnet.pan.curve import (
    CoreGenomeFit,
    HeapsFit,
    RarefactionCurve,
    SaturationEstimate,
    bootstrap_saturation_estimate,
    compute_rarefaction_curve,
    fit_core_genome_decay,
    fit_heaps_law,
)
from nwnet.pan.loader import PanGenomeData
from nwnet.pan.ordination import OrdinationResult, compute_mds, compute_pca
from nwnet.pan.plot import (
    plot_og_size_distribution,
    plot_ordination,
    plot_pan_categories,
    plot_presence_heatmap,
    plot_private_genes,
    plot_rarefaction,
)
from nwnet.pan.stats import PanStatsResult, compute_pan_stats

ALL_PLOTS = ("curve", "pie", "freq", "heatmap", "private", "pca", "mds")


@dataclass(slots=True)
class PanResult:
    name: str
    source: str
    stats: PanStatsResult
    curve: RarefactionCurve | None
    heaps: HeapsFit | None
    core_fit: CoreGenomeFit | None = None
    saturation: SaturationEstimate | None = None
    pca: OrdinationResult | None = None
    mds: OrdinationResult | None = None


def run_pan_analysis(
    data: PanGenomeData,
    core_threshold: float = 0.99,
    softcore_threshold: float = 0.95,
    shell_threshold: float = 0.15,
    curve_permutations: int = 100,
    seed: int = 42,
    fit_heaps: bool = True,
    compute_curve: bool = True,
    fit_core_decay: bool = True,
    bootstrap_saturation: bool = True,
    n_bootstrap: int = 200,
    extrapolation_factor: float = 2.0,
    run_pca: bool = True,
    run_mds: bool = True,
    ordination_components: int = 2,
    mds_metric: str = "jaccard",
) -> PanResult:
    stats = compute_pan_stats(
        data,
        core_threshold=core_threshold,
        softcore_threshold=softcore_threshold,
        shell_threshold=shell_threshold,
    )

    curve = None
    heaps = None
    core_fit = None
    saturation = None
    if compute_curve:
        curve = compute_rarefaction_curve(data, permutations=curve_permutations, seed=seed)
        if fit_heaps:
            heaps = fit_heaps_law(curve)
        if fit_core_decay:
            core_fit = fit_core_genome_decay(curve)
        if bootstrap_saturation and n_bootstrap > 0:
            saturation = bootstrap_saturation_estimate(
                curve,
                n_bootstrap=n_bootstrap,
                extrapolation_factor=extrapolation_factor,
                seed=seed,
            )

    pca = compute_pca(stats, n_components=ordination_components) if run_pca else None
    mds = compute_mds(stats, n_components=ordination_components, metric=mds_metric) if run_mds else None

    return PanResult(
        name=data.cluster_set.name,
        source=str(data.cluster_set.source_path or ""),
        stats=stats,
        curve=curve,
        heaps=heaps,
        core_fit=core_fit,
        saturation=saturation,
        pca=pca,
        mds=mds,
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

    if res.core_fit is not None:
        lines += [
            "",
            "[Core-genome Depletion Curve Fit]",
            f"  core_size(N) = {res.core_fit.core_inf:.1f} + {res.core_fit.amplitude:.1f} * exp(-{res.core_fit.alpha:.4f} * (N-1)), "
            f"R^2 = {res.core_fit.r_squared:.4f}",
            f"  Estimated asymptotic (saturated) core genome size: ~{res.core_fit.core_inf:.0f} orthogroups",
        ]

    if res.saturation is not None:
        sat = res.saturation
        lines += [
            "",
            f"[Saturation Estimate (bootstrap, n={sat.n_bootstrap})]",
            f"  gamma 95% CI: [{sat.gamma_ci[0]:.4f}, {sat.gamma_ci[1]:.4f}] (mean {sat.gamma_mean:.4f})",
            f"  Predicted pan-genome size at N={sat.extrapolated_n} (x{sat.extrapolation_factor:g} genomes): "
            f"{sat.pan_size_mean:.0f} (95% CI: [{sat.pan_size_ci[0]:.0f}, {sat.pan_size_ci[1]:.0f}])",
        ]
        if sat.core_inf_mean is not None and sat.core_inf_ci is not None:
            lines.append(
                f"  Asymptotic core genome size: {sat.core_inf_mean:.0f} "
                f"(95% CI: [{sat.core_inf_ci[0]:.0f}, {sat.core_inf_ci[1]:.0f}])"
            )

    for ordination, label in ((res.pca, "PCA"), (res.mds, "MDS")):
        if ordination is None:
            continue
        var_str = ", ".join(f"{v * 100:.1f}%" for v in ordination.explained_variance_ratio)
        metric_str = f", distance={ordination.distance_metric}" if ordination.distance_metric else ""
        lines += [
            "",
            f"[{label} of Gene Presence/Absence Matrix]",
            f"  Components: {ordination.n_components}{metric_str}",
            f"  Explained variance ratio: {var_str}",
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

    if res.core_fit is not None:
        lines += [
            "## 4b. Core-genome Depletion Curve (Saturation Fit)",
            "",
            "Fitted model: `core_size(N) = core_inf + amplitude * exp(-alpha * (N - 1))`, with "
            f"`core_inf={res.core_fit.core_inf:.4f}`, `amplitude={res.core_fit.amplitude:.4f}`, "
            f"`alpha={res.core_fit.alpha:.4f}`, `R^2={res.core_fit.r_squared:.4f}`.",
            "",
            f"> `core_inf` estimates the asymptotic (saturated) core-genome size as more genomes are sampled: "
            f"~**{res.core_fit.core_inf:.0f} orthogroups**.",
            "",
            "---",
            "",
        ]

    if res.saturation is not None:
        sat = res.saturation
        lines += [
            "## 4c. Saturation Confidence Intervals (Bootstrap)",
            "",
            f"Based on {sat.n_bootstrap} bootstrap resamples of the rarefaction permutations:",
            "",
            "| Metric | Mean | 95% CI |",
            "| :--- | :--- | :--- |",
            f"| Heaps' gamma | {sat.gamma_mean:.4f} | [{sat.gamma_ci[0]:.4f}, {sat.gamma_ci[1]:.4f}] |",
            f"| Heaps' kappa | {sat.kappa_mean:.4f} | [{sat.kappa_ci[0]:.4f}, {sat.kappa_ci[1]:.4f}] |",
            f"| Pan-genome size at N={sat.extrapolated_n} (x{sat.extrapolation_factor:g}) "
            f"| {sat.pan_size_mean:.1f} | [{sat.pan_size_ci[0]:.1f}, {sat.pan_size_ci[1]:.1f}] |",
        ]
        if sat.core_inf_mean is not None and sat.core_inf_ci is not None:
            lines.append(
                f"| Asymptotic core genome size | {sat.core_inf_mean:.1f} "
                f"| [{sat.core_inf_ci[0]:.1f}, {sat.core_inf_ci[1]:.1f}] |"
            )
        lines += ["", "---", ""]

    for ordination, label, section in ((res.pca, "PCA", "4d"), (res.mds, "MDS", "4e")):
        if ordination is None:
            continue
        metric_str = f" (`distance_metric={ordination.distance_metric}`)" if ordination.distance_metric else ""
        var_str = ", ".join(f"{v * 100:.2f}%" for v in ordination.explained_variance_ratio)
        lines += [
            f"## {section}. {label} of Gene Presence/Absence Matrix",
            "",
            f"{label} was computed on the genome x orthogroup presence/absence matrix{metric_str}, "
            f"reducing it to {ordination.n_components} components.",
            "",
            f"- **Explained variance ratio**: {var_str}",
            "",
            "| Genome | " + " | ".join(f"{label} {i + 1}" for i in range(ordination.n_components)) + " |",
            "| :--- | " + " | ".join(["---"] * ordination.n_components) + " |",
        ]
        for genome, coord in zip(ordination.genomes, ordination.coordinates):
            lines.append(f"| {genome} | " + " | ".join(f"{c:.4f}" for c in coord) + " |")
        lines += ["", "---", ""]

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
        "core_genome_fit": asdict(res.core_fit) if res.core_fit is not None else None,
        "saturation_estimate": asdict(res.saturation) if res.saturation is not None else None,
        "pca": asdict(res.pca) if res.pca is not None else None,
        "mds": asdict(res.mds) if res.mds is not None else None,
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
        plot_rarefaction(res.curve, res.heaps, plots_dir / "rarefaction_curve", fmt=plot_format, core_fit=res.core_fit)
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
    if "pca" in wanted and res.pca is not None:
        plot_ordination(res.pca, plots_dir / "pca_scatter", fmt=plot_format)
    if "mds" in wanted and res.mds is not None:
        plot_ordination(res.mds, plots_dir / "mds_scatter", fmt=plot_format)
