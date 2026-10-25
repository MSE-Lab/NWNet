from __future__ import annotations

import math
import random
from pathlib import Path

from nwnet.pan.curve import CoreGenomeFit, HeapsFit, RarefactionCurve
from nwnet.pan.ordination import OrdinationResult
from nwnet.pan.stats import PanStatsResult


def _pyplot():
    """Lazily import matplotlib.pyplot with the Agg backend.

    Matplotlib is imported lazily so that the NWNet CLI starts quickly and
    does not require matplotlib at startup for subcommands that do not plot.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def plot_rarefaction(
    curve: RarefactionCurve,
    heaps: HeapsFit | None,
    output_path: Path,
    fmt: str = "png",
    core_fit: CoreGenomeFit | None = None,
) -> None:
    plt = _pyplot()
    fig, ax = plt.subplots(figsize=(7, 5))
    xs = curve.genome_counts
    pan_mean = curve.pan_mean
    pan_std = curve.pan_std
    core_mean = curve.core_mean
    core_std = curve.core_std

    ax.plot(xs, pan_mean, label="Pan-genome (total OGs)", color="#d62728")
    ax.fill_between(
        xs,
        [m - s for m, s in zip(pan_mean, pan_std)],
        [m + s for m, s in zip(pan_mean, pan_std)],
        color="#d62728",
        alpha=0.2,
    )
    ax.plot(xs, core_mean, label="Core genome (shared OGs)", color="#1f77b4")
    ax.fill_between(
        xs,
        [m - s for m, s in zip(core_mean, core_std)],
        [m + s for m, s in zip(core_mean, core_std)],
        color="#1f77b4",
        alpha=0.2,
    )

    if heaps is not None:
        fitted = [heaps.kappa * (n ** heaps.gamma) for n in xs]
        label = f"Heaps' Law fit (gamma={heaps.gamma:.3f}, {'open' if heaps.is_open else 'closed'})"
        ax.plot(xs, fitted, "--", color="#2ca02c", label=label)

    if core_fit is not None:
        core_fitted = [core_fit.core_inf + core_fit.amplitude * math.exp(-core_fit.alpha * (n - 1)) for n in xs]
        core_label = f"Core decay fit (core_inf={core_fit.core_inf:.0f}, R^2={core_fit.r_squared:.3f})"
        ax.plot(xs, core_fitted, "--", color="#9467bd", label=core_label)
        ax.axhline(core_fit.core_inf, color="#9467bd", linestyle=":", alpha=0.6, linewidth=1)

    ax.set_xlabel("Number of genomes")
    ax.set_ylabel("Number of orthogroups")
    ax.set_title(f"Pan-genome Rarefaction Curve ({curve.permutations} permutations)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_path.with_suffix(f".{fmt}"), dpi=150)
    plt.close(fig)


def plot_pan_categories(stats: PanStatsResult, output_path: Path, fmt: str = "png") -> None:
    categories = ["Core", "SoftCore", "Shell", "Cloud"]
    counts = [
        len(stats.classification.core),
        len(stats.classification.softcore),
        len(stats.classification.shell),
        len(stats.classification.cloud),
    ]
    colors = ["#1f77b4", "#17becf", "#ff7f0e", "#7f7f7f"]

    plt = _pyplot()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 5))
    nonzero = [(c, n, col) for c, n, col in zip(categories, counts, colors) if n > 0]
    if nonzero:
        cats, vals, cols = zip(*nonzero)
        ax1.pie(vals, labels=cats, colors=cols, autopct="%1.1f%%", startangle=90)
    ax1.set_title("Orthogroup Category Distribution")

    ax2.bar(categories, counts, color=colors)
    ax2.set_ylabel("Number of orthogroups")
    ax2.set_title("Orthogroup Category Counts")
    for i, v in enumerate(counts):
        ax2.text(i, v, f"{v:,}", ha="center", va="bottom")

    fig.tight_layout()
    fig.savefig(output_path.with_suffix(f".{fmt}"), dpi=150)
    plt.close(fig)


def plot_og_size_distribution(stats: PanStatsResult, output_path: Path, fmt: str = "png") -> None:
    labels = list(stats.size_distribution.keys())
    values = list(stats.size_distribution.values())

    plt = _pyplot()
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.bar(labels, values, color="#9467bd")
    ax.set_xlabel("Orthogroup size (gene count)")
    ax.set_ylabel("Number of orthogroups")
    ax.set_title("Orthogroup Size Distribution")
    for i, v in enumerate(values):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom")
    fig.tight_layout()
    fig.savefig(output_path.with_suffix(f".{fmt}"), dpi=150)
    plt.close(fig)


def plot_private_genes(stats: PanStatsResult, output_path: Path, fmt: str = "png") -> None:
    genome_stats = sorted(stats.genome_stats, key=lambda g: -g.private_genes)
    genomes = [g.genome for g in genome_stats]
    values = [g.private_genes for g in genome_stats]

    height = max(4.0, 0.3 * len(genomes))
    plt = _pyplot()
    fig, ax = plt.subplots(figsize=(8, height))
    ax.barh(genomes, values, color="#8c564b")
    ax.set_xlabel("Private genes (genome-specific orthogroups)")
    ax.set_title("Private Genes per Genome")
    ax.invert_yaxis()
    fig.tight_layout()
    fig.savefig(output_path.with_suffix(f".{fmt}"), dpi=150)
    plt.close(fig)


def plot_ordination(result: OrdinationResult, output_path: Path, fmt: str = "png") -> None:
    coords = result.coordinates
    genomes = result.genomes
    if not coords or len(coords[0]) < 2:
        return

    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]

    plt = _pyplot()
    fig, ax = plt.subplots(figsize=(7, 6))
    ax.scatter(xs, ys, color="#1f77b4", s=60, alpha=0.8)
    for x, y, genome in zip(xs, ys, genomes):
        ax.annotate(genome, (x, y), fontsize=7, xytext=(3, 3), textcoords="offset points")

    var1 = result.explained_variance_ratio[0] * 100 if len(result.explained_variance_ratio) > 0 else 0.0
    var2 = result.explained_variance_ratio[1] * 100 if len(result.explained_variance_ratio) > 1 else 0.0
    ax.set_xlabel(f"{result.method} 1 ({var1:.1f}%)")
    ax.set_ylabel(f"{result.method} 2 ({var2:.1f}%)")
    title = f"{result.method} of Gene Presence/Absence"
    if result.distance_metric:
        title += f" ({result.distance_metric} distance)"
    ax.set_title(title)
    ax.axhline(0, color="grey", linewidth=0.5)
    ax.axvline(0, color="grey", linewidth=0.5)
    fig.tight_layout()
    fig.savefig(output_path.with_suffix(f".{fmt}"), dpi=150)
    plt.close(fig)


def _sample_clusters_for_heatmap(
    stats: PanStatsResult,
    sample_frac: float,
    core_cap: int | None,
    seed: int,
) -> list[str]:
    rng = random.Random(seed)

    def sample_group(ids: list[str], cap: int | None, frac: float | None) -> list[str]:
        pool = list(ids)
        if cap is not None and len(pool) > cap:
            pool = rng.sample(pool, cap)
        elif frac is not None and frac < 1.0:
            k = max(1, int(round(len(pool) * frac))) if pool else 0
            pool = rng.sample(pool, k) if k < len(pool) else pool
        return pool

    core_ids = sample_group(stats.classification.core, core_cap, None)
    softcore_ids = sample_group(stats.classification.softcore, core_cap, None)
    shell_ids = sample_group(stats.classification.shell, None, sample_frac)
    cloud_ids = sample_group(stats.classification.cloud, None, sample_frac)

    def sort_by_presence(ids: list[str]) -> list[str]:
        return sorted(ids, key=lambda cid: -stats.presence_ratio.get(cid, 0.0))

    ordered = sort_by_presence(core_ids) + sort_by_presence(softcore_ids) + sort_by_presence(shell_ids) + sort_by_presence(cloud_ids)
    return ordered


def plot_presence_heatmap(
    stats: PanStatsResult,
    output_path: Path,
    fmt: str = "png",
    sample_frac: float = 0.2,
    core_cap: int | None = None,
    seed: int = 42,
) -> None:
    cluster_ids = _sample_clusters_for_heatmap(stats, sample_frac, core_cap, seed)
    genomes = stats.genomes
    if not cluster_ids or not genomes:
        return

    matrix = [
        [1 if stats.presence_matrix.get(cid, {}).get(g, 0) > 0 else 0 for g in genomes]
        for cid in cluster_ids
    ]

    height = max(4.0, 0.05 * len(cluster_ids))
    width = max(6.0, 0.25 * len(genomes))
    plt = _pyplot()
    fig, ax = plt.subplots(figsize=(width, height))
    ax.imshow(matrix, aspect="auto", cmap="Greens", interpolation="nearest")
    ax.set_xlabel("Genomes")
    ax.set_ylabel(f"Orthogroups (sampled, n={len(cluster_ids):,})")
    ax.set_xticks(range(len(genomes)))
    ax.set_xticklabels(genomes, rotation=90, fontsize=6)
    ax.set_yticks([])
    ax.set_title("Gene Presence/Absence Heatmap (Core -> SoftCore -> Shell -> Cloud)")
    fig.tight_layout()
    fig.savefig(output_path.with_suffix(f".{fmt}"), dpi=150)
    plt.close(fig)
