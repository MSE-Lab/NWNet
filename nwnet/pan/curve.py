from __future__ import annotations

import math
import random
from dataclasses import dataclass, field

from nwnet.pan.loader import PanGenomeData


@dataclass(slots=True)
class RarefactionCurve:
    genome_counts: list[int]  # 1..N
    pan_mean: list[float]
    pan_std: list[float]
    core_mean: list[float]
    core_std: list[float]
    permutations: int
    pan_trajectories: list[list[int]] = field(default_factory=list)  # permutations x N
    core_trajectories: list[list[int]] = field(default_factory=list)  # permutations x N


@dataclass(slots=True)
class HeapsFit:
    kappa: float
    gamma: float
    r_squared: float
    is_open: bool


@dataclass(slots=True)
class CoreGenomeFit:
    """Exponential decay model for the core-genome depletion curve.

    core_size(N) = core_inf + amplitude * exp(-alpha * (N - 1))

    `core_inf` estimates the asymptotic (saturated) core-genome size as more
    genomes are added; `alpha` controls how fast the core genome shrinks
    towards that asymptote.
    """

    core_inf: float
    amplitude: float
    alpha: float
    r_squared: float


@dataclass(slots=True)
class SaturationEstimate:
    """Bootstrap-based confidence intervals for pan/core genome saturation."""

    n_bootstrap: int
    extrapolation_factor: float
    extrapolated_n: int
    gamma_mean: float
    gamma_ci: tuple[float, float]
    kappa_mean: float
    kappa_ci: tuple[float, float]
    pan_size_mean: float
    pan_size_ci: tuple[float, float]
    core_inf_mean: float | None
    core_inf_ci: tuple[float, float] | None


def _genome_to_clusters(data: PanGenomeData) -> dict[str, set[str]]:
    """genome -> set of cluster ids in which it participates."""
    result: dict[str, set[str]] = {g: set() for g in data.genomes}
    for cid, genes in data.cluster_set.clusters.items():
        for gene in genes:
            genome = data.gene_to_genome.get(gene)
            if genome is not None:
                result[genome].add(cid)
    return result


def compute_rarefaction_curve(
    data: PanGenomeData,
    permutations: int = 100,
    seed: int = 42,
) -> RarefactionCurve:
    genome_clusters = _genome_to_clusters(data)
    genomes = list(data.genomes)
    n = len(genomes)
    rng = random.Random(seed)

    pan_samples: list[list[int]] = [[] for _ in range(n)]
    core_samples: list[list[int]] = [[] for _ in range(n)]
    pan_trajectories: list[list[int]] = []
    core_trajectories: list[list[int]] = []

    for _ in range(permutations):
        order = genomes[:]
        rng.shuffle(order)
        pan_set: set[str] = set()
        core_set: set[str] | None = None
        pan_trajectory: list[int] = []
        core_trajectory: list[int] = []
        for i, genome in enumerate(order):
            clusters = genome_clusters.get(genome, set())
            pan_set |= clusters
            core_set = clusters if core_set is None else (core_set & clusters)
            pan_samples[i].append(len(pan_set))
            core_size = len(core_set) if core_set is not None else 0
            core_samples[i].append(core_size)
            pan_trajectory.append(len(pan_set))
            core_trajectory.append(core_size)
        pan_trajectories.append(pan_trajectory)
        core_trajectories.append(core_trajectory)

    def mean_std(samples: list[int]) -> tuple[float, float]:
        if not samples:
            return 0.0, 0.0
        m = sum(samples) / len(samples)
        var = sum((x - m) ** 2 for x in samples) / len(samples)
        return m, math.sqrt(var)

    pan_mean, pan_std, core_mean, core_std = [], [], [], []
    for i in range(n):
        pm, ps = mean_std(pan_samples[i])
        cm, cs = mean_std(core_samples[i])
        pan_mean.append(pm)
        pan_std.append(ps)
        core_mean.append(cm)
        core_std.append(cs)

    return RarefactionCurve(
        genome_counts=list(range(1, n + 1)),
        pan_mean=pan_mean,
        pan_std=pan_std,
        core_mean=core_mean,
        core_std=core_std,
        permutations=permutations,
        pan_trajectories=pan_trajectories,
        core_trajectories=core_trajectories,
    )


def _fit_heaps_from_arrays(genome_counts: list[int], pan_values: list[float]) -> HeapsFit | None:
    """Fit pan_size(N) = kappa * N^gamma via log-log least squares.

    gamma > 0 (typically close to but below 1) indicates an "open" pan-genome
    (still discovering new gene families as more genomes are added); gamma
    close to 0 indicates a "closed" pan-genome.
    """
    xs = [math.log(n) for n, v in zip(genome_counts, pan_values) if n > 0 and v > 0]
    ys = [math.log(v) for n, v in zip(genome_counts, pan_values) if n > 0 and v > 0]
    if len(xs) < 2 or len(xs) != len(ys):
        return None

    n = len(xs)
    mean_x = sum(xs) / n
    mean_y = sum(ys) / n
    ss_xy = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
    ss_xx = sum((x - mean_x) ** 2 for x in xs)
    if ss_xx == 0:
        return None

    gamma = ss_xy / ss_xx
    log_kappa = mean_y - gamma * mean_x
    kappa = math.exp(log_kappa)

    ss_tot = sum((y - mean_y) ** 2 for y in ys)
    if ss_tot == 0:
        r_squared = 1.0
    else:
        preds = [gamma * x + log_kappa for x in xs]
        ss_res = sum((y - p) ** 2 for y, p in zip(ys, preds))
        r_squared = 1 - ss_res / ss_tot

    return HeapsFit(kappa=kappa, gamma=gamma, r_squared=r_squared, is_open=gamma > 0.05)


def fit_heaps_law(curve: RarefactionCurve) -> HeapsFit | None:
    """Fit Heaps' Law on the mean pan-genome rarefaction curve. See `_fit_heaps_from_arrays`."""
    return _fit_heaps_from_arrays(curve.genome_counts, curve.pan_mean)


def _fit_core_decay_from_arrays(genome_counts: list[int], core_values: list[float]) -> CoreGenomeFit | None:
    """Fit core_size(N) = core_inf + amplitude * exp(-alpha * (N - 1)) via a 1-D search over alpha.

    For a fixed alpha, x_i = exp(-alpha * (N_i - 1)) and the model becomes linear
    (core_inf + amplitude * x_i), so ordinary least squares gives a closed-form
    solution. We scan a range of alpha values (log-spaced golden-section-like
    refinement) and keep the one minimizing the residual sum of squares.
    """
    ns = list(genome_counts)
    ys = list(core_values)
    if len(ns) < 3:
        return None

    def sse_for_alpha(alpha: float) -> tuple[float, float, float]:
        xs = [math.exp(-alpha * (n - 1)) for n in ns]
        n = len(xs)
        mean_x = sum(xs) / n
        mean_y = sum(ys) / n
        ss_xy = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
        ss_xx = sum((x - mean_x) ** 2 for x in xs)
        if ss_xx == 0:
            return math.inf, mean_y, 0.0
        amplitude = ss_xy / ss_xx
        core_inf = mean_y - amplitude * mean_x
        preds = [core_inf + amplitude * x for x in xs]
        sse = sum((y - p) ** 2 for y, p in zip(ys, preds))
        return sse, core_inf, amplitude

    candidate_alphas = [0.001 * (1.6 ** i) for i in range(40)]  # ~0.001 .. ~400
    best_alpha = candidate_alphas[0]
    best = sse_for_alpha(best_alpha)
    for alpha in candidate_alphas[1:]:
        result = sse_for_alpha(alpha)
        if result[0] < best[0]:
            best = result
            best_alpha = alpha

    # Local refinement around the best coarse alpha.
    lo, hi = best_alpha / 1.6, best_alpha * 1.6
    for _ in range(30):
        mid1 = lo + (hi - lo) / 3
        mid2 = hi - (hi - lo) / 3
        r1 = sse_for_alpha(mid1)
        r2 = sse_for_alpha(mid2)
        if r1[0] < r2[0]:
            hi = mid2
            if r1[0] < best[0]:
                best, best_alpha = r1, mid1
        else:
            lo = mid1
            if r2[0] < best[0]:
                best, best_alpha = r2, mid2

    sse, core_inf, amplitude = best
    mean_y = sum(ys) / len(ys)
    ss_tot = sum((y - mean_y) ** 2 for y in ys)
    r_squared = 1.0 if ss_tot == 0 else 1 - sse / ss_tot

    return CoreGenomeFit(core_inf=max(core_inf, 0.0), amplitude=amplitude, alpha=best_alpha, r_squared=r_squared)


def fit_core_genome_decay(curve: RarefactionCurve) -> CoreGenomeFit | None:
    """Fit the exponential-decay saturation model to the mean core-genome curve."""
    return _fit_core_decay_from_arrays(curve.genome_counts, curve.core_mean)


def bootstrap_saturation_estimate(
    curve: RarefactionCurve,
    n_bootstrap: int = 200,
    ci: float = 0.95,
    extrapolation_factor: float = 2.0,
    seed: int = 42,
) -> SaturationEstimate | None:
    """Estimate confidence intervals for pan/core genome saturation via bootstrap.

    Resamples (with replacement) the permutation trajectories stored in `curve`
    to build bootstrap replicates of the mean pan/core curves, refits Heaps' Law
    and the core-genome decay model on each replicate, and reports percentile
    confidence intervals for gamma/kappa, the extrapolated pan-genome size at
    `extrapolation_factor * N` genomes, and (if fittable) the asymptotic core
    genome size.
    """
    n_perms = len(curve.pan_trajectories)
    n_positions = len(curve.genome_counts)
    if n_perms == 0 or n_positions == 0 or n_bootstrap <= 0:
        return None

    rng = random.Random(seed)
    extrapolated_n = max(curve.genome_counts[-1], int(round(curve.genome_counts[-1] * extrapolation_factor)))

    gammas: list[float] = []
    kappas: list[float] = []
    pan_sizes: list[float] = []
    core_infs: list[float] = []

    for _ in range(n_bootstrap):
        indices = [rng.randrange(n_perms) for _ in range(n_perms)]
        pan_mean = [
            sum(curve.pan_trajectories[idx][pos] for idx in indices) / n_perms for pos in range(n_positions)
        ]
        core_mean = [
            sum(curve.core_trajectories[idx][pos] for idx in indices) / n_perms for pos in range(n_positions)
        ]

        heaps = _fit_heaps_from_arrays(curve.genome_counts, pan_mean)
        if heaps is not None:
            gammas.append(heaps.gamma)
            kappas.append(heaps.kappa)
            pan_sizes.append(heaps.kappa * (extrapolated_n ** heaps.gamma))

        core_fit = _fit_core_decay_from_arrays(curve.genome_counts, core_mean)
        if core_fit is not None:
            core_infs.append(core_fit.core_inf)

    if not gammas:
        return None

    def percentile_ci(values: list[float], p: float) -> tuple[float, float]:
        s = sorted(values)
        lo_idx = max(0, int((1 - p) / 2 * len(s)))
        hi_idx = min(len(s) - 1, int((1 + p) / 2 * len(s)) - 1)
        return s[lo_idx], s[hi_idx]

    gamma_ci = percentile_ci(gammas, ci)
    kappa_ci = percentile_ci(kappas, ci)
    pan_size_ci = percentile_ci(pan_sizes, ci)
    core_inf_mean = sum(core_infs) / len(core_infs) if core_infs else None
    core_inf_ci = percentile_ci(core_infs, ci) if core_infs else None

    return SaturationEstimate(
        n_bootstrap=len(gammas),
        extrapolation_factor=extrapolation_factor,
        extrapolated_n=extrapolated_n,
        gamma_mean=sum(gammas) / len(gammas),
        gamma_ci=gamma_ci,
        kappa_mean=sum(kappas) / len(kappas),
        kappa_ci=kappa_ci,
        pan_size_mean=sum(pan_sizes) / len(pan_sizes),
        pan_size_ci=pan_size_ci,
        core_inf_mean=core_inf_mean,
        core_inf_ci=core_inf_ci,
    )
