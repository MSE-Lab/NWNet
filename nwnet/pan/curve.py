from __future__ import annotations

import math
import random
from dataclasses import dataclass

from nwnet.pan.loader import PanGenomeData


@dataclass(slots=True)
class RarefactionCurve:
    genome_counts: list[int]  # 1..N
    pan_mean: list[float]
    pan_std: list[float]
    core_mean: list[float]
    core_std: list[float]
    permutations: int


@dataclass(slots=True)
class HeapsFit:
    kappa: float
    gamma: float
    r_squared: float
    is_open: bool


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

    for _ in range(permutations):
        order = genomes[:]
        rng.shuffle(order)
        pan_set: set[str] = set()
        core_set: set[str] | None = None
        for i, genome in enumerate(order):
            clusters = genome_clusters.get(genome, set())
            pan_set |= clusters
            core_set = clusters if core_set is None else (core_set & clusters)
            pan_samples[i].append(len(pan_set))
            core_samples[i].append(len(core_set) if core_set is not None else 0)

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
    )


def fit_heaps_law(curve: RarefactionCurve) -> HeapsFit | None:
    """Fit pan_size(N) = kappa * N^gamma via log-log least squares.

    gamma > 0 (typically close to but below 1) indicates an "open" pan-genome
    (still discovering new gene families as more genomes are added); gamma
    close to 0 indicates a "closed" pan-genome.
    """
    xs = [math.log(n) for n in curve.genome_counts if n > 0]
    ys = [math.log(v) for n, v in zip(curve.genome_counts, curve.pan_mean) if n > 0 and v > 0]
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
