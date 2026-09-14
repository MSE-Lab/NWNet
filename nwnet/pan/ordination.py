from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from nwnet.pan.stats import PanStatsResult


@dataclass(slots=True)
class OrdinationResult:
    """Result of an ordination (dimensionality reduction) analysis on the
    gene presence/absence matrix, one point per genome."""

    method: str  # "PCA" or "MDS"
    genomes: list[str]
    coordinates: list[list[float]]  # genomes x n_components
    explained_variance_ratio: list[float]  # one per component (PCA) or per retained MDS axis
    n_components: int
    distance_metric: str | None = None  # only set for MDS


def build_genome_presence_vectors(stats: PanStatsResult) -> tuple[list[str], np.ndarray]:
    """Builds a (n_genomes x n_clusters) binary presence/absence matrix, one row per genome."""
    genomes = list(stats.genomes)
    cluster_ids = sorted(stats.presence_matrix.keys())
    matrix = np.zeros((len(genomes), len(cluster_ids)), dtype=float)
    for j, cid in enumerate(cluster_ids):
        per_genome = stats.presence_matrix.get(cid, {})
        for i, genome in enumerate(genomes):
            if per_genome.get(genome, 0) > 0:
                matrix[i, j] = 1.0
    return genomes, matrix


def compute_pca(stats: PanStatsResult, n_components: int = 2) -> OrdinationResult | None:
    """PCA on the gene presence/absence matrix (genomes as samples, orthogroups as features).

    Uses mean-centered data and eigendecomposition of the covariance matrix.
    """
    genomes, matrix = build_genome_presence_vectors(stats)
    n_genomes = len(genomes)
    if n_genomes < 2 or matrix.shape[1] == 0:
        return None

    n_components = max(1, min(n_components, n_genomes - 1))

    centered = matrix - matrix.mean(axis=0, keepdims=True)
    # Use SVD on the centered data for numerical stability; equivalent to eigendecomposition
    # of the covariance matrix but avoids explicitly forming the (large) feature-feature matrix.
    _, singular_values, vt = np.linalg.svd(centered, full_matrices=False)
    variances = (singular_values ** 2) / max(n_genomes - 1, 1)
    total_variance = float(np.sum(variances)) if variances.size else 0.0

    scores = centered @ vt.T  # n_genomes x n_components(all)
    coords = scores[:, :n_components]

    if total_variance > 0:
        explained = [float(v) / total_variance for v in variances[:n_components]]
    else:
        explained = [0.0 for _ in range(n_components)]

    return OrdinationResult(
        method="PCA",
        genomes=genomes,
        coordinates=coords.tolist(),
        explained_variance_ratio=explained,
        n_components=n_components,
    )


def _pairwise_distance_matrix(matrix: np.ndarray, metric: str) -> np.ndarray:
    n = matrix.shape[0]
    dist = np.zeros((n, n), dtype=float)
    bool_matrix = matrix > 0
    for i in range(n):
        for j in range(i + 1, n):
            a = bool_matrix[i]
            b = bool_matrix[j]
            if metric == "jaccard":
                union = np.count_nonzero(a | b)
                intersection = np.count_nonzero(a & b)
                d = 1.0 - (intersection / union if union > 0 else 1.0)
            elif metric == "hamming":
                d = float(np.count_nonzero(a != b)) / matrix.shape[1] if matrix.shape[1] else 0.0
            else:
                raise ValueError(f"Unknown distance metric: {metric}")
            dist[i, j] = d
            dist[j, i] = d
    return dist


def compute_mds(
    stats: PanStatsResult,
    n_components: int = 2,
    metric: str = "jaccard",
) -> OrdinationResult | None:
    """Classical (metric) MDS / PCoA on genome-genome distances derived from the
    gene presence/absence matrix.

    Distances are computed with either Jaccard (1 - intersection/union of shared
    orthogroups) or Hamming (fraction of orthogroups differing in presence)
    metrics. Classical MDS is performed via double-centering of the squared
    distance matrix followed by eigendecomposition (Gower's method).
    """
    genomes, matrix = build_genome_presence_vectors(stats)
    n_genomes = len(genomes)
    if n_genomes < 2 or matrix.shape[1] == 0:
        return None

    n_components = max(1, min(n_components, n_genomes - 1))

    dist = _pairwise_distance_matrix(matrix, metric)
    dist_sq = dist ** 2
    n = n_genomes
    identity = np.eye(n)
    ones = np.ones((n, n)) / n
    centering = identity - ones
    b_matrix = -0.5 * centering @ dist_sq @ centering

    eigenvalues, eigenvectors = np.linalg.eigh(b_matrix)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]

    positive_mask = eigenvalues > 1e-10
    total_positive = float(np.sum(eigenvalues[positive_mask])) if np.any(positive_mask) else 0.0

    coords = np.zeros((n, n_components))
    explained: list[float] = []
    for k in range(n_components):
        if k < len(eigenvalues) and eigenvalues[k] > 1e-10:
            coords[:, k] = eigenvectors[:, k] * np.sqrt(eigenvalues[k])
            explained.append(eigenvalues[k] / total_positive if total_positive > 0 else 0.0)
        else:
            explained.append(0.0)

    return OrdinationResult(
        method="MDS",
        genomes=genomes,
        coordinates=coords.tolist(),
        explained_variance_ratio=explained,
        n_components=n_components,
        distance_metric=metric,
    )
