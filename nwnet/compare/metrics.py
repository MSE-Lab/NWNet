from __future__ import annotations

import math
from collections import Counter, defaultdict
from dataclasses import dataclass


@dataclass(slots=True)
class PartitionMetrics:
    ari: float  # Adjusted Rand Index
    ami: float  # Adjusted Mutual Information
    nmi: float  # Normalized Mutual Information
    fmi: float  # Fowlkes-Mallows Index
    homogeneity: float
    completeness: float
    v_measure: float
    mutual_info: float


@dataclass(slots=True)
class OgMatch:
    og_id: str
    size: int
    best_match_og_id: str | None
    best_match_size: int
    intersection_size: int
    jaccard: float
    overlap_ratio: float  # intersection / self_size


@dataclass(slots=True)
class JaccardDistribution:
    exact_match_count: int  # Jaccard == 1.0
    high_similarity_count: int  # 0.9 <= Jaccard < 1.0
    moderate_similarity_count: int  # 0.5 <= Jaccard < 0.9
    low_similarity_count: int  # 0.0 < Jaccard < 0.5
    no_match_count: int  # Jaccard == 0.0
    mean_jaccard: float
    median_jaccard: float


@dataclass(slots=True)
class SplitEvent:
    source_og: str
    source_size: int
    target_ogs: list[tuple[str, int, float]]  # (target_og_id, gene_count, fraction_of_source)


@dataclass(slots=True)
class MergeEvent:
    target_og: str
    target_size: int
    source_ogs: list[tuple[str, int, float]]  # (source_og_id, gene_count, fraction_of_target)


def _comb2(n: int) -> int:
    return (n * (n - 1)) // 2 if n >= 2 else 0


def adjusted_rand_score(labels_a: list[int | str], labels_b: list[int | str]) -> float:
    n_samples = len(labels_a)
    if n_samples <= 1:
        return 1.0

    contingency: dict[tuple[int | str, int | str], int] = Counter(zip(labels_a, labels_b))
    row_sums: dict[int | str, int] = Counter()
    col_sums: dict[int | str, int] = Counter()

    for (la, lb), count in contingency.items():
        row_sums[la] += count
        col_sums[lb] += count

    sum_comb_c = sum(_comb2(count) for count in contingency.values())
    sum_comb_a = sum(_comb2(count) for count in row_sums.values())
    sum_comb_b = sum(_comb2(count) for count in col_sums.values())
    total_comb = _comb2(n_samples)

    if total_comb == 0:
        return 1.0

    expected_index = (sum_comb_a * sum_comb_b) / total_comb
    max_index = (sum_comb_a + sum_comb_b) / 2.0

    if max_index == expected_index:
        return 1.0 if sum_comb_c == max_index else 0.0

    return (sum_comb_c - expected_index) / (max_index - expected_index)


def mutual_info_score(labels_a: list[int | str], labels_b: list[int | str]) -> float:
    n_samples = len(labels_a)
    if n_samples <= 1:
        return 0.0

    contingency: dict[tuple[int | str, int | str], int] = Counter(zip(labels_a, labels_b))
    row_sums: dict[int | str, int] = Counter()
    col_sums: dict[int | str, int] = Counter()

    for (la, lb), count in contingency.items():
        row_sums[la] += count
        col_sums[lb] += count

    mi = 0.0
    for (la, lb), nij in contingency.items():
        if nij > 0:
            ai = row_sums[la]
            bj = col_sums[lb]
            mi += (nij / n_samples) * math.log((n_samples * nij) / (ai * bj))
    return max(0.0, mi)


def entropy(labels: list[int | str]) -> float:
    n_samples = len(labels)
    if n_samples <= 1:
        return 0.0
    counts = Counter(labels)
    ent = 0.0
    for count in counts.values():
        p = count / n_samples
        if p > 0.0:
            ent -= p * math.log(p)
    return max(0.0, ent)


def normalized_mutual_info_score(
    labels_a: list[int | str], labels_b: list[int | str], average_method: str = "arithmetic"
) -> float:
    mi = mutual_info_score(labels_a, labels_b)
    ha = entropy(labels_a)
    hb = entropy(labels_b)

    if ha == 0.0 and hb == 0.0:
        return 1.0

    if average_method == "arithmetic":
        normalizer = (ha + hb) / 2.0
    elif average_method == "geometric":
        normalizer = math.sqrt(ha * hb)
    elif average_method == "min":
        normalizer = min(ha, hb)
    elif average_method == "max":
        normalizer = max(ha, hb)
    else:
        normalizer = (ha + hb) / 2.0

    if normalizer == 0.0:
        return 1.0

    return min(1.0, max(0.0, mi / normalizer))


def _expected_mutual_info(
    row_sums: list[int], col_sums: list[int], n_samples: int
) -> float:
    """Exact expected mutual information calculation under hypergeometric model."""
    if n_samples <= 1:
        return 0.0

    # Precompute log-factorials
    log_fact = [0.0] * (n_samples + 1)
    for i in range(1, n_samples + 1):
        log_fact[i] = log_fact[i - 1] + math.log(i)

    def log_comb(n: int, k: int) -> float:
        if k < 0 or k > n:
            return float("-inf")
        return log_fact[n] - log_fact[k] - log_fact[n - k]

    unique_a_counts = Counter(row_sums)
    unique_b_counts = Counter(col_sums)

    emi = 0.0
    log_comb_n_total = {b: log_comb(n_samples, b) for b in unique_b_counts.keys()}

    for a, count_a in unique_a_counts.items():
        if a <= 0:
            continue
        for b, count_b in unique_b_counts.items():
            if b <= 0:
                continue
            min_nij = max(1, a + b - n_samples)
            max_nij = min(a, b)
            if min_nij > max_nij:
                continue

            multiplier = count_a * count_b
            denom_log = log_comb_n_total[b]
            for nij in range(min_nij, max_nij + 1):
                num_log = log_comb(a, nij) + log_comb(n_samples - a, b - nij)
                p_log = num_log - denom_log
                if p_log < -50.0:  # Skip negligibly small probabilities
                    continue
                p = math.exp(p_log)
                mi_term = (nij / n_samples) * math.log((n_samples * nij) / (a * b))
                emi += multiplier * p * mi_term

    return max(0.0, emi)


def adjusted_mutual_info_score(
    labels_a: list[int | str], labels_b: list[int | str], average_method: str = "arithmetic"
) -> float:
    n_samples = len(labels_a)
    if n_samples <= 1:
        return 1.0

    contingency: dict[tuple[int | str, int | str], int] = Counter(zip(labels_a, labels_b))
    row_sums_map: dict[int | str, int] = Counter()
    col_sums_map: dict[int | str, int] = Counter()

    for (la, lb), count in contingency.items():
        row_sums_map[la] += count
        col_sums_map[lb] += count

    row_sums = list(row_sums_map.values())
    col_sums = list(col_sums_map.values())

    mi = mutual_info_score(labels_a, labels_b)
    ha = entropy(labels_a)
    hb = entropy(labels_b)

    if ha == 0.0 and hb == 0.0:
        return 1.0

    emi = _expected_mutual_info(row_sums, col_sums, n_samples)

    if average_method == "arithmetic":
        normalizer = (ha + hb) / 2.0
    elif average_method == "geometric":
        normalizer = math.sqrt(ha * hb)
    elif average_method == "min":
        normalizer = min(ha, hb)
    elif average_method == "max":
        normalizer = max(ha, hb)
    else:
        normalizer = (ha + hb) / 2.0

    denominator = normalizer - emi
    if denominator <= 0.0:
        return 1.0 if mi == normalizer else 0.0

    ami = (mi - emi) / denominator
    return min(1.0, max(-1.0, ami))


def fowlkes_mallows_score(labels_a: list[int | str], labels_b: list[int | str]) -> float:
    n_samples = len(labels_a)
    if n_samples <= 1:
        return 1.0

    contingency: dict[tuple[int | str, int | str], int] = Counter(zip(labels_a, labels_b))
    row_sums: dict[int | str, int] = Counter()
    col_sums: dict[int | str, int] = Counter()

    for (la, lb), count in contingency.items():
        row_sums[la] += count
        col_sums[lb] += count

    tk = sum(_comb2(count) for count in contingency.values())
    pk = sum(_comb2(count) for count in row_sums.values())
    qk = sum(_comb2(count) for count in col_sums.values())

    denom = math.sqrt(pk * qk)
    if denom == 0.0:
        return 0.0
    return min(1.0, max(0.0, tk / denom))


def homogeneity_completeness_v_measure(
    labels_a: list[int | str], labels_b: list[int | str]
) -> tuple[float, float, float]:
    """Compute (homogeneity, completeness, v_measure). labels_a is treated as ground truth / ref."""
    n_samples = len(labels_a)
    if n_samples <= 1:
        return 1.0, 1.0, 1.0

    contingency: dict[tuple[int | str, int | str], int] = Counter(zip(labels_a, labels_b))
    row_sums: dict[int | str, int] = Counter()
    col_sums: dict[int | str, int] = Counter()

    for (la, lb), count in contingency.items():
        row_sums[la] += count
        col_sums[lb] += count

    ha = entropy(labels_a)
    hb = entropy(labels_b)

    # Conditional entropies
    # H(A|B) = sum_c sum_k (n_ck / n) * log(n_k / n_ck)
    # H(B|A) = sum_c sum_k (n_ck / n) * log(n_c / n_ck)
    h_a_given_b = 0.0
    h_b_given_a = 0.0

    for (la, lb), n_ck in contingency.items():
        if n_ck > 0:
            n_c = row_sums[la]
            n_k = col_sums[lb]
            h_a_given_b -= (n_ck / n_samples) * math.log(n_ck / n_k)
            h_b_given_a -= (n_ck / n_samples) * math.log(n_ck / n_c)

    homogeneity = 1.0 - (h_a_given_b / ha) if ha > 0.0 else 1.0
    completeness = 1.0 - (h_b_given_a / hb) if hb > 0.0 else 1.0

    homogeneity = min(1.0, max(0.0, homogeneity))
    completeness = min(1.0, max(0.0, completeness))

    if homogeneity + completeness == 0.0:
        v_measure = 0.0
    else:
        v_measure = (2.0 * homogeneity * completeness) / (homogeneity + completeness)

    return homogeneity, completeness, v_measure


def compute_partition_metrics(labels_a: list[int | str], labels_b: list[int | str]) -> PartitionMetrics:
    ari = adjusted_rand_score(labels_a, labels_b)
    ami = adjusted_mutual_info_score(labels_a, labels_b)
    nmi = normalized_mutual_info_score(labels_a, labels_b)
    fmi = fowlkes_mallows_score(labels_a, labels_b)
    homo, comp, v_m = homogeneity_completeness_v_measure(labels_a, labels_b)
    mi = mutual_info_score(labels_a, labels_b)

    return PartitionMetrics(
        ari=ari,
        ami=ami,
        nmi=nmi,
        fmi=fmi,
        homogeneity=homo,
        completeness=comp,
        v_measure=v_m,
        mutual_info=mi,
    )


def compute_og_matches(
    clusters_a: dict[str, list[str]],
    clusters_b: dict[str, list[str]],
    gene_to_cluster_b: dict[str, str],
) -> list[OgMatch]:
    matches: list[OgMatch] = []
    b_sizes = {cid: len(genes) for cid, genes in clusters_b.items()}

    for cid_a, genes_a in sorted(clusters_a.items()):
        size_a = len(genes_a)
        if size_a == 0:
            continue

        b_hits: dict[str, int] = Counter()
        for g in genes_a:
            cid_b = gene_to_cluster_b.get(g)
            if cid_b is not None:
                b_hits[cid_b] += 1

        if not b_hits:
            matches.append(
                OgMatch(
                    og_id=cid_a,
                    size=size_a,
                    best_match_og_id=None,
                    best_match_size=0,
                    intersection_size=0,
                    jaccard=0.0,
                    overlap_ratio=0.0,
                )
            )
            continue

        best_b = None
        best_jaccard = -1.0
        best_inter = 0
        best_size_b = 0

        for cid_b, inter in b_hits.items():
            size_b = b_sizes.get(cid_b, 0)
            union = size_a + size_b - inter
            jaccard = inter / union if union > 0 else 0.0
            if jaccard > best_jaccard or (jaccard == best_jaccard and inter > best_inter):
                best_jaccard = jaccard
                best_b = cid_b
                best_inter = inter
                best_size_b = size_b

        overlap_ratio = best_inter / size_a if size_a > 0 else 0.0
        matches.append(
            OgMatch(
                og_id=cid_a,
                size=size_a,
                best_match_og_id=best_b,
                best_match_size=best_size_b,
                intersection_size=best_inter,
                jaccard=max(0.0, best_jaccard),
                overlap_ratio=overlap_ratio,
            )
        )

    return matches


def compute_jaccard_distribution(matches: list[OgMatch]) -> JaccardDistribution:
    if not matches:
        return JaccardDistribution(0, 0, 0, 0, 0, 0.0, 0.0)

    exact = 0
    high = 0
    moderate = 0
    low = 0
    none = 0
    scores: list[float] = []

    for m in matches:
        scores.append(m.jaccard)
        if m.jaccard >= 1.0 - 1e-9:
            exact += 1
        elif m.jaccard >= 0.9:
            high += 1
        elif m.jaccard >= 0.5:
            moderate += 1
        elif m.jaccard > 0.0:
            low += 1
        else:
            none += 1

    scores.sort()
    n = len(scores)
    mean_j = sum(scores) / n
    median_j = scores[n // 2] if n % 2 == 1 else (scores[n // 2 - 1] + scores[n // 2]) / 2.0

    return JaccardDistribution(
        exact_match_count=exact,
        high_similarity_count=high,
        moderate_similarity_count=moderate,
        low_similarity_count=low,
        no_match_count=none,
        mean_jaccard=mean_j,
        median_jaccard=median_j,
    )


def detect_split_events(
    clusters_a: dict[str, list[str]],
    gene_to_cluster_b: dict[str, str],
    min_split_genes: int = 2,
    min_split_ratio: float = 0.1,
) -> list[SplitEvent]:
    splits: list[SplitEvent] = []

    for cid_a, genes_a in sorted(clusters_a.items()):
        size_a = len(genes_a)
        if size_a < min_split_genes * 2:
            continue

        b_hits: dict[str, int] = Counter()
        for g in genes_a:
            cid_b = gene_to_cluster_b.get(g)
            if cid_b is not None:
                b_hits[cid_b] += 1

        qualifying_targets = [
            (cid_b, count, count / size_a)
            for cid_b, count in b_hits.items()
            if count >= min_split_genes and (count / size_a) >= min_split_ratio
        ]

        if len(qualifying_targets) >= 2:
            qualifying_targets.sort(key=lambda x: x[1], reverse=True)
            splits.append(
                SplitEvent(
                    source_og=cid_a,
                    source_size=size_a,
                    target_ogs=qualifying_targets,
                )
            )

    return splits


def detect_merge_events(
    clusters_a: dict[str, list[str]],
    gene_to_cluster_a: dict[str, str],
    clusters_b: dict[str, list[str]],
    min_merge_genes: int = 2,
    min_merge_ratio: float = 0.1,
) -> list[MergeEvent]:
    """Detect clusters in B that are composed of multiple clusters from A."""
    merges: list[MergeEvent] = []

    for cid_b, genes_b in sorted(clusters_b.items()):
        size_b = len(genes_b)
        if size_b < min_merge_genes * 2:
            continue

        a_hits: dict[str, int] = Counter()
        for g in genes_b:
            cid_a = gene_to_cluster_a.get(g)
            if cid_a is not None:
                a_hits[cid_a] += 1

        qualifying_sources = [
            (cid_a, count, count / size_b)
            for cid_a, count in a_hits.items()
            if count >= min_merge_genes and (count / size_b) >= min_merge_ratio
        ]

        if len(qualifying_sources) >= 2:
            qualifying_sources.sort(key=lambda x: x[1], reverse=True)
            merges.append(
                MergeEvent(
                    target_og=cid_b,
                    target_size=size_b,
                    source_ogs=qualifying_sources,
                )
            )

    return merges
