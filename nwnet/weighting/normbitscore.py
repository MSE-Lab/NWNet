"""Length/species-pair-bias-corrected normalized bitscore weighting.

For each directed genome pair (source_genome, target_genome), hits are grouped and a
log-log power law `log10(S) = a * log10(Lq * Lh) + b` is fit between bitscore `S` and the
query/subject length product `Lf = Lq * Lh`. Edge weights are then normalized as
`S_norm = S / (10**b * Lf**a)`, which removes the systematic "longer proteins get higher
bitscore" bias and the "different genome pairs have different baseline bitscore" bias.

See docs/reports/nwnet-normalized-bitscore-dev-plan.zh.md for the full specification.
"""

from __future__ import annotations

import math
import warnings
from collections import defaultdict
from pathlib import Path
from typing import Iterable

import numpy as np

from nwnet.core.io_utils import atomic_replace, write_json

DEFAULT_MIN_HITS = 20
DEFAULT_PERCENTILE = 95.0
DEFAULT_FALLBACK = (0.5, 0.0)


def top_percentile_binning(
    pairs: list[tuple[float, float]],
    percentile: float = DEFAULT_PERCENTILE,
) -> list[tuple[float, float]]:
    """Filter (Lf, bitscore) pairs following the OrthoFinder length-bias fitting recipe.

    - n < 100: no binning, all pairs are returned as-is.
    - n >= 100: pairs are sorted by Lf ascending, split into bins (bin size depends on n),
      and within each bin only pairs with bitscore >= the bin's `percentile`-th percentile
      are retained (i.e. the highest-scoring tail of each bin, which best approximates the
      maximum-achievable-bitscore envelope for that length).
    """
    n = len(pairs)
    if n == 0:
        return []
    if n < 100:
        return list(pairs)

    if n > 5000:
        bin_size = 1000
    elif n > 1000:
        bin_size = 200
    else:
        bin_size = 20

    sorted_pairs = sorted(pairs, key=lambda pair: pair[0])
    retained: list[tuple[float, float]] = []
    for start in range(0, n, bin_size):
        bin_pairs = sorted_pairs[start : start + bin_size]
        scores = np.array([score for _, score in bin_pairs], dtype=float)
        threshold = float(np.percentile(scores, percentile))
        retained.extend(pair for pair in bin_pairs if pair[1] >= threshold)
    return retained


def fit_pair(
    pairs: list[tuple[float, float]],
    min_hits: int = DEFAULT_MIN_HITS,
    percentile: float = DEFAULT_PERCENTILE,
    fallback: tuple[float, float] = DEFAULT_FALLBACK,
) -> tuple[float, float, bool]:
    """Fit (a, b) for a single directed genome pair. Returns (a, b, used_fallback)."""
    usable = [(lf, score) for lf, score in pairs if lf > 0 and score > 0]
    if len(usable) < min_hits:
        return fallback[0], fallback[1], True

    filtered = top_percentile_binning(usable, percentile)
    if len(filtered) < 2:
        return fallback[0], fallback[1], True

    log_lf = np.log10(np.array([lf for lf, _ in filtered], dtype=float))
    log_s = np.log10(np.array([score for _, score in filtered], dtype=float))
    try:
        a, b = np.polyfit(log_lf, log_s, deg=1)
    except (np.linalg.LinAlgError, ValueError):
        return fallback[0], fallback[1], True
    if not math.isfinite(a) or not math.isfinite(b):
        return fallback[0], fallback[1], True
    return float(a), float(b), False


def fit_per_pair(
    records: Iterable[tuple[int, int, float, float, float]],
    min_hits: int = DEFAULT_MIN_HITS,
    percentile: float = DEFAULT_PERCENTILE,
    fallback: tuple[float, float] = DEFAULT_FALLBACK,
) -> tuple[dict[tuple[int, int], tuple[float, float]], dict[str, int]]:
    """Fit (a, b) per directed genome pair.

    `records` yields (source_genome, target_genome, bitscore, query_length, subject_length).
    Returns ({(source_genome, target_genome): (a, b)}, stats).
    """
    pairs_by_genome_pair: dict[tuple[int, int], list[tuple[float, float]]] = defaultdict(list)
    for source_genome, target_genome, bitscore, query_length, subject_length in records:
        if bitscore <= 0 or query_length <= 0 or subject_length <= 0:
            continue
        pairs_by_genome_pair[(source_genome, target_genome)].append(
            (query_length * subject_length, bitscore)
        )

    ab_by_pair: dict[tuple[int, int], tuple[float, float]] = {}
    fitted_pairs = 0
    fallback_pairs = 0
    for key, pairs in pairs_by_genome_pair.items():
        a, b, used_fallback = fit_pair(pairs, min_hits=min_hits, percentile=percentile, fallback=fallback)
        ab_by_pair[key] = (a, b)
        if used_fallback:
            fallback_pairs += 1
        else:
            fitted_pairs += 1

    stats = {
        "total_pairs": len(ab_by_pair),
        "fitted_pairs": fitted_pairs,
        "fallback_pairs": fallback_pairs,
    }
    return ab_by_pair, stats


def normalize_bitscore(bitscore: float, lq: float, lh: float, a: float, b: float) -> float:
    """S_norm = S / (10**b * (Lq*Lh)**a). Falls back to raw bitscore on invalid input."""
    if bitscore <= 0 or not math.isfinite(bitscore):
        return bitscore
    lf = lq * lh
    if lf <= 0:
        return bitscore
    try:
        denom = (10.0**b) * (lf**a)
    except (OverflowError, ValueError):
        return bitscore
    if not math.isfinite(denom) or denom <= 0:
        return bitscore
    normalized = bitscore / denom
    if not math.isfinite(normalized):
        return bitscore
    return normalized


def load_protein_lengths(sequence_fasta: Path) -> dict[int, int]:
    """Load protein lengths from an indexed FASTA file (header format: '>index|protein_id')."""
    lengths: dict[int, int] = {}
    current_index: int | None = None
    current_length = 0
    with sequence_fasta.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_index is not None:
                    lengths[current_index] = current_length
                current_index = int(line[1:].split("|", 1)[0])
                current_length = 0
            else:
                current_length += len(line)
    if current_index is not None:
        lengths[current_index] = current_length
    return lengths


def _fit_and_rewrite_initial_network_legacy(
    network_path: Path,
    genome_by_protein_index: dict[int, int],
    length_by_protein_index: dict[int, int],
    params_path: Path,
    min_hits: int = DEFAULT_MIN_HITS,
    percentile: float = DEFAULT_PERCENTILE,
    fallback: tuple[float, float] = DEFAULT_FALLBACK,
) -> dict[str, int]:
    """Two-pass post-processing of the initial network TSV for `normbitscore` weighting.

    Pass 1: stream the network, group (Lf, bitscore) by directed genome pair, fit (a, b).
    Pass 2: stream the network again, rewrite the `weight` column with normalized values.
    Persists `{(source_genome, target_genome): (a, b)}` to `params_path` for Stage 2 reuse.
    """

    def _iter_rows(path: Path):
        with path.open("r", encoding="utf-8") as handle:
            header = handle.readline().rstrip("\n").split("\t")
            idx = {name: position for position, name in enumerate(header)}
            for raw_line in handle:
                fields = raw_line.rstrip("\n").split("\t")
                if len(fields) < len(header):
                    continue
                yield idx, fields

    def _genome_pair(idx: dict[str, int], fields: list[str]) -> tuple[int | None, int | None, int, int, float]:
        source = int(fields[idx["source_protein_index"]])
        target = int(fields[idx["target_protein_index"]])
        bitscore = float(fields[idx["bitscore"]])
        source_genome = genome_by_protein_index.get(source)
        target_genome = genome_by_protein_index.get(target)
        return source_genome, target_genome, source, target, bitscore

    def _records() -> Iterable[tuple[int, int, float, float, float]]:
        for idx, fields in _iter_rows(network_path):
            source_genome, target_genome, source, target, bitscore = _genome_pair(idx, fields)
            if source_genome is None or target_genome is None:
                continue
            lq = length_by_protein_index.get(source, 0)
            lh = length_by_protein_index.get(target, 0)
            yield source_genome, target_genome, bitscore, float(lq), float(lh)

    ab_by_pair, stats = fit_per_pair(_records(), min_hits=min_hits, percentile=percentile, fallback=fallback)

    tmp_path = network_path.with_suffix(".tmp.tsv")
    fallback_edges = 0
    with network_path.open("r", encoding="utf-8") as src, tmp_path.open("w", encoding="utf-8", newline="") as dst:
        header_line = src.readline()
        dst.write(header_line)
        header = header_line.rstrip("\n").split("\t")
        idx = {name: position for position, name in enumerate(header)}
        for raw_line in src:
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) < len(header):
                dst.write(raw_line)
                continue
            source_genome, target_genome, source, target, bitscore = _genome_pair(idx, fields)
            lq = length_by_protein_index.get(source, 0)
            lh = length_by_protein_index.get(target, 0)
            ab = ab_by_pair.get((source_genome, target_genome)) if source_genome is not None and target_genome is not None else None
            if ab is None or lq <= 0 or lh <= 0 or bitscore <= 0:
                new_weight = bitscore
                fallback_edges += 1
            else:
                a, b = ab
                new_weight = normalize_bitscore(bitscore, float(lq), float(lh), a, b)
            fields[idx["weight"]] = f"{new_weight:.6g}"
            dst.write("\t".join(fields) + "\n")
    atomic_replace(tmp_path, network_path)

    write_json(
        params_path,
        {
            "min_hits": min_hits,
            "percentile": percentile,
            "fallback_a": fallback[0],
            "fallback_b": fallback[1],
            "ab_by_pair": {f"{source}_{target}": [a, b] for (source, target), (a, b) in ab_by_pair.items()},
        },
    )

    stats["fallback_edges"] = fallback_edges
    return stats


def load_normalization_params(params_path: Path) -> tuple[dict[tuple[int, int], tuple[float, float]], tuple[float, float]]:
    """Load persisted (a, b) per genome pair plus the fallback (a, b)."""
    from nwnet.core.io_utils import read_json

    data = read_json(params_path)
    ab_by_pair: dict[tuple[int, int], tuple[float, float]] = {}
    for key, value in data.get("ab_by_pair", {}).items():
        source_str, target_str = key.split("_", 1)
        ab_by_pair[(int(source_str), int(target_str))] = (float(value[0]), float(value[1]))
    fallback = (float(data.get("fallback_a", DEFAULT_FALLBACK[0])), float(data.get("fallback_b", DEFAULT_FALLBACK[1])))
    return ab_by_pair, fallback


FAST_READ_CHUNK_ROWS = 4_000_000


def fit_pair_arrays(
    lf: np.ndarray,
    score: np.ndarray,
    min_hits: int = DEFAULT_MIN_HITS,
    percentile: float = DEFAULT_PERCENTILE,
    fallback: tuple[float, float] = DEFAULT_FALLBACK,
) -> tuple[float, float, bool]:
    """Array version of fit_pair (same filtering, binning and polyfit), rows in file order."""
    usable = (lf > 0) & (score > 0)
    lf = lf[usable]
    score = score[usable]
    n = lf.shape[0]
    if n < min_hits:
        return fallback[0], fallback[1], True
    if n >= 100:
        if n > 5000:
            bin_size = 1000
        elif n > 1000:
            bin_size = 200
        else:
            bin_size = 20
        order = np.argsort(lf, kind="stable")
        lf = lf[order]
        score = score[order]
        keep = np.zeros(n, dtype=bool)
        for start in range(0, n, bin_size):
            bin_scores = score[start : start + bin_size]
            threshold = float(np.percentile(bin_scores, percentile))
            keep[start : start + bin_size] = bin_scores >= threshold
        lf = lf[keep]
        score = score[keep]
    if lf.shape[0] < 2:
        return fallback[0], fallback[1], True
    try:
        a, b = np.polyfit(np.log10(lf), np.log10(score), deg=1)
    except (np.linalg.LinAlgError, ValueError):
        return fallback[0], fallback[1], True
    if not math.isfinite(a) or not math.isfinite(b):
        return fallback[0], fallback[1], True
    return float(a), float(b), False


def _read_network_columns(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    with path.open("r", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        columns = tuple(header.index(name) for name in ("source_protein_index", "target_protein_index", "bitscore"))
        parts: list[np.ndarray] = []
        while True:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                chunk = np.loadtxt(
                    handle, delimiter="\t", usecols=columns, dtype=np.float64, ndmin=2, max_rows=FAST_READ_CHUNK_ROWS
                )
            if chunk.shape[0] == 0:
                break
            parts.append(chunk)
    if not parts:
        empty = np.zeros(0, dtype=np.float64)
        return empty.astype(np.int64), empty.astype(np.int64), empty
    data = np.concatenate(parts) if len(parts) > 1 else parts[0]
    return data[:, 0].astype(np.int64), data[:, 1].astype(np.int64), np.ascontiguousarray(data[:, 2])


def _fast_fit_and_rewrite(
    network_path: Path,
    genome_by_protein_index: dict[int, int],
    length_by_protein_index: dict[int, int],
    params_path: Path,
    min_hits: int,
    percentile: float,
    fallback: tuple[float, float],
) -> dict[str, int]:
    source, target, bitscore = _read_network_columns(network_path)
    size = max(max(genome_by_protein_index, default=0), max(length_by_protein_index, default=0)) + 1
    size = max(size, int(source.max()) + 1 if source.size else 1, int(target.max()) + 1 if target.size else 1)
    genome_of = np.full(size, -1, dtype=np.int64)
    for index, genome in genome_by_protein_index.items():
        genome_of[index] = genome
    length_of = np.zeros(size, dtype=np.float64)
    for index, length in length_by_protein_index.items():
        length_of[index] = float(length)
    source_genome = genome_of[source]
    target_genome = genome_of[target]
    query_length = length_of[source]
    subject_length = length_of[target]
    lf = query_length * subject_length
    genome_known = (source_genome >= 0) & (target_genome >= 0)

    fit_rows = np.flatnonzero(genome_known & (bitscore > 0) & (query_length > 0) & (subject_length > 0))
    group_key = (source_genome[fit_rows] << 32) | target_genome[fit_rows]
    order = np.argsort(group_key, kind="stable")
    sorted_rows = fit_rows[order]
    sorted_keys = group_key[order]
    starts = np.flatnonzero(np.concatenate(([True], sorted_keys[1:] != sorted_keys[:-1]))) if sorted_keys.size else np.zeros(0, dtype=np.int64)
    ends = np.concatenate((starts[1:], [sorted_keys.size])) if starts.size else starts
    # Python dicts keep first-appearance order of genome pairs in the file.
    first_row = np.array([sorted_rows[start] for start in starts], dtype=np.int64) if starts.size else starts
    group_order = np.argsort(first_row, kind="stable")

    ab_by_pair: dict[tuple[int, int], tuple[float, float]] = {}
    fitted_pairs = 0
    fallback_pairs = 0
    for group in group_order.tolist():
        rows = np.sort(sorted_rows[starts[group] : ends[group]])
        key = int(sorted_keys[starts[group]])
        a, b, used_fallback = fit_pair_arrays(lf[rows], bitscore[rows], min_hits, percentile, fallback)
        ab_by_pair[(key >> 32, key & 0xFFFFFFFF)] = (a, b)
        if used_fallback:
            fallback_pairs += 1
        else:
            fitted_pairs += 1
    stats = {"total_pairs": len(ab_by_pair), "fitted_pairs": fitted_pairs, "fallback_pairs": fallback_pairs}

    new_weight = bitscore.copy()
    normalized_rows = np.zeros(source.shape[0], dtype=bool)
    if ab_by_pair:
        pair_keys = np.array([(g1 << 32) | g2 for g1, g2 in ab_by_pair], dtype=np.int64)
        a_values = np.array([ab[0] for ab in ab_by_pair.values()], dtype=np.float64)
        b_values = np.array([ab[1] for ab in ab_by_pair.values()], dtype=np.float64)
        row_keys = (source_genome << 32) | target_genome
        key_order = np.argsort(pair_keys)
        sorted_pair_keys = pair_keys[key_order]
        position = np.searchsorted(sorted_pair_keys, row_keys)
        position[position >= sorted_pair_keys.shape[0]] = sorted_pair_keys.shape[0] - 1
        has_ab = genome_known & (sorted_pair_keys[position] == row_keys)
        candidate = has_ab & (query_length > 0) & (subject_length > 0) & (bitscore > 0)
        idx = np.flatnonzero(candidate)
        slot = key_order[position[idx]]
        a_row = a_values[slot]
        b_row = b_values[slot]
        with np.errstate(all="ignore"):
            denom = np.power(10.0, b_row) * np.power(lf[idx], a_row)
            normalized = bitscore[idx] / denom
        valid = np.isfinite(bitscore[idx]) & np.isfinite(denom) & (denom > 0) & np.isfinite(normalized)
        new_weight[idx[valid]] = normalized[valid]
        normalized_rows[idx[valid]] = True
    fallback_edges = int(source.shape[0] - np.count_nonzero(candidate)) if ab_by_pair else int(source.shape[0])

    tmp_path = network_path.with_suffix(".tmp.tsv")
    with network_path.open("r", encoding="utf-8") as src, tmp_path.open("w", encoding="utf-8", newline="") as dst:
        header_line = src.readline()
        dst.write(header_line)
        header = header_line.rstrip("\n").split("\t")
        weight_column = header.index("weight")
        row = 0
        total = new_weight.shape[0]
        while row < total:
            lines = src.readlines(1 << 26)
            if not lines:
                break
            weights = new_weight[row : row + len(lines)].tolist()
            out = []
            for line, value in zip(lines, weights):
                fields = line.rstrip("\n").split("\t")
                fields[weight_column] = f"{value:.6g}"
                out.append("\t".join(fields))
            dst.write("\n".join(out) + "\n")
            row += len(lines)
        if row != total:
            raise ValueError("network row count changed while rewriting")
    atomic_replace(tmp_path, network_path)

    write_json(
        params_path,
        {
            "min_hits": min_hits,
            "percentile": percentile,
            "fallback_a": fallback[0],
            "fallback_b": fallback[1],
            "ab_by_pair": {f"{src_g}_{tgt_g}": [a, b] for (src_g, tgt_g), (a, b) in ab_by_pair.items()},
        },
    )
    stats["fallback_edges"] = fallback_edges
    return stats


def fit_and_rewrite_initial_network(
    network_path: Path,
    genome_by_protein_index: dict[int, int],
    length_by_protein_index: dict[int, int],
    params_path: Path,
    min_hits: int = DEFAULT_MIN_HITS,
    percentile: float = DEFAULT_PERCENTILE,
    fallback: tuple[float, float] = DEFAULT_FALLBACK,
) -> dict[str, int]:
    """Fit (a, b) per directed genome pair and rewrite the weight column (numpy fast path)."""
    try:
        return _fast_fit_and_rewrite(
            network_path,
            genome_by_protein_index,
            length_by_protein_index,
            params_path,
            min_hits,
            percentile,
            fallback,
        )
    except Exception:
        return _fit_and_rewrite_initial_network_legacy(
            network_path,
            genome_by_protein_index,
            length_by_protein_index,
            params_path,
            min_hits,
            percentile,
            fallback,
        )
