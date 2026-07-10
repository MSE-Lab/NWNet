from __future__ import annotations

from itertools import combinations
from pathlib import Path

from nwnet.core.io_utils import ensure_dir

from .loader import ProteinInfo
from .summary import OrthogroupRecord


def write_pairwise_benchmark(path: Path, orthogroups: list[OrthogroupRecord], proteins: dict[int, ProteinInfo]) -> int:
    pairs: set[tuple[str, str]] = set()
    for og in orthogroups:
        for left, right in combinations(og.protein_indices, 2):
            left_protein = proteins[left]
            right_protein = proteins[right]
            if left_protein.genome_index == right_protein.genome_index:
                continue
            pair = tuple(sorted([left_protein.protein_id, right_protein.protein_id]))
            pairs.add((pair[0], pair[1]))
    ensure_dir(path.parent)
    with path.open("w", encoding="utf-8", newline="") as handle:
        for left, right in sorted(pairs):
            handle.write(f"{left}\t{right}\n")
    return len(pairs)

