from __future__ import annotations

import random
from pathlib import Path

from nwnet.network_optimization.base_filters import (
    _apply_base_filter,
    write_base_filter_from_file,
)
from nwnet.network_optimization.graph_io import EdgeRecord, ProteinInfo, iter_initial_network, read_weighted_network


def _proteins(count: int, genomes: int) -> dict[int, ProteinInfo]:
    return {
        index: ProteinInfo(index, f"p{index}", index % genomes, f"g{index % genomes}", f"p{index}")
        for index in range(count)
    }


def _write_edges(path: Path, edges: list[tuple[int, int, float]]) -> None:
    lines = ["source_protein_index\ttarget_protein_index\tweight\tidentity"]
    lines += [f"{s}\t{t}\t{w}\t50" for s, t, w in edges]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_vectorized_rbh_matches_reference(tmp_path: Path) -> None:
    for seed in range(5):
        rng = random.Random(seed)
        proteins = _proteins(60, 5)
        edges = [
            (rng.randrange(60), rng.randrange(60), float(rng.choice([0.2, 0.5, 0.5, 0.8, 1.0])))
            for _ in range(900)
        ]
        src = tmp_path / f"in{seed}.tsv"
        out = tmp_path / f"out{seed}.tsv"
        _write_edges(src, edges)
        expected = list(
            _apply_base_filter(lambda: iter_initial_network(src), proteins, "RBH", 0.0)
        )
        count = write_base_filter_from_file(src, out, proteins, "RBH", 0.0)
        got = read_weighted_network(out)
        assert count == len(expected) == len(got)
        assert sorted((e.source, e.target, round(e.weight, 5)) for e in got) == sorted(
            (e.source, e.target, round(e.weight, 5)) for e in expected
        )


def test_vectorized_rbh_empty(tmp_path: Path) -> None:
    src = tmp_path / "in.tsv"
    out = tmp_path / "out.tsv"
    _write_edges(src, [])
    assert write_base_filter_from_file(src, out, _proteins(4, 2), "RBH", 0.0) == 0
