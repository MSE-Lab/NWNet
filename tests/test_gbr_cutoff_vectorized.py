from __future__ import annotations

import random
from pathlib import Path

import pytest

from nwnet.network_optimization.base_filters import _apply_base_filter, write_base_filter_from_file
from nwnet.network_optimization.graph_io import ProteinInfo, iter_initial_network, read_weighted_network


def _proteins(count: int, genomes: int) -> dict[int, ProteinInfo]:
    return {
        index: ProteinInfo(index, f"p{index}", index % genomes, f"g{index % genomes}", f"p{index}")
        for index in range(count)
    }


def _write_edges(path: Path, edges) -> None:
    lines = ["source_protein_index\ttarget_protein_index\tweight\tidentity"]
    lines += [f"{s}\t{t}\t{w}\t50" for s, t, w in edges]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


@pytest.mark.parametrize("method", ["cutoff", "GBR", "GBR_MAD"])
def test_vectorized_matches_reference(tmp_path: Path, method: str) -> None:
    for seed in range(6):
        rng = random.Random(seed)
        proteins = _proteins(60, 5)
        edges = [
            (rng.randrange(60), rng.randrange(60), float(rng.choice([0.2, 0.5, 0.5, 0.8, 1.0])))
            for _ in range(900)
        ]
        src = tmp_path / f"in{seed}.tsv"
        out = tmp_path / f"out{seed}.tsv"
        _write_edges(src, edges)
        expected = list(_apply_base_filter(lambda: iter_initial_network(src), proteins, method, 0.5))
        count = write_base_filter_from_file(src, out, proteins, method, 0.5)
        actual = read_weighted_network(out)
        assert count == len(expected)
        assert [(e.source, e.target, e.weight) for e in actual] == [
            (e.source, e.target, float(f"{e.weight:.6g}")) for e in expected
        ]


@pytest.mark.parametrize("method", ["cutoff", "GBR", "GBR_MAD"])
def test_vectorized_empty(tmp_path: Path, method: str) -> None:
    src = tmp_path / "in.tsv"
    _write_edges(src, [])
    assert write_base_filter_from_file(src, tmp_path / "out.tsv", _proteins(4, 2), method, 0.5) == 0
