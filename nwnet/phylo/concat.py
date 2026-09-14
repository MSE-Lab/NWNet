from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from nwnet.initial_network.fasta import parse_fasta


@dataclass(slots=True)
class GenePartition:
    cluster_id: str
    start: int  # 1-based, inclusive
    end: int  # 1-based, inclusive
    length: int


def parse_alignment(path: Path) -> dict[str, str]:
    """Parse an aligned FASTA file into a {header -> aligned_sequence} map."""
    return {header: seq for header, seq in parse_fasta(path)}


def concatenate_alignments(
    alignments: dict[str, dict[str, str]],
    genomes: list[str],
) -> tuple[dict[str, str], list[GenePartition]]:
    """Concatenate per-orthogroup alignments into a single supermatrix.

    `alignments` maps cluster_id -> {genome -> aligned_sequence}. Genomes
    missing from a given alignment are padded with gap ('-') characters of
    that alignment's length. Cluster IDs are processed in sorted order for
    reproducibility.
    """
    supermatrix: dict[str, list[str]] = {g: [] for g in genomes}
    partitions: list[GenePartition] = []
    offset = 0

    for cid in sorted(alignments.keys()):
        per_genome = alignments[cid]
        lengths = {len(seq) for seq in per_genome.values()}
        if len(lengths) != 1:
            raise ValueError(f"Alignment for orthogroup '{cid}' has inconsistent sequence lengths: {lengths}")
        aln_len = lengths.pop() if lengths else 0
        if aln_len == 0:
            continue

        for genome in genomes:
            seq = per_genome.get(genome, "-" * aln_len)
            supermatrix[genome].append(seq)

        partitions.append(
            GenePartition(cluster_id=cid, start=offset + 1, end=offset + aln_len, length=aln_len)
        )
        offset += aln_len

    joined = {genome: "".join(chunks) for genome, chunks in supermatrix.items()}
    return joined, partitions
