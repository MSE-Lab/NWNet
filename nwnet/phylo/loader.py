from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from nwnet.initial_network.fasta import FASTA_EXTENSIONS, parse_fasta
from nwnet.pan.loader import PanGenomeData


@dataclass(slots=True)
class GeneAlphabetInfo:
    is_nucleotide: bool
    sampled_chars: int


def discover_fasta_files(fasta_dir: Path | str) -> list[Path]:
    p = Path(fasta_dir)
    if not p.exists() or not p.is_dir():
        raise FileNotFoundError(f"FASTA directory does not exist: {p}")
    files = sorted(f for f in p.iterdir() if f.is_file() and f.suffix.lower() in FASTA_EXTENSIONS)
    if not files:
        raise FileNotFoundError(f"No FASTA files (extensions {sorted(FASTA_EXTENSIONS)}) found in {p}")
    return files


def load_gene_sequences(fasta_dir: Path | str) -> dict[str, str]:
    """Parse every FASTA file in `fasta_dir` and return a gene_id -> sequence map.

    Gene IDs are taken as the first whitespace-separated token of each FASTA
    header, matching how OrthoFinder-style orthogroup files reference genes.
    """
    sequences: dict[str, str] = {}
    for fasta_path in discover_fasta_files(fasta_dir):
        for gene_id, seq in parse_fasta(fasta_path):
            if gene_id in sequences:
                raise ValueError(f"Duplicate gene ID '{gene_id}' found while parsing FASTA files in {fasta_dir}")
            sequences[gene_id] = seq
    return sequences


def detect_alphabet(sequences: dict[str, str], sample_genes: int = 20) -> GeneAlphabetInfo:
    """Heuristically decide whether sequences are nucleotide or protein."""
    nucleotide_letters = set("ACGTUN")
    sampled = 0
    nt_like = 0
    for seq in list(sequences.values())[:sample_genes]:
        for ch in seq.upper():
            sampled += 1
            if ch in nucleotide_letters:
                nt_like += 1
    is_nt = sampled > 0 and (nt_like / sampled) > 0.9
    return GeneAlphabetInfo(is_nucleotide=is_nt, sampled_chars=sampled)


def select_single_copy_genes(
    single_copy_core: list[str],
    max_genes: int | None = None,
    seed: int = 42,
) -> list[str]:
    """Optionally subsample the single-copy core orthogroup list for speed."""
    genes = sorted(single_copy_core)
    if max_genes is not None and max_genes > 0 and len(genes) > max_genes:
        import random

        rng = random.Random(seed)
        genes = sorted(rng.sample(genes, max_genes))
    return genes


def extract_gene_records(
    data: PanGenomeData,
    cluster_ids: list[str],
    sequences: dict[str, str],
) -> tuple[dict[str, dict[str, str]], list[str]]:
    """Build per-orthogroup {genome_id -> sequence} maps for the given cluster IDs.

    Returns (records, skipped_cluster_ids). A cluster is skipped if any of its
    genes cannot be found in `sequences` (e.g. sequence FASTA does not match
    the orthogroup file).
    """
    records: dict[str, dict[str, str]] = {}
    skipped: list[str] = []
    for cid in cluster_ids:
        genes = data.cluster_set.clusters.get(cid, [])
        per_genome: dict[str, str] = {}
        ok = True
        for gene in genes:
            genome = data.gene_to_genome.get(gene)
            seq = sequences.get(gene)
            if genome is None or seq is None:
                ok = False
                break
            per_genome[genome] = seq
        if not ok or len(per_genome) != len(data.genomes):
            skipped.append(cid)
            continue
        records[cid] = per_genome
    return records, skipped
