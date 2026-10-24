from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

from nwnet.compare.loader import ClusterSet, detect_file_format, load_cluster_set, resolve_cluster_file


@dataclass(slots=True)
class PanGenomeData:
    cluster_set: ClusterSet
    gene_to_genome: dict[str, str]
    genomes: list[str]


def load_genome_map(path: Path | str) -> dict[str, str]:
    """Load an explicit gene_id -> genome mapping file (two-column TSV)."""
    mapping: dict[str, str] = {}
    p = Path(path)
    with p.open("r", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh, delimiter="\t")
        for row in reader:
            if len(row) < 2:
                continue
            gene, genome = row[0].strip(), row[1].strip()
            if not gene or not genome:
                continue
            low = gene.lower()
            if low in ("gene", "gene_id", "protein", "protein_id", "seq", "seq_id", "id"):
                continue
            mapping[gene] = genome
    return mapping


def infer_genome_from_orthofinder_tsv(path: Path) -> dict[str, str]:
    """Parse an OrthoFinder-style matrix TSV directly to build gene -> genome using column headers."""
    mapping: dict[str, str] = {}
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None)
        if not header:
            return mapping
        genome_columns = header[1:]
        for row in reader:
            if not row:
                continue
            for idx, genome in enumerate(genome_columns, start=1):
                if idx >= len(row):
                    continue
                cell = row[idx].strip()
                if not cell:
                    continue
                for gene in (g.strip() for g in cell.split(",")):
                    if gene:
                        mapping[gene] = genome
    return mapping


def _pick_best_delimiter(genes: list[str], preferred: str) -> str:
    """Pick the most sensible delimiter among a few common candidates.

    Tries the user-supplied delimiter first; if it does not yield a usable
    grouping (more than one but fewer than len(genes) distinct prefixes),
    falls back to other common separators (e.g. '|').

    A candidate whose prefixes still contain '|' is deprioritised: NWNet writes
    protein IDs as '<genome_id>|<local_id>', so splitting 'A|A_1' on '_' would
    yield the misleading genome name 'A|A' instead of 'A'.
    """
    sample = genes if len(genes) <= 5000 else genes[:5000]
    candidates = [preferred] + [d for d in ("|", "_") if d != preferred]
    fallback: str | None = None
    for delim in candidates:
        prefixes = {g.split(delim, 1)[0] if delim in g else g for g in sample}
        if not 1 < len(prefixes) < len(sample):
            continue
        if delim != "|" and any("|" in prefix for prefix in prefixes):
            if fallback is None:
                fallback = delim
            continue
        return delim
    return fallback if fallback is not None else preferred


def infer_genome_from_gene_ids(genes: list[str], delimiter: str = "_") -> dict[str, str]:
    """Infer genome names by taking the prefix of each gene id before the chosen delimiter."""
    chosen_delimiter = _pick_best_delimiter(genes, delimiter)
    mapping: dict[str, str] = {}
    for gene in genes:
        if chosen_delimiter in gene:
            prefix = gene.split(chosen_delimiter, 1)[0]
        else:
            prefix = gene
        mapping[gene] = prefix
    return mapping


def load_pan_input(
    path: Path | str,
    name: str = "Dataset",
    file_format: str = "auto",
    genome_map_path: Path | str | None = None,
    genome_delimiter: str = "_",
) -> PanGenomeData:
    resolved_path = resolve_cluster_file(path)
    fmt = detect_file_format(resolved_path) if file_format == "auto" else file_format.lower()

    cluster_set = load_cluster_set(path, name=name, file_format=file_format)
    all_genes = list(cluster_set.gene_to_cluster.keys())

    if genome_map_path is not None:
        gene_to_genome = load_genome_map(genome_map_path)
        missing = [g for g in all_genes if g not in gene_to_genome]
        if missing:
            raise ValueError(
                f"--genome-map does not cover {len(missing)} gene(s) present in the cluster file "
                f"(e.g. {missing[:5]!r}). Please provide a complete mapping."
            )
    elif fmt in ("orthofinder_tsv", "matrix_tsv", "tsv_matrix"):
        gene_to_genome = infer_genome_from_orthofinder_tsv(resolved_path)
        missing = [g for g in all_genes if g not in gene_to_genome]
        if missing:
            raise ValueError(
                f"Failed to infer genome assignment for {len(missing)} gene(s) from the OrthoFinder-style "
                f"header columns (e.g. {missing[:5]!r}). Please provide --genome-map explicitly."
            )
    else:
        gene_to_genome = infer_genome_from_gene_ids(all_genes, delimiter=genome_delimiter)
        distinct = set(gene_to_genome.values())
        if len(distinct) <= 1:
            raise ValueError(
                f"Could not infer more than one genome from gene ids using delimiter '{genome_delimiter}'. "
                "Please provide --genome-map explicitly or adjust --genome-delimiter."
            )
        if len(distinct) >= len(all_genes):
            raise ValueError(
                "Genome inference produced as many distinct genomes as genes, which is almost certainly wrong. "
                "Please provide --genome-map explicitly or adjust --genome-delimiter."
            )

    genomes = sorted(set(gene_to_genome.values()))
    return PanGenomeData(cluster_set=cluster_set, gene_to_genome=gene_to_genome, genomes=genomes)
