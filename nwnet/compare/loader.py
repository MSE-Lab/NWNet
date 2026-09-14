from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path


@dataclass(slots=True)
class ClusterSet:
    name: str
    clusters: dict[str, list[str]]  # cluster_id -> list of gene_ids
    gene_to_cluster: dict[str, str] = field(default_factory=dict)
    source_path: Path | None = None

    def __post_init__(self) -> None:
        if not self.gene_to_cluster:
            for cid, genes in self.clusters.items():
                for g in genes:
                    self.gene_to_cluster[g] = cid

    @property
    def gene_count(self) -> int:
        return len(self.gene_to_cluster)

    @property
    def cluster_count(self) -> int:
        return len(self.clusters)

    @property
    def singletons_count(self) -> int:
        return sum(1 for genes in self.clusters.values() if len(genes) == 1)


def resolve_cluster_file(path: Path | str) -> Path:
    p = Path(path).resolve()
    if not p.exists():
        raise FileNotFoundError(f"Path does not exist: {p}")
    if p.is_file():
        return p
    if p.is_dir():
        candidates = [
            p / "Orthogroups" / "Orthogroups.txt",
            p / "Orthogroups" / "Orthogroups.tsv",
            p / "Orthogroups.txt",
            p / "Orthogroups.tsv",
            p / "clusters.tsv",
            p / "clusters.txt",
        ]
        for c in candidates:
            if c.is_file():
                return c
        raise FileNotFoundError(
            f"Directory {p} does not contain standard orthogroup files (e.g. Orthogroups/Orthogroups.txt or Orthogroups.tsv)"
        )
    raise ValueError(f"Invalid path type: {p}")


def detect_file_format(path: Path) -> str:
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        first_line = fh.readline().strip()
        second_line = fh.readline().strip()

    if not first_line:
        return "empty"

    # Check for Orthogroups.txt format: "OG0000000: gene1 gene2 ..."
    if ":" in first_line and not first_line.startswith("#"):
        prefix, _ = first_line.split(":", 1)
        if "\t" not in prefix:
            return "txt"

    # Check for TSV with header
    if "\t" in first_line:
        first_cols = [c.strip() for c in first_line.split("\t")]
        first_col_lower = first_cols[0].lower()
        if first_col_lower in ("orthogroup", "og", "og_id", "cluster", "cluster_id", "group"):
            # If there are > 2 columns, it is likely OrthoFinder table
            if len(first_cols) > 2:
                return "orthofinder_tsv"
            # 2 columns with header
            return "two_column_tsv"
        # If second line exists and has tabs
        if len(first_cols) == 2:
            return "two_column_tsv"
        if len(first_cols) > 2:
            return "orthofinder_tsv"

    return "txt"


def load_nwnet_txt(path: Path) -> dict[str, list[str]]:
    clusters: dict[str, list[str]] = {}
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if ":" in line:
                cid, rest = line.split(":", 1)
                genes = [g for g in rest.split() if g]
            else:
                parts = line.split()
                cid = parts[0]
                genes = parts[1:]
            clusters[cid.strip()] = genes
    return clusters


def load_orthofinder_tsv(path: Path) -> dict[str, list[str]]:
    clusters: dict[str, list[str]] = {}
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader, None)
        if not header:
            return clusters
        for row in reader:
            if not row:
                continue
            cid = row[0].strip()
            if not cid:
                continue
            genes: list[str] = []
            for cell in row[1:]:
                cell = cell.strip()
                if not cell:
                    continue
                # comma-separated in OrthoFinder
                items = [g.strip() for g in cell.split(",") if g.strip()]
                genes.extend(items)
            clusters[cid] = genes
    return clusters


def load_two_column_tsv(path: Path) -> dict[str, list[str]]:
    raw_pairs: list[tuple[str, str]] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh, delimiter="\t")
        first_row = next(reader, None)
        if not first_row:
            return {}
        # check if first row is header
        has_header = False
        if len(first_row) >= 2:
            c0, c1 = first_row[0].strip().lower(), first_row[1].strip().lower()
            if any(k in c0 for k in ("gene", "protein", "seq", "id", "cluster", "og", "group")) or \
               any(k in c1 for k in ("gene", "protein", "seq", "id", "cluster", "og", "group")):
                has_header = True
            else:
                raw_pairs.append((first_row[0].strip(), first_row[1].strip()))

        for row in reader:
            if len(row) >= 2:
                raw_pairs.append((row[0].strip(), row[1].strip()))

    if not raw_pairs:
        return {}

    # Determine which column is cluster_id and which is gene_id
    col0_unique = len({p[0] for p in raw_pairs})
    col1_unique = len({p[1] for p in raw_pairs})

    clusters: dict[str, list[str]] = {}
    if col0_unique >= col1_unique:
        # col0 is likely gene, col1 is cluster
        for gene, cluster in raw_pairs:
            if cluster not in clusters:
                clusters[cluster] = []
            clusters[cluster].append(gene)
    else:
        # col0 is cluster, col1 is gene
        for cluster, gene in raw_pairs:
            if cluster not in clusters:
                clusters[cluster] = []
            clusters[cluster].append(gene)

    return clusters


def load_cluster_set(path: Path | str, name: str = "Dataset", file_format: str = "auto") -> ClusterSet:
    resolved_path = resolve_cluster_file(path)
    if file_format == "auto":
        fmt = detect_file_format(resolved_path)
    else:
        fmt = file_format.lower()

    if fmt in ("txt", "nwnet_txt"):
        clusters = load_nwnet_txt(resolved_path)
    elif fmt in ("orthofinder_tsv", "matrix_tsv", "tsv_matrix"):
        clusters = load_orthofinder_tsv(resolved_path)
    elif fmt in ("two_column_tsv", "two_column", "tsv"):
        clusters = load_two_column_tsv(resolved_path)
    else:
        # Fallback detection
        try:
            clusters = load_nwnet_txt(resolved_path)
        except Exception:
            clusters = load_orthofinder_tsv(resolved_path)

    gene_to_cluster: dict[str, str] = {}
    cleaned_clusters: dict[str, list[str]] = {}
    for cid, genes in clusters.items():
        unique_genes = list(dict.fromkeys(genes))
        if unique_genes:
            cleaned_clusters[cid] = unique_genes
            for g in unique_genes:
                gene_to_cluster[g] = cid

    return ClusterSet(
        name=name,
        clusters=cleaned_clusters,
        gene_to_cluster=gene_to_cluster,
        source_path=resolved_path,
    )
