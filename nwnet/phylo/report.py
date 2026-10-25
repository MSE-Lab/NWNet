from __future__ import annotations

import json
import shutil
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass, field
from pathlib import Path

from nwnet.core.progress import log, progress_bar, stage
from nwnet.pan.loader import PanGenomeData
from nwnet.pan.stats import compute_pan_stats
from nwnet.phylo.align import run_mafft, write_fasta
from nwnet.phylo.concat import GenePartition, concatenate_alignments, parse_alignment
from nwnet.phylo.external import find_executable
from nwnet.phylo.loader import (
    detect_alphabet,
    extract_gene_records,
    load_gene_sequences,
    select_single_copy_genes,
)
from nwnet.phylo.trim import run_trimal
from nwnet.phylo.tree import run_fasttree


@dataclass(slots=True)
class PhyloResult:
    name: str
    source: str
    genomes: list[str]
    n_single_copy_core: int
    n_genes_selected: int
    n_genes_used: int
    n_genes_skipped: int
    skipped_cluster_ids: list[str]
    supermatrix_length: int
    is_nucleotide: bool
    trimal_mode: str
    partitions: list[GenePartition] = field(default_factory=list)
    tree_newick: str | None = None
    tree_path: str | None = None
    supermatrix_path: str | None = None


def _align_and_trim_one(
    cluster_id: str,
    per_genome_seqs: dict[str, str],
    work_dir: Path,
    mafft_bin: str,
    trimal_bin: str,
    trimal_mode: str,
    threads: int,
) -> tuple[str, dict[str, str] | None, str | None]:
    """Align and trim a single orthogroup. Returns (cluster_id, trimmed_alignment_or_None, error_or_None)."""
    raw_fasta = work_dir / f"{cluster_id}.raw.fasta"
    aligned_fasta = work_dir / f"{cluster_id}.aligned.fasta"
    trimmed_fasta = work_dir / f"{cluster_id}.trimmed.fasta"
    try:
        write_fasta(per_genome_seqs, raw_fasta)
        run_mafft(raw_fasta, aligned_fasta, mafft_bin=mafft_bin, threads=threads)
        run_trimal(aligned_fasta, trimmed_fasta, trimal_bin=trimal_bin, mode=trimal_mode)
        trimmed = parse_alignment(trimmed_fasta)
        if not trimmed or any(len(seq) == 0 for seq in trimmed.values()):
            return cluster_id, None, "trimmed alignment is empty (all columns removed by trimAl)"
        return cluster_id, trimmed, None
    except Exception as exc:  # noqa: BLE001 - surfaced to caller for reporting
        return cluster_id, None, str(exc)


def run_phylo_analysis(
    data: PanGenomeData,
    fasta_dir: Path | str,
    output_dir: Path | str,
    core_threshold: float = 0.99,
    max_genes: int | None = None,
    min_genes: int = 4,
    trimal_mode: str = "automated1",
    mafft_bin: str = "mafft",
    trimal_bin: str = "trimal",
    fasttree_bin: str = "FastTree",
    threads: int = 1,
    jobs: int = 1,
    keep_intermediates: bool = True,
    seed: int = 42,
) -> PhyloResult:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    stage("Phylo: checking external tools")
    # Validate the external tools are available up-front so failures happen fast.
    resolved_mafft = find_executable("mafft", mafft_bin)
    resolved_trimal = find_executable("trimal", trimal_bin)
    resolved_fasttree = find_executable("FastTree", fasttree_bin)
    log(f"mafft: {resolved_mafft}")
    log(f"trimal: {resolved_trimal}")
    log(f"FastTree: {resolved_fasttree}")

    stage("Phylo: selecting single-copy core genes")
    stats = compute_pan_stats(data, core_threshold=core_threshold)
    single_copy_core = stats.single_copy_core
    log(f"Single-copy core orthogroups found: {len(single_copy_core)}")
    if len(single_copy_core) < min_genes:
        raise ValueError(
            f"Only {len(single_copy_core)} single-copy core orthogroup(s) found (with core_threshold="
            f"{core_threshold}), fewer than the required minimum of {min_genes}. Cannot build a reliable "
            f"supermatrix tree. Consider lowering --core-threshold or checking the input data."
        )

    selected_ids = select_single_copy_genes(single_copy_core, max_genes=max_genes, seed=seed)
    log(f"Selected {len(selected_ids)} orthogroup(s) for tree building")

    stage("Phylo: loading gene sequences")
    sequences = load_gene_sequences(fasta_dir)
    log(f"Loaded {len(sequences)} gene sequences from {fasta_dir}")
    records, skipped_missing = extract_gene_records(data, selected_ids, sequences)
    usable_ids = sorted(records.keys())
    if len(usable_ids) < min_genes:
        raise ValueError(
            f"Only {len(usable_ids)} single-copy core orthogroup(s) had sequences available for all genomes "
            f"(after matching against FASTA files in {fasta_dir}), fewer than the required minimum of "
            f"{min_genes}. {len(skipped_missing)} orthogroup(s) were skipped due to missing sequences."
        )

    alphabet = detect_alphabet(sequences)
    log(f"Detected sequence type: {'nucleotide' if alphabet.is_nucleotide else 'protein'}")

    work_dir = output_dir / "gene_alignments"
    work_dir.mkdir(parents=True, exist_ok=True)

    trimmed_alignments: dict[str, dict[str, str]] = {}
    failed: list[str] = []

    stage(f"Phylo: aligning and trimming {len(usable_ids)} single-copy orthogroups")
    max_workers = max(1, jobs)
    total = len(usable_ids)
    completed = 0
    progress_bar("Gene alignment/trimming", completed, total)
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = {
            executor.submit(
                _align_and_trim_one,
                cid,
                records[cid],
                work_dir,
                resolved_mafft,
                resolved_trimal,
                trimal_mode,
                threads,
            ): cid
            for cid in usable_ids
        }
        for future in as_completed(futures):
            cid, trimmed, error = future.result()
            if error is not None or trimmed is None:
                failed.append(cid)
            else:
                trimmed_alignments[cid] = trimmed
            completed += 1
            progress_bar("Gene alignment/trimming", completed, total)

    if failed:
        log(f"{len(failed)} orthogroup(s) failed during alignment/trimming")

    if len(trimmed_alignments) < min_genes:
        raise ValueError(
            f"Only {len(trimmed_alignments)} orthogroup(s) produced a usable trimmed alignment (out of "
            f"{len(usable_ids)} attempted), fewer than the required minimum of {min_genes}. "
            f"{len(failed)} orthogroup(s) failed during alignment/trimming."
        )

    stage("Phylo: concatenating supermatrix")
    supermatrix, partitions = concatenate_alignments(
        trimmed_alignments, data.genomes, gene_to_genome=data.gene_to_genome
    )
    supermatrix_length = len(next(iter(supermatrix.values()))) if supermatrix else 0
    log(f"Supermatrix length: {supermatrix_length} columns ({len(trimmed_alignments)} genes)")

    supermatrix_path = output_dir / "supermatrix.fasta"
    write_fasta(supermatrix, supermatrix_path)

    partitions_path = output_dir / "partitions.txt"
    with partitions_path.open("w", encoding="utf-8") as fh:
        for part in partitions:
            fh.write(f"{part.cluster_id}\t{part.start}\t{part.end}\t{part.length}\n")

    stage("Phylo: building tree with FastTree")
    tree_path = output_dir / "tree.nwk"
    run_fasttree(
        supermatrix_path,
        tree_path,
        fasttree_bin=resolved_fasttree,
        is_nucleotide=alphabet.is_nucleotide,
    )
    tree_newick = tree_path.read_text(encoding="utf-8").strip()
    log(f"Tree written to {tree_path}")

    if not keep_intermediates:
        shutil.rmtree(work_dir, ignore_errors=True)

    all_skipped = sorted(set(skipped_missing) | set(failed))

    return PhyloResult(
        name=data.cluster_set.name,
        source=str(data.cluster_set.source_path or ""),
        genomes=data.genomes,
        n_single_copy_core=len(single_copy_core),
        n_genes_selected=len(selected_ids),
        n_genes_used=len(trimmed_alignments),
        n_genes_skipped=len(all_skipped),
        skipped_cluster_ids=all_skipped,
        supermatrix_length=supermatrix_length,
        is_nucleotide=alphabet.is_nucleotide,
        trimal_mode=trimal_mode,
        partitions=partitions,
        tree_newick=tree_newick,
        tree_path=str(tree_path),
        supermatrix_path=str(supermatrix_path),
    )


def format_terminal_summary(res: PhyloResult) -> str:
    lines = [
        "==================== Phylogenetic (Supermatrix) Analysis Summary ====================",
        f"Dataset ({res.name}): {len(res.genomes):,} genomes",
        "",
        "[Single-copy Core Genes]",
        f"  Single-copy core orthogroups found: {res.n_single_copy_core:,}",
        f"  Selected for tree building:         {res.n_genes_selected:,}",
        f"  Used (successfully aligned/trimmed): {res.n_genes_used:,}",
        f"  Skipped/failed:                      {res.n_genes_skipped:,}",
        "",
        "[Supermatrix]",
        f"  Sequence type: {'nucleotide' if res.is_nucleotide else 'protein'}",
        f"  trimAl mode: {res.trimal_mode}",
        f"  Alignment length: {res.supermatrix_length:,} columns",
        f"  Output: {res.supermatrix_path}",
        "",
        "[Tree]",
        f"  FastTree Newick output: {res.tree_path}",
    ]
    if res.skipped_cluster_ids:
        preview = ", ".join(res.skipped_cluster_ids[:10])
        more = f" (+{len(res.skipped_cluster_ids) - 10} more)" if len(res.skipped_cluster_ids) > 10 else ""
        lines += ["", f"[Skipped Orthogroups] {preview}{more}"]
    lines.append("=======================================================================================")
    return "\n".join(lines)


def generate_markdown_report(res: PhyloResult) -> str:
    lines = [
        "# Phylogenetic (Supermatrix) Analysis Report",
        "",
        "## 1. Overview",
        "",
        f"- **Dataset**: {res.name}",
        f"- **Source**: `{res.source}`",
        f"- **Genomes**: {len(res.genomes):,}",
        f"- **Sequence type**: {'nucleotide' if res.is_nucleotide else 'protein'}",
        "",
        "---",
        "",
        "## 2. Single-copy Core Gene Selection",
        "",
        f"- **Single-copy core orthogroups found**: {res.n_single_copy_core:,}",
        f"- **Selected for tree building**: {res.n_genes_selected:,}",
        f"- **Used (successfully aligned/trimmed)**: {res.n_genes_used:,}",
        f"- **Skipped/failed**: {res.n_genes_skipped:,}",
        "",
        "---",
        "",
        "## 3. Supermatrix Construction",
        "",
        "Each single-copy core orthogroup was aligned independently with `mafft --auto`, trimmed with "
        f"`trimal -{res.trimal_mode}`, and the trimmed alignments were concatenated (in orthogroup ID order) "
        "into a single supermatrix.",
        "",
        f"- **Final supermatrix length**: {res.supermatrix_length:,} columns",
        f"- **Supermatrix file**: `{res.supermatrix_path}`",
        f"- **Partition table**: `partitions.txt` (orthogroup, start, end, length; 1-based, inclusive)",
        "",
        "---",
        "",
        "## 4. Tree Construction",
        "",
        f"FastTree was run on the supermatrix ({'nucleotide' if res.is_nucleotide else 'protein'} model) "
        "to produce a single maximum-likelihood-like tree.",
        "",
        f"- **Newick tree file**: `{res.tree_path}`",
        "",
        "```",
        res.tree_newick or "",
        "```",
        "",
    ]
    if res.skipped_cluster_ids:
        lines += [
            "---",
            "",
            "## 5. Skipped Orthogroups",
            "",
            "The following single-copy core orthogroups were skipped (missing sequences, or failed "
            "alignment/trimming):",
            "",
        ]
        for cid in res.skipped_cluster_ids:
            lines.append(f"- {cid}")
        lines.append("")
    return "\n".join(lines)


def write_phylo_reports(res: PhyloResult, output_dir: Path | str) -> None:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    md_content = generate_markdown_report(res)
    (output_dir / "report.md").write_text(md_content, encoding="utf-8")

    summary_dict = {
        "dataset": {"name": res.name, "source": res.source},
        "genomes": res.genomes,
        "n_single_copy_core": res.n_single_copy_core,
        "n_genes_selected": res.n_genes_selected,
        "n_genes_used": res.n_genes_used,
        "n_genes_skipped": res.n_genes_skipped,
        "skipped_cluster_ids": res.skipped_cluster_ids,
        "supermatrix_length": res.supermatrix_length,
        "is_nucleotide": res.is_nucleotide,
        "trimal_mode": res.trimal_mode,
        "partitions": [asdict(p) for p in res.partitions],
        "supermatrix_path": res.supermatrix_path,
        "tree_path": res.tree_path,
    }
    with (output_dir / "summary.json").open("w", encoding="utf-8") as fh:
        json.dump(summary_dict, fh, indent=2)
