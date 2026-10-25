from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

from nwnet.alignment import DEFAULT_MAX_TARGET_SEQS, SearchBackend, get_backend
from nwnet.core.io_utils import ensure_dir, write_tsv
from nwnet.core.progress import log
from nwnet.orthogroups.loader import GenomeInfo, ProteinInfo


@dataclass(frozen=True, slots=True)
class SoftCoreRescueRecord:
    cluster_id: int
    protein_index: int
    protein_id: str
    genome_index: int
    genome_id: str
    representative_protein_index: int
    representative_protein_id: str
    bitscore: float
    identity: float
    coverage: float
    evalue: float


@dataclass(frozen=True, slots=True)
class CandidateSoftCoreCluster:
    cluster_id: int
    members: list[int]
    covered_genomes: set[int]
    missing_genomes: set[int]
    coverage_fraction: float
    single_copy_fraction: float
    representative_indices: list[int]


def identify_candidate_softcore_clusters(
    clusters: dict[int, list[int]],
    proteins: dict[int, ProteinInfo],
    total_genomes: int,
    coverage_threshold: float = 0.95,
    single_copy_threshold: float = 0.90,
    max_missing_fraction: float = 0.05,
) -> list[CandidateSoftCoreCluster]:
    """Find high-confidence single-copy clusters missing only 1 to a few genomes (SoftCore)."""
    if total_genomes <= 0:
        return []

    all_genome_indices = set(range(total_genomes))
    max_missing_count = max(1, int(round(max_missing_fraction * total_genomes)))
    candidates: list[CandidateSoftCoreCluster] = []

    for cluster_id, members in clusters.items():
        if len(members) < 2:
            continue
        genome_counts: dict[int, int] = {}
        for p_idx in members:
            p_info = proteins.get(p_idx)
            if p_info is not None:
                genome_counts[p_info.genome_index] = genome_counts.get(p_info.genome_index, 0) + 1

        covered_genomes = set(genome_counts.keys())
        coverage = len(covered_genomes) / total_genomes
        # Check if coverage is in the SoftCore window (e.g., >= 0.95 and < 0.99)
        if coverage < coverage_threshold or coverage >= 0.99:
            continue

        missing_genomes = all_genome_indices - covered_genomes
        if not missing_genomes or len(missing_genomes) > max_missing_count:
            continue

        single_copy_count = sum(1 for count in genome_counts.values() if count == 1)
        single_copy_ratio = single_copy_count / len(covered_genomes) if covered_genomes else 0.0
        if single_copy_ratio < single_copy_threshold:
            continue

        # Pick 1-2 representative proteins from the cluster (by member order)
        reps = members[:2] if len(members) >= 2 else members[:1]
        candidates.append(
            CandidateSoftCoreCluster(
                cluster_id=cluster_id,
                members=members,
                covered_genomes=covered_genomes,
                missing_genomes=missing_genomes,
                coverage_fraction=coverage,
                single_copy_fraction=single_copy_ratio,
                representative_indices=reps,
            )
        )

    return candidates


def load_fasta_sequences(fasta_path: Path) -> dict[int, str]:
    """Load sequences from protein_sequences.faa keyed by protein_index."""
    sequences: dict[int, str] = {}
    if not fasta_path.exists():
        return sequences

    current_idx: int | None = None
    chunks: list[str] = []

    with fasta_path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_idx is not None:
                    sequences[current_idx] = "".join(chunks)
                    chunks.clear()
                header = line[1:].split()[0]
                idx_part = header.split("|")[0] if "|" in header else header
                try:
                    current_idx = int(idx_part)
                except ValueError:
                    current_idx = None
            else:
                if current_idx is not None:
                    chunks.append(line)
        if current_idx is not None:
            sequences[current_idx] = "".join(chunks)

    return sequences


def write_fasta(path: Path, entries: Sequence[tuple[str, str]], width: int = 80) -> None:
    ensure_dir(path.parent)
    with path.open("w", encoding="utf-8", newline="") as handle:
        for header, seq in entries:
            handle.write(f">{header}\n")
            for start in range(0, len(seq), width):
                handle.write(seq[start : start + width] + "\n")


def rescue_softcore_clusters(
    clusters: dict[int, list[int]],
    genomes: list[GenomeInfo],
    proteins: dict[int, ProteinInfo],
    sequence_fasta: Path | None,
    rescue_dir: Path,
    align_method: str = "diamond",
    diamond_mode: str = "more-sensitive",
    max_target_seqs: int = DEFAULT_MAX_TARGET_SEQS,
    threads: int = 1,
    coverage_threshold: float = 0.95,
    single_copy_threshold: float = 0.90,
    min_identity: float = 20.0,
    min_coverage: float = 0.5,
    max_evalue: float = 1e-5,
) -> tuple[dict[int, list[int]], list[SoftCoreRescueRecord]]:
    """Perform targeted SoftCore closure rescue for candidate clusters missing 1-3 genomes."""
    total_genomes = len(genomes)
    candidates = identify_candidate_softcore_clusters(
        clusters,
        proteins,
        total_genomes,
        coverage_threshold=coverage_threshold,
        single_copy_threshold=single_copy_threshold,
    )

    if not candidates:
        log("No candidate SoftCore clusters found for targeted rescue.")
        return clusters, []

    log(f"Found {len(candidates)} candidate SoftCore clusters for targeted rescue.")

    # Find unassigned proteins and small cloud clusters (<= 2 members)
    all_assigned = {p_idx for members in clusters.values() if len(members) > 1 for p_idx in members}
    unassigned_indices = set(proteins.keys()) - all_assigned
    small_cluster_indices = {p_idx for members in clusters.values() if 1 <= len(members) <= 2 for p_idx in members}
    pool_indices = unassigned_indices | small_cluster_indices

    # Map candidate missing genomes to available query proteins
    missing_genomes_needed = {g for c in candidates for g in c.missing_genomes}
    query_proteins_by_genome: dict[int, list[int]] = {g: [] for g in missing_genomes_needed}
    for p_idx in pool_indices:
        p_info = proteins.get(p_idx)
        if p_info is not None and p_info.genome_index in query_proteins_by_genome:
            query_proteins_by_genome[p_info.genome_index].append(p_idx)

    target_query_indices = {p_idx for p_list in query_proteins_by_genome.values() for p_idx in p_list}
    if not target_query_indices:
        log("No candidate query proteins found in missing genomes.")
        return clusters, []

    # Check fasta sequence availability
    if sequence_fasta is None or not sequence_fasta.exists():
        log(f"Protein sequence FASTA not available at {sequence_fasta}; skipping alignment rescue.")
        return clusters, []

    sequences = load_fasta_sequences(sequence_fasta)
    if not sequences:
        log("No sequences loaded from FASTA; skipping alignment rescue.")
        return clusters, []

    # Prepare representative FASTA and query FASTA
    rep_entries: list[tuple[str, str]] = []
    rep_to_cluster: dict[int, int] = {}
    for c in candidates:
        for rep_idx in c.representative_indices:
            seq = sequences.get(rep_idx)
            if seq:
                rep_to_cluster[rep_idx] = c.cluster_id
                rep_entries.append((f"{rep_idx}|{c.cluster_id}", seq))

    query_entries: list[tuple[str, str]] = []
    for q_idx in target_query_indices:
        seq = sequences.get(q_idx)
        if seq:
            p_info = proteins[q_idx]
            query_entries.append((f"{q_idx}|{p_info.genome_index}", seq))

    if not rep_entries or not query_entries:
        log("Insufficient sequences for representative or query sets.")
        return clusters, []

    ensure_dir(rescue_dir)
    query_fasta_path = rescue_dir / "softcore_queries.faa"
    rep_fasta_path = rescue_dir / "softcore_representatives.faa"
    write_fasta(query_fasta_path, query_entries)
    write_fasta(rep_fasta_path, rep_entries)

    try:
        backend: SearchBackend = get_backend(align_method, diamond_mode, max_target_seqs)
    except Exception as exc:
        log(f"Search backend '{align_method}' unavailable: {exc}")
        return clusters, []

    log(
        f"Searching {len(query_entries)} candidate query proteins against {len(rep_entries)} "
        f"SoftCore representatives with {align_method}"
    )

    raw_hits_path = backend.search(
        query_fasta_path,
        rep_fasta_path,
        rescue_dir,
        threads=threads,
        evalue=max_evalue,
    )

    genome_names = {g.genome_index: g.genome_id for g in genomes}
    candidate_by_cluster = {c.cluster_id: c for c in candidates}

    # Best hit per (candidate_query_protein, cluster_id)
    # outfmt 6 fields: qseqid, sseqid, pident, length, qlen, slen, evalue, bitscore
    best_cluster_hit: dict[tuple[int, int], tuple[float, float, float, float, int]] = {}
    if raw_hits_path.exists():
        with raw_hits_path.open("r", encoding="utf-8") as handle:
            for line_number, raw_line in enumerate(handle, start=1):
                line = raw_line.strip()
                if not line:
                    continue
                fields = line.split("\t")
                if len(fields) < 8:
                    continue
                q_raw, s_raw = fields[0], fields[1]
                q_idx = int(q_raw.split("|")[0])
                s_idx = int(s_raw.split("|")[0])
                cluster_id = rep_to_cluster.get(s_idx)
                if cluster_id is None:
                    continue

                c_info = candidate_by_cluster.get(cluster_id)
                if c_info is None:
                    continue

                p_info = proteins.get(q_idx)
                if p_info is None or p_info.genome_index not in c_info.missing_genomes:
                    continue

                ident = float(fields[2])
                aln_len = float(fields[3])
                q_len = float(fields[4])
                s_len = float(fields[5])
                evalue = float(fields[6])
                bitscore = float(fields[7])

                q_cov = aln_len / q_len if q_len > 0 else 0.0
                s_cov = aln_len / s_len if s_len > 0 else 0.0
                min_cov = min(q_cov, s_cov)

                if ident < min_identity or min_cov < min_coverage or evalue > max_evalue:
                    continue

                key = (q_idx, cluster_id)
                if key not in best_cluster_hit or bitscore > best_cluster_hit[key][0]:
                    best_cluster_hit[key] = (bitscore, ident, min_cov, evalue, s_idx)

    if not best_cluster_hit:
        log("No candidate hits passed SoftCore rescue quality filters.")
        return clusters, []

    # Resolve assignments:
    # 1. For each query protein, find its best cluster match
    # 2. For each (cluster_id, missing_genome), allow at most ONE best query protein
    hits_by_cluster_genome: dict[tuple[int, int], list[tuple[float, int, float, float, float, int]]] = {}
    for (q_idx, cluster_id), (bitscore, ident, cov, evalue, s_idx) in best_cluster_hit.items():
        p_info = proteins[q_idx]
        key = (cluster_id, p_info.genome_index)
        hits_by_cluster_genome.setdefault(key, []).append((bitscore, q_idx, ident, cov, evalue, s_idx))

    rescued_records: list[SoftCoreRescueRecord] = []
    assigned_queries: set[int] = set()

    # Sort cluster-genome requests by bitscore descending to assign unambiguously
    sorted_cluster_genomes = sorted(
        hits_by_cluster_genome.keys(),
        key=lambda cg: max(h[0] for h in hits_by_cluster_genome[cg]),
        reverse=True,
    )

    updated_clusters: dict[int, list[int]] = {cid: list(members) for cid, members in clusters.items()}

    for cluster_id, g_idx in sorted_cluster_genomes:
        candidates_for_cg = sorted(hits_by_cluster_genome[(cluster_id, g_idx)], key=lambda x: x[0], reverse=True)
        for bitscore, q_idx, ident, cov, evalue, s_idx in candidates_for_cg:
            if q_idx in assigned_queries:
                continue
            # Assign q_idx to cluster_id
            assigned_queries.add(q_idx)
            updated_clusters[cluster_id].append(q_idx)

            p_info = proteins[q_idx]
            rep_info = proteins[s_idx]
            rescued_records.append(
                SoftCoreRescueRecord(
                    cluster_id=cluster_id,
                    protein_index=q_idx,
                    protein_id=p_info.protein_id,
                    genome_index=g_idx,
                    genome_id=genome_names.get(g_idx, str(g_idx)),
                    representative_protein_index=s_idx,
                    representative_protein_id=rep_info.protein_id,
                    bitscore=round(bitscore, 2),
                    identity=round(ident, 2),
                    coverage=round(cov, 4),
                    evalue=evalue,
                )
            )
            break

    # Clean up small source clusters if they lost members
    for cid, members in list(updated_clusters.items()):
        if cid in candidate_by_cluster:
            continue
        # If this was a small cluster whose members got rescued
        remaining = [m for m in members if m not in assigned_queries]
        if remaining:
            updated_clusters[cid] = remaining
        else:
            updated_clusters.pop(cid, None)

    log(f"SoftCore rescue complete: successfully rescued {len(rescued_records)} proteins into candidate core clusters.")
    return updated_clusters, rescued_records


def write_softcore_rescued_tsv(path: Path, records: Sequence[SoftCoreRescueRecord]) -> None:
    ensure_dir(path.parent)
    header = [
        "cluster_id",
        "protein_index",
        "protein_id",
        "genome_index",
        "genome_id",
        "representative_protein_index",
        "representative_protein_id",
        "bitscore",
        "identity",
        "coverage",
        "evalue",
    ]
    rows = [
        [
            str(r.cluster_id),
            str(r.protein_index),
            r.protein_id,
            str(r.genome_index),
            r.genome_id,
            str(r.representative_protein_index),
            r.representative_protein_id,
            f"{r.bitscore:.2f}",
            f"{r.identity:.2f}",
            f"{r.coverage:.4f}",
            f"{r.evalue:.3e}",
        ]
        for r in records
    ]
    write_tsv(path, header, rows)
