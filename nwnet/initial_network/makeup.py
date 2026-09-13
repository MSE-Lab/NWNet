from __future__ import annotations

from pathlib import Path
from typing import Iterable, Sequence

from nwnet.alignment import SearchBackend
from nwnet.alignment.hits import (
    AlignmentHit,
    iter_hits,
    parse_indexed_backend_hits,
    read_hits,
    write_hits,
)
from nwnet.core.io_utils import atomic_replace, ensure_dir, read_json, write_json
from nwnet.core.models import ProteinRecord
from nwnet.core.progress import log
from nwnet.initial_network.jobs import utc_now
from nwnet.parameters import InitialNetworkParameters


def scan_connected_proteins_from_hits(
    alignments_dir: Path,
    jobs: Sequence[object],
    align_method: str,
    alignment_parameters: dict[str, object],
) -> set[int]:
    """Scan all completed alignment job hit files and collect protein indexes that appear in at least one hit."""
    from nwnet.initial_network.jobs import ComparisonJob, is_job_complete, job_dir

    connected: set[int] = set()
    for job in jobs:
        if not isinstance(job, ComparisonJob):
            continue
        path = job_dir(alignments_dir, job)
        if not is_job_complete(path, job=job, align_method=align_method, parameters=alignment_parameters):
            continue
        hits_file = path / "hits.tsv"
        if not hits_file.exists():
            continue
        for hit in iter_hits(hits_file):
            connected.add(hit.query_protein_index)
            connected.add(hit.subject_protein_index)
    return connected


def scan_connected_proteins_from_hit_list(hits: Iterable[AlignmentHit]) -> set[int]:
    connected: set[int] = set()
    for hit in hits:
        connected.add(hit.query_protein_index)
        connected.add(hit.subject_protein_index)
    return connected


def find_unassigned_proteins(
    proteins: Sequence[ProteinRecord],
    connected_indexes: set[int],
) -> list[ProteinRecord]:
    return [protein for protein in proteins if protein.protein_index not in connected_indexes]


def write_unassigned_query_fasta(path: Path, unassigned_proteins: Sequence[ProteinRecord], width: int = 80) -> None:
    ensure_dir(path.parent)
    with path.open("w", encoding="utf-8", newline="") as handle:
        for protein in unassigned_proteins:
            handle.write(f">{protein.protein_index}|{protein.protein_id}\n")
            seq = protein.sequence
            for start in range(0, len(seq), width):
                handle.write(seq[start : start + width] + "\n")


def is_makeup_complete(
    path: Path,
    align_method: str,
    parameters: dict[str, object],
) -> bool:
    status_path = path / "status.json"
    hits_path = path / "hits.tsv"
    if not status_path.exists() or not hits_path.exists():
        return False
    try:
        status = read_json(status_path)
    except Exception:
        return False
    if status.get("status") != "done":
        return False
    if status.get("align_method") != align_method:
        return False
    if status.get("parameters") != parameters:
        return False
    return True


def write_makeup_done_status(
    path: Path,
    align_method: str,
    parameters: dict[str, object],
    started_at: str,
    num_queries: int,
    num_hits: int,
) -> None:
    write_json(
        path / "status.json",
        {
            "job_type": "unassigned_makeup",
            "align_method": align_method,
            "status": "done",
            "started_at": started_at,
            "finished_at": utc_now(),
            "exit_code": 0,
            "num_queries": num_queries,
            "num_hits": num_hits,
            "hits_file": "hits.tsv",
            "parameters": parameters,
        },
    )


def write_makeup_failed_status(
    path: Path,
    align_method: str,
    parameters: dict[str, object],
    started_at: str,
    num_queries: int,
    error: str,
) -> None:
    write_json(
        path / "status.json",
        {
            "job_type": "unassigned_makeup",
            "align_method": align_method,
            "status": "failed",
            "started_at": started_at,
            "finished_at": utc_now(),
            "exit_code": 1,
            "num_queries": num_queries,
            "error": error,
            "parameters": parameters,
        },
    )


def run_unassigned_makeup(
    parameters: InitialNetworkParameters,
    backend: SearchBackend,
    proteins: Sequence[ProteinRecord],
    connected_indexes: set[int],
    threads: int,
    alignment_parameters: dict[str, object],
) -> list[AlignmentHit]:
    if not parameters.unassigned_makeup:
        log("Unassigned makeup alignment is disabled by configuration.")
        return []

    unassigned_proteins = find_unassigned_proteins(proteins, connected_indexes)
    if not unassigned_proteins:
        log("Unassigned makeup alignment skipped: no orphan proteins found without hits in small-world network.")
        return []

    makeup_dir = parameters.output_dir / "alignments" / "unassigned_makeup"
    ensure_dir(makeup_dir)

    if not parameters.force and is_makeup_complete(makeup_dir, parameters.align_method, alignment_parameters):
        log(f"Reusing completed unassigned makeup alignment ({len(unassigned_proteins)} orphan queries) from {makeup_dir}")
        return read_hits(makeup_dir / "hits.tsv")

    log(
        f"Running unassigned makeup alignment: {len(unassigned_proteins)} orphan proteins (out of {len(proteins)} total) "
        f"against all protein sequences with {parameters.align_method}"
    )

    started_at = utc_now()
    query_fasta = makeup_dir / "unassigned_queries.faa"
    write_unassigned_query_fasta(query_fasta, unassigned_proteins)

    subject_fasta = parameters.output_dir / "mappings" / "protein_sequences.faa"
    if not subject_fasta.exists():
        raise FileNotFoundError(f"Subject protein sequences file not found at {subject_fasta}")

    raw_hits_path = makeup_dir / "raw_hits.tsv"
    try:
        if backend.name == "diamond" and hasattr(backend, "search_prebuilt"):
            db_dir = parameters.output_dir / "alignments" / "databases" / "diamond"
            ensure_dir(db_dir)
            db_prefix = db_dir / "all_proteins"
            raw_hits = backend.search_prebuilt(
                query_fasta,
                subject_fasta,
                db_prefix,
                raw_hits_path,
                threads=threads,
                evalue=parameters.max_evalue,
            )
        else:
            raw_hits = backend.search(
                query_fasta,
                subject_fasta,
                makeup_dir,
                threads=threads,
                evalue=parameters.max_evalue,
            )

        genome_by_protein = {protein.protein_index: protein.genome_index for protein in proteins}
        hits = parse_indexed_backend_hits(
            raw_hits,
            genome_by_protein,
            min_identity=parameters.min_identity,
            min_coverage=parameters.min_coverage,
            max_evalue=parameters.max_evalue,
            weighting=parameters.weighting,
        )

        tmp_hits = makeup_dir / "hits.tmp.tsv"
        write_hits(tmp_hits, hits)
        atomic_replace(tmp_hits, makeup_dir / "hits.tsv")
        write_makeup_done_status(
            makeup_dir,
            parameters.align_method,
            alignment_parameters,
            started_at,
            len(unassigned_proteins),
            len(hits),
        )
        log(f"Unassigned makeup alignment finished: retained {len(hits)} cross-genome hits for orphan queries.")
        return hits
    except Exception as exc:
        write_makeup_failed_status(
            makeup_dir,
            parameters.align_method,
            alignment_parameters,
            started_at,
            len(unassigned_proteins),
            str(exc),
        )
        raise
