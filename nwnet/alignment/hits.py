from __future__ import annotations

import math
from pathlib import Path
from typing import Iterable

from nwnet.core.io_utils import write_tsv
from nwnet.core.models import AlignmentHit, ProteinRecord


# Weight substituted for e-value 0. DIAMOND/BLAST report 0 once the e-value underflows,
# so -log10(e) is undefined; 300 corresponds to the 1e-300 floor of double precision and
# keeps such hits at the top of the weight scale.
EVALUE_ZERO_WEIGHT = 300.0


class HitFormatError(ValueError):
    pass


def compute_coverage(alignment_length: float, query_length: float, subject_length: float) -> float:
    if query_length <= 0 or subject_length <= 0:
        return 0.0
    return min(alignment_length / query_length, alignment_length / subject_length)


def compute_weight(identity: float, bitscore: float, evalue: float, weighting: str) -> float:
    if weighting == "identity":
        return identity / 100.0
    if weighting == "bitscore":
        return bitscore
    if weighting == "evalue":
        if evalue <= 0:
            return EVALUE_ZERO_WEIGHT
        return -math.log10(evalue)
    if weighting == "normbitscore":
        # Normalization needs per-genome-pair global context (fit a/b across many hits),
        # which this single-hit, context-free function cannot provide. Hits are written
        # with the raw bitscore as a temporary weight; a later post-processing pass
        # (see nwnet/weighting/normbitscore.py) rewrites the weight column in place.
        return bitscore
    raise ValueError(f"Unsupported weighting strategy: {weighting}")


def parse_backend_hits(
    raw_hits_path: Path,
    protein_by_id: dict[str, ProteinRecord],
    min_identity: float,
    min_coverage: float,
    max_evalue: float,
    weighting: str,
) -> list[AlignmentHit]:
    hits: list[AlignmentHit] = []
    with raw_hits_path.open("r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 8:
                raise HitFormatError(
                    f"Expected at least 8 tabular fields in {raw_hits_path} line {line_number}."
                )
            query_id, subject_id = fields[0], fields[1]
            if query_id not in protein_by_id or subject_id not in protein_by_id:
                raise HitFormatError(
                    f"Unknown protein ID in {raw_hits_path} line {line_number}: {query_id}, {subject_id}"
                )
            identity = float(fields[2])
            alignment_length = float(fields[3])
            query_length = float(fields[4])
            subject_length = float(fields[5])
            evalue = float(fields[6])
            bitscore = float(fields[7])
            coverage = compute_coverage(alignment_length, query_length, subject_length)
            if identity < min_identity or coverage < min_coverage or evalue > max_evalue:
                continue
            query = protein_by_id[query_id]
            subject = protein_by_id[subject_id]
            if query.genome_index == subject.genome_index:
                continue
            hits.append(
                AlignmentHit(
                    query_protein_index=query.protein_index,
                    subject_protein_index=subject.protein_index,
                    query_genome_index=query.genome_index,
                    subject_genome_index=subject.genome_index,
                    identity=identity,
                    coverage=coverage,
                    evalue=evalue,
                    bitscore=bitscore,
                    weight=compute_weight(identity, bitscore, evalue, weighting),
                    query_length=query_length,
                    subject_length=subject_length,
                )
            )
    return hits


def parse_indexed_backend_hits(
    raw_hits_path: Path,
    genome_by_protein_index: dict[int, int],
    min_identity: float,
    min_coverage: float,
    max_evalue: float,
    weighting: str,
) -> list[AlignmentHit]:
    hits: list[AlignmentHit] = []
    with raw_hits_path.open("r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 8:
                raise HitFormatError(
                    f"Expected at least 8 tabular fields in {raw_hits_path} line {line_number}."
                )
            query_index = _parse_indexed_id(fields[0], raw_hits_path, line_number)
            subject_index = _parse_indexed_id(fields[1], raw_hits_path, line_number)
            if query_index == subject_index:
                continue
            if query_index not in genome_by_protein_index or subject_index not in genome_by_protein_index:
                raise HitFormatError(
                    f"Unknown protein index in {raw_hits_path} line {line_number}: {query_index}, {subject_index}"
                )
            identity = float(fields[2])
            alignment_length = float(fields[3])
            query_length = float(fields[4])
            subject_length = float(fields[5])
            evalue = float(fields[6])
            bitscore = float(fields[7])
            coverage = compute_coverage(alignment_length, query_length, subject_length)
            if identity < min_identity or coverage < min_coverage or evalue > max_evalue:
                continue
            hits.append(
                AlignmentHit(
                    query_protein_index=query_index,
                    subject_protein_index=subject_index,
                    query_genome_index=genome_by_protein_index[query_index],
                    subject_genome_index=genome_by_protein_index[subject_index],
                    identity=identity,
                    coverage=coverage,
                    evalue=evalue,
                    bitscore=bitscore,
                    weight=compute_weight(identity, bitscore, evalue, weighting),
                    query_length=query_length,
                    subject_length=subject_length,
                )
            )
    return hits


def write_hits(path: Path, hits: Iterable[AlignmentHit]) -> None:
    write_tsv(
        path,
        [
            "query_protein_index",
            "subject_protein_index",
            "query_genome_index",
            "subject_genome_index",
            "identity",
            "coverage",
            "evalue",
            "bitscore",
            "weight",
            "query_length",
            "subject_length",
        ],
        (
            [
                hit.query_protein_index,
                hit.subject_protein_index,
                hit.query_genome_index,
                hit.subject_genome_index,
                f"{hit.identity:.6g}",
                f"{hit.coverage:.6g}",
                f"{hit.evalue:.6g}",
                f"{hit.bitscore:.6g}",
                f"{hit.weight:.6g}",
                f"{hit.query_length:.6g}",
                f"{hit.subject_length:.6g}",
            ]
            for hit in hits
        ),
    )


def iter_hits(path: Path):
    with path.open("r", encoding="utf-8") as handle:
        header_line = handle.readline()
        if not header_line.strip():
            # An empty file carries no hits; only a non-empty file is required to
            # declare a well-formed header.
            return
        header = header_line.rstrip("\n").split("\t")
        required = [
            "query_protein_index",
            "subject_protein_index",
            "query_genome_index",
            "subject_genome_index",
            "identity",
            "coverage",
            "evalue",
            "bitscore",
            "weight",
        ]
        missing = [field for field in required if field not in header]
        if missing:
            raise HitFormatError(f"Missing fields in {path}: {', '.join(missing)}")
        index = {field: header.index(field) for field in required}
        has_lengths = "query_length" in header and "subject_length" in header
        if has_lengths:
            length_index = {
                "query_length": header.index("query_length"),
                "subject_length": header.index("subject_length"),
            }
        for line_number, raw_line in enumerate(handle, start=2):
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) < len(header):
                raise HitFormatError(
                    f"{path}:{line_number} has {len(fields)} column(s) but the header declares "
                    f"{len(header)}; the file is probably truncated."
                )
            yield AlignmentHit(
                query_protein_index=int(fields[index["query_protein_index"]]),
                subject_protein_index=int(fields[index["subject_protein_index"]]),
                query_genome_index=int(fields[index["query_genome_index"]]),
                subject_genome_index=int(fields[index["subject_genome_index"]]),
                identity=float(fields[index["identity"]]),
                coverage=float(fields[index["coverage"]]),
                evalue=float(fields[index["evalue"]]),
                bitscore=float(fields[index["bitscore"]]),
                weight=float(fields[index["weight"]]),
                query_length=float(fields[length_index["query_length"]]) if has_lengths else 0.0,
                subject_length=float(fields[length_index["subject_length"]]) if has_lengths else 0.0,
            )


def read_hits(path: Path) -> list[AlignmentHit]:
    return list(iter_hits(path))


def _parse_indexed_id(raw_id: str, path: Path, line_number: int) -> int:
    token = raw_id.split("|", 1)[0]
    try:
        return int(token)
    except ValueError as exc:
        raise HitFormatError(
            f"Expected indexed FASTA ID like '123|protein_id' in {path} line {line_number}, got '{raw_id}'."
        ) from exc
