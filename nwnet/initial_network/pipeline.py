from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import multiprocessing as mp
from pathlib import Path
import shutil

from nwnet.alignment import SearchBackend, get_backend
from nwnet.alignment.hits import HitFormatError, parse_backend_hits, write_hits
from nwnet.core.io_utils import atomic_replace, ensure_dir, write_tsv
from nwnet.core.memory import release_memory
from nwnet.core.models import AlignmentHit, GenomeRecord, ProteinRecord
from nwnet.core.progress import log, progress_bar, stage
from nwnet.core.scheduler import choose_thread_layout
from nwnet.initial_network.fasta import build_records, discover_fasta_files
from nwnet.initial_network.jobs import (
    ComparisonJob,
    is_job_complete,
    job_dir,
    utc_now,
    write_done_status,
    write_failed_status,
)
from nwnet.initial_network.makeup import (
    run_unassigned_makeup,
    scan_connected_proteins_from_hits,
)
from nwnet.initial_network.mapping import protein_lookup, write_mappings
from nwnet.initial_network.small_world import build_newman_watts_strogatz, write_genome_network
from nwnet.parameters import InitialNetworkParameters
from nwnet.weighting.normbitscore import fit_and_rewrite_initial_network


def run_pipeline(parameters: InitialNetworkParameters) -> dict[str, object]:
    stage("Stage 1: initial network construction")
    log(f"Reading FASTA files from: {parameters.input_dir}")
    fasta_files = discover_fasta_files(parameters.input_dir)
    log(f"Discovered FASTA files: {len(fasta_files)}")
    genomes, proteins = build_records(fasta_files, keep_original_ids=parameters.keep_original_ids)
    log(f"Parsed genomes: {len(genomes)}")
    log(f"Parsed proteins: {len(proteins)}")
    genomes = write_mappings(parameters.output_dir, genomes, proteins)
    log(f"Wrote mapping files: {parameters.output_dir / 'mappings'}")

    sw_result = build_newman_watts_strogatz(
        len(genomes),
        k=parameters.k,
        p=parameters.p,
        seed=parameters.seed,
        user_supplied_k=parameters.k is not None,
    )
    write_genome_network(parameters.output_dir, genomes, sw_result)
    log(f"Small-world parameters: n={len(genomes)}, k={sw_result.k}, p={parameters.p}, seed={parameters.seed}")
    log(
        "Small-world metrics: "
        f"edges={sw_result.metrics['edge_count']}, "
        f"connected={sw_result.metrics['is_connected']}, "
        f"components={sw_result.metrics['component_count']}, "
        f"clustering={sw_result.metrics['average_clustering']:.6g}"
    )
    for warning in sw_result.warnings:
        log(f"WARNING: {warning}")

    jobs = make_jobs(genomes, sw_result.edges)
    alignment_parameters = make_alignment_parameters(parameters)
    write_job_manifest(
        parameters.output_dir,
        jobs,
        status_base_dir=parameters.output_dir / "alignments",
        align_method=parameters.align_method,
        alignment_parameters=alignment_parameters,
    )
    pending_jobs = select_pending_jobs(
        parameters.output_dir / "alignments",
        jobs,
        parameters.force,
        parameters.align_method,
        alignment_parameters,
    )
    layout = choose_thread_layout(parameters.threads, len(pending_jobs))
    log(f"Genome-pair comparison jobs: total={len(jobs)}, pending={len(pending_jobs)}")
    log(f"thread layout: parallel_jobs={layout.parallel_jobs}, threads_per_job={layout.threads_per_job}, used_threads={layout.used_threads}")

    backend = get_backend(parameters.align_method, parameters.diamond_mode, parameters.max_target_seqs)
    if pending_jobs:
        log(f"Running genome-pair alignments with {parameters.align_method}")
        backend.check_available()
        run_jobs(
            parameters,
            backend,
            proteins,
            pending_jobs,
            layout.threads_per_job,
            layout.parallel_jobs,
            alignment_parameters,
        )
        log("Genome-pair alignments finished")
    else:
        log("No pending genome-pair alignments; all completed jobs are reused")

    connected_indexes = scan_connected_proteins_from_hits(
        parameters.output_dir / "alignments",
        jobs,
        parameters.align_method,
        alignment_parameters,
    )
    makeup_hits: list[AlignmentHit] = []
    if parameters.unassigned_makeup:
        makeup_hits = run_unassigned_makeup(
            parameters,
            backend,
            proteins,
            connected_indexes,
            threads=max(1, layout.parallel_jobs * layout.threads_per_job),
            alignment_parameters=alignment_parameters,
        )

    initial_edge_count = write_initial_network_from_completed_hits(
        parameters.output_dir / "alignments",
        parameters.output_dir,
        jobs,
        parameters.align_method,
        alignment_parameters,
        include_makeup=parameters.unassigned_makeup,
        workers=max(1, layout.parallel_jobs * layout.threads_per_job),
    )
    write_job_manifest(
        parameters.output_dir,
        jobs,
        status_base_dir=parameters.output_dir / "alignments",
        align_method=parameters.align_method,
        alignment_parameters=alignment_parameters,
    )
    log(f"Merged initial protein edges: {initial_edge_count}")
    log(f"Wrote initial network: {parameters.output_dir / 'initial_network' / 'initial_protein_network.tsv'}")

    normalization_stats: dict[str, int] | None = None
    if parameters.weighting == "normbitscore":
        log("Fitting normalized bitscore (per directed genome-pair length-bias correction)")
        genome_by_protein_index = {protein.protein_index: protein.genome_index for protein in proteins}
        length_by_protein_index = {protein.protein_index: len(protein.sequence) for protein in proteins}
        normalization_stats = fit_and_rewrite_initial_network(
            parameters.output_dir / "initial_network" / "initial_protein_network.tsv",
            genome_by_protein_index,
            length_by_protein_index,
            parameters.output_dir / "initial_network" / "normalization_params.json",
        )
        log(
            "Normalized bitscore fitting done: "
            f"genome_pairs={normalization_stats['total_pairs']}, "
            f"fitted_pairs={normalization_stats['fitted_pairs']}, "
            f"fallback_pairs={normalization_stats['fallback_pairs']}, "
            f"fallback_edges={normalization_stats['fallback_edges']}"
        )

    summary = {
        "genome_count": len(genomes),
        "protein_count": len(proteins),
        "comparison_job_count": len(jobs),
        "pending_job_count": len(pending_jobs),
        "parallel_jobs": layout.parallel_jobs,
        "threads_per_job": layout.threads_per_job,
        "unassigned_makeup_enabled": parameters.unassigned_makeup,
        "unassigned_makeup_hits_count": len(makeup_hits),
        "initial_edge_count": initial_edge_count,
        "small_world_warnings": sw_result.warnings,
        "small_world_metrics": sw_result.metrics,
        "normbitscore_stats": normalization_stats,
    }
    del fasta_files, genomes, proteins, jobs, pending_jobs, sw_result
    release_memory()
    return summary


def make_jobs(genomes: list[GenomeRecord], genome_edges: list[tuple[int, int]]) -> list[ComparisonJob]:
    genome_by_index = {genome.genome_index: genome for genome in genomes}
    jobs: list[ComparisonJob] = []
    for source, target in genome_edges:
        jobs.append(ComparisonJob(genome_by_index[source], genome_by_index[target]))
        jobs.append(ComparisonJob(genome_by_index[target], genome_by_index[source]))
    return jobs


def select_pending_jobs(
    base_dir: Path,
    jobs: list[ComparisonJob],
    force: bool,
    align_method: str,
    alignment_parameters: dict[str, object],
) -> list[ComparisonJob]:
    if force:
        return jobs
    return [
        job
        for job in jobs
        if not is_job_complete(
            job_dir(base_dir, job),
            job=job,
            align_method=align_method,
            parameters=alignment_parameters,
        )
    ]


def run_jobs(
    parameters: InitialNetworkParameters,
    backend: SearchBackend,
    proteins: list[ProteinRecord],
    jobs: list[ComparisonJob],
    threads_per_job: int,
    parallel_jobs: int,
    alignment_parameters: dict[str, object],
) -> None:
    protein_by_id = protein_lookup(proteins)
    database_cache = prepare_subject_databases(parameters, backend, jobs)
    with ThreadPoolExecutor(max_workers=parallel_jobs) as executor:
        futures = [
            executor.submit(
                run_one_job,
                parameters.output_dir / "alignments",
                job,
                backend,
                protein_by_id,
                threads_per_job,
                alignment_parameters,
                database_cache,
            )
            for job in jobs
        ]
        completed = 0
        total = len(futures)
        for future in as_completed(futures):
            future.result()
            completed += 1
            progress_bar("Genome-pair alignment", completed, total)


def run_one_job(
    alignments_dir: Path,
    job: ComparisonJob,
    backend: SearchBackend,
    protein_by_id: dict[str, ProteinRecord],
    threads: int,
    parameters: dict[str, object],
    database_cache: dict[int, Path],
) -> None:
    path = job_dir(alignments_dir, job)
    ensure_dir(path)
    started_at = utc_now()
    try:
        raw_hits_path = path / "raw_hits.tsv"
        if job.target.genome_index in database_cache:
            raw_hits = backend.search_prebuilt(
                job.source.fasta_path,
                job.target.fasta_path,
                database_cache[job.target.genome_index],
                raw_hits_path,
                threads=threads,
                evalue=float(parameters["max_evalue"]),
            )
        else:
            raw_hits = backend.search(
                job.source.fasta_path,
                job.target.fasta_path,
                path,
                threads=threads,
                evalue=float(parameters["max_evalue"]),
            )
        hits = parse_backend_hits(
            raw_hits,
            protein_by_id,
            min_identity=float(parameters["min_identity"]),
            min_coverage=float(parameters["min_coverage"]),
            max_evalue=float(parameters["max_evalue"]),
            weighting=str(parameters["weighting"]),
        )
        tmp_hits = path / "hits.tmp.tsv"
        write_hits(tmp_hits, hits)
        atomic_replace(tmp_hits, path / "hits.tsv")
        write_done_status(path, job, backend.name, parameters, started_at, len(hits))
    except Exception as exc:
        write_failed_status(path, job, backend.name, parameters, started_at, str(exc))
        raise


def prepare_subject_databases(
    parameters: InitialNetworkParameters,
    backend: SearchBackend,
    jobs: list[ComparisonJob],
) -> dict[int, Path]:
    if not backend.supports_prebuilt_databases:
        return {}
    subject_genomes = sorted(
        {job.target.genome_index: job.target for job in jobs}.values(),
        key=lambda genome: genome.genome_index,
    )
    if not subject_genomes:
        return {}
    database_dir = parameters.output_dir / "alignments" / "databases" / backend.name
    ensure_dir(database_dir)
    log(f"Preparing {backend.name} genome databases: {len(subject_genomes)}")
    database_cache: dict[int, Path] = {}
    for genome in subject_genomes:
        db_prefix = database_dir / f"genome_{genome.genome_index}"
        backend.ensure_database(genome.fasta_path, db_prefix, force=parameters.force)
        database_cache[genome.genome_index] = db_prefix
    return database_cache


def write_initial_network_from_completed_hits(
    alignments_dir: Path,
    output_dir: Path,
    jobs: list[ComparisonJob],
    align_method: str,
    alignment_parameters: dict[str, object],
    include_makeup: bool = True,
    workers: int = 1,
) -> int:
    path = output_dir / "initial_network" / "initial_protein_network.tsv"
    ensure_dir(path.parent)
    hit_paths: list[Path] = []
    for job in jobs:
        job_path = job_dir(alignments_dir, job)
        if not is_job_complete(job_path, job=job, align_method=align_method, parameters=alignment_parameters):
            continue
        hit_paths.append(job_path / "hits.tsv")
    if include_makeup:
        makeup_hits_path = alignments_dir / "unassigned_makeup" / "hits.tsv"
        if makeup_hits_path.exists():
            hit_paths.append(makeup_hits_path)

    count = 0
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(NETWORK_FIELDS) + "\n")
        if workers > 1 and len(hit_paths) > 1 and "fork" in mp.get_all_start_methods():
            part_dir = path.parent / "network_parts"
            if part_dir.exists():
                shutil.rmtree(part_dir)
            part_dir.mkdir()
            try:
                part_paths = [part_dir / f"{index}.tsv" for index in range(len(hit_paths))]
                with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("fork")) as executor:
                    counts = list(executor.map(_hits_to_network_file, hit_paths, part_paths, chunksize=8))
                handle.flush()
                with path.open("ab") as binary:
                    for part_path in part_paths:
                        with part_path.open("rb") as part:
                            shutil.copyfileobj(part, binary, 1 << 24)
                count = sum(counts)
            finally:
                shutil.rmtree(part_dir, ignore_errors=True)
        else:
            for hits_path in hit_paths:
                count += _write_network_rows(handle, hits_path)
    return count


NETWORK_FIELDS = [
    "source_protein_index",
    "target_protein_index",
    "weight",
    "identity",
    "coverage",
    "evalue",
    "bitscore",
]
_HIT_FIELDS = [
    "query_protein_index",
    "subject_protein_index",
    "weight",
    "identity",
    "coverage",
    "evalue",
    "bitscore",
]


def _network_lines(hits_path: Path):
    """Yield initial-network rows for a hits file by selecting columns as text.

    hits.tsv numbers are already written with the same ``.6g`` format used in the network
    file, so no numeric round trip is needed.
    """
    with hits_path.open("r", encoding="utf-8") as handle:
        header_line = handle.readline()
        if not header_line.strip():
            return
        header = header_line.rstrip("\n").split("\t")
        required = _HIT_FIELDS + ["query_genome_index", "subject_genome_index"]
        missing = [field for field in required if field not in header]
        if missing:
            raise HitFormatError(f"Missing fields in {hits_path}: {', '.join(missing)}")
        columns = [header.index(field) for field in _HIT_FIELDS]
        width = len(header)
        for line_number, raw_line in enumerate(handle, start=2):
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) < width:
                raise HitFormatError(
                    f"{hits_path}:{line_number} has {len(fields)} column(s) but the header declares "
                    f"{width}; the file is probably truncated."
                )
            yield "\t".join([fields[column] for column in columns]) + "\n"


def _hits_to_network_file(hits_path: Path, out_path: Path) -> int:
    count = 0
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        for line in _network_lines(hits_path):
            handle.write(line)
            count += 1
    return count


def _write_network_rows(handle, hits_path: Path) -> int:
    count = 0
    for line in _network_lines(hits_path):
        handle.write(line)
        count += 1
    return count


def write_job_manifest(
    output_dir: Path,
    jobs: list[ComparisonJob],
    status_base_dir: Path,
    align_method: str,
    alignment_parameters: dict[str, object],
) -> None:
    write_tsv(
        output_dir / "manifests" / "comparison_jobs.tsv",
        [
            "job_id",
            "source_genome_index",
            "target_genome_index",
            "source_genome_id",
            "target_genome_id",
            "status",
        ],
        (
            [
                job.job_id,
                job.source.genome_index,
                job.target.genome_index,
                job.source.genome_id,
                job.target.genome_id,
                "done"
                if is_job_complete(
                    job_dir(status_base_dir, job),
                    job=job,
                    align_method=align_method,
                    parameters=alignment_parameters,
                )
                else "pending",
            ]
            for job in jobs
        ),
    )


def make_alignment_parameters(parameters: InitialNetworkParameters) -> dict[str, object]:
    return {
        "min_identity": parameters.min_identity,
        "min_coverage": parameters.min_coverage,
        "max_evalue": parameters.max_evalue,
        "weighting": parameters.weighting,
        "align_method": parameters.align_method,
        "diamond_mode": parameters.diamond_mode,
        "max_target_seqs": parameters.max_target_seqs,
    }
