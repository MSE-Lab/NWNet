from __future__ import annotations

import shutil
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from nwnet.alignment import SearchBackend, get_backend
from nwnet.alignment.hits import iter_hits, parse_backend_hits, write_hits
from nwnet.core.io_utils import atomic_replace, ensure_dir, write_tsv
from nwnet.core.memory import release_memory
from nwnet.core.models import AlignmentHit, GenomeRecord, ProteinRecord
from nwnet.core.progress import log, progress_bar, stage
from nwnet.core.scheduler import choose_thread_layout
from nwnet.initial_network.fasta import build_records, concatenate_fasta, discover_fasta_files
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
    genomes, proteins = build_records(fasta_files)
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
    # 方案 A: 按 subject 基因组批量 —— 每个 target 把它的所有 source 邻居拼成一个 query,
    # 跑一次多线程 DIAMOND, 而不是逐对单线程。threads_per_job/parallel_jobs 由 batch_layout 重算。
    del threads_per_job, parallel_jobs
    protein_by_id = protein_lookup(proteins)
    database_cache = prepare_subject_databases(parameters, backend, jobs)

    jobs_by_target = group_jobs_by_target(jobs)
    # DIAMOND 的线程扩展性在 ~8 线程后就递减(种子生成/输出 I/O 成为瓶颈),
    # 用 max_threads_per_job=64 会退化成 parallel_jobs=1 的完全串行, 反而更慢。
    # 限定每个 batch 最多 8 线程, 让 choose_thread_layout 保留 job 级并行。
    batch_layout = choose_thread_layout(
        parameters.threads, len(jobs_by_target), max_threads_per_job=8
    )
    log(
        "Batched alignment layout: "
        f"targets={len(jobs_by_target)}, parallel_jobs={batch_layout.parallel_jobs}, "
        f"threads_per_job={batch_layout.threads_per_job}, used_threads={batch_layout.used_threads}"
    )

    with ThreadPoolExecutor(max_workers=batch_layout.parallel_jobs) as executor:
        futures = [
            executor.submit(
                run_one_target_batch,
                parameters.output_dir / "alignments",
                target_jobs,
                backend,
                protein_by_id,
                batch_layout.threads_per_job,
                alignment_parameters,
                database_cache,
            )
            for target_jobs in jobs_by_target.values()
        ]
        completed = 0
        total = len(futures)
        for future in as_completed(futures):
            future.result()
            completed += 1
            progress_bar("Genome-pair alignment", completed, total)


def group_jobs_by_target(jobs: list[ComparisonJob]) -> dict[int, list[ComparisonJob]]:
    grouped: dict[int, list[ComparisonJob]] = {}
    for job in jobs:
        grouped.setdefault(job.target.genome_index, []).append(job)
    return grouped


def run_one_target_batch(
    alignments_dir: Path,
    target_jobs: list[ComparisonJob],
    backend: SearchBackend,
    protein_by_id: dict[str, ProteinRecord],
    threads: int,
    parameters: dict[str, object],
    database_cache: dict[int, Path],
) -> None:
    target = target_jobs[0].target
    started_at = utc_now()
    batch_dir = alignments_dir / "_batches" / f"target_{target.genome_index}"
    try:
        # 拼接该 target 的所有 source 邻居成一个 query(FASTA 头全局唯一, 拼接安全)。
        sources = {job.source.genome_index: job.source for job in target_jobs}.values()
        ensure_dir(batch_dir)
        query_fasta = batch_dir / "query.faa"
        concatenate_fasta([source.fasta_path for source in sources], query_fasta)

        raw_hits_path = batch_dir / "raw_hits.tsv"
        if target.genome_index in database_cache:
            raw_hits = backend.search_prebuilt(
                query_fasta,
                target.fasta_path,
                database_cache[target.genome_index],
                raw_hits_path,
                threads=threads,
                evalue=float(parameters["max_evalue"]),
            )
        else:
            raw_hits = backend.search(
                query_fasta,
                target.fasta_path,
                batch_dir,
                threads=threads,
                evalue=float(parameters["max_evalue"]),
            )

        all_hits = parse_backend_hits(
            raw_hits,
            protein_by_id,
            min_identity=float(parameters["min_identity"]),
            min_coverage=float(parameters["min_coverage"]),
            max_evalue=float(parameters["max_evalue"]),
            weighting=str(parameters["weighting"]),
        )
        hits_by_source: dict[int, list[AlignmentHit]] = {}
        for hit in all_hits:
            hits_by_source.setdefault(hit.query_genome_index, []).append(hit)

        for job in target_jobs:
            path = job_dir(alignments_dir, job)
            ensure_dir(path)
            source_hits = hits_by_source.get(job.source.genome_index, [])
            tmp_hits = path / "hits.tmp.tsv"
            write_hits(tmp_hits, source_hits)
            atomic_replace(tmp_hits, path / "hits.tsv")
            write_done_status(path, job, backend.name, parameters, started_at, len(source_hits))
    except Exception as exc:
        for job in target_jobs:
            write_failed_status(job_dir(alignments_dir, job), job, backend.name, parameters, started_at, str(exc))
        raise
    finally:
        # 拼接 query 和 raw_hits 是中间产物, 解析完即删, 省磁盘。
        shutil.rmtree(batch_dir, ignore_errors=True)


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
) -> int:
    path = output_dir / "initial_network" / "initial_protein_network.tsv"
    ensure_dir(path.parent)
    count = 0
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write(
            "\t".join(
                ["source_protein_index", "target_protein_index", "weight", "identity", "coverage", "evalue", "bitscore"]
            )
            + "\n"
        )
        for job in jobs:
            job_path = job_dir(alignments_dir, job)
            if not is_job_complete(job_path, job=job, align_method=align_method, parameters=alignment_parameters):
                continue
            count += _write_network_rows(handle, job_path / "hits.tsv")
        if include_makeup:
            makeup_hits_path = alignments_dir / "unassigned_makeup" / "hits.tsv"
            if makeup_hits_path.exists():
                count += _write_network_rows(handle, makeup_hits_path)
    return count


def _write_network_rows(handle, hits_path: Path) -> int:
    count = 0
    for hit in iter_hits(hits_path):
        handle.write(
            "\t".join(
                [
                    str(hit.query_protein_index),
                    str(hit.subject_protein_index),
                    f"{hit.weight:.6g}",
                    f"{hit.identity:.6g}",
                    f"{hit.coverage:.6g}",
                    f"{hit.evalue:.6g}",
                    f"{hit.bitscore:.6g}",
                ]
            )
            + "\n"
        )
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
