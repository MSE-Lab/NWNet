from __future__ import annotations

from .models import CpuLayout


def choose_cpu_layout(total_cpus: int, unfinished_job_count: int, max_threads_per_job: int = 4) -> CpuLayout:
    if total_cpus < 1:
        raise ValueError("--cpus must be at least 1.")
    if unfinished_job_count < 1:
        return CpuLayout(parallel_jobs=0, threads_per_job=0, used_cpus=0)

    best = CpuLayout(parallel_jobs=1, threads_per_job=1, used_cpus=1)
    for threads_per_job in range(1, min(max_threads_per_job, total_cpus) + 1):
        parallel_jobs = min(unfinished_job_count, total_cpus // threads_per_job)
        if parallel_jobs == 0:
            continue
        used_cpus = parallel_jobs * threads_per_job
        candidate = CpuLayout(parallel_jobs, threads_per_job, used_cpus)
        if (candidate.used_cpus, candidate.threads_per_job) > (
            best.used_cpus,
            best.threads_per_job,
        ):
            best = candidate
    return best
