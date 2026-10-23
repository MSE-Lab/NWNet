from __future__ import annotations

from .models import ThreadLayout


def choose_thread_layout(total_threads: int, unfinished_job_count: int, max_threads_per_job: int = 4) -> ThreadLayout:
    if total_threads < 1:
        raise ValueError("--threads must be at least 1.")
    if unfinished_job_count < 1:
        return ThreadLayout(parallel_jobs=0, threads_per_job=0, used_threads=0)

    best = ThreadLayout(parallel_jobs=1, threads_per_job=1, used_threads=1)
    for threads_per_job in range(1, min(max_threads_per_job, total_threads) + 1):
        parallel_jobs = min(unfinished_job_count, total_threads // threads_per_job)
        if parallel_jobs == 0:
            continue
        used_threads = parallel_jobs * threads_per_job
        candidate = ThreadLayout(parallel_jobs, threads_per_job, used_threads)
        if (candidate.used_threads, candidate.threads_per_job) > (
            best.used_threads,
            best.threads_per_job,
        ):
            best = candidate
    return best
