"""Reusable sequence alignment backends and hit processing."""

from .base import BackendUnavailableError, SearchBackend
from .factory import get_backend
from .hits import AlignmentHit, compute_coverage, compute_weight, parse_backend_hits, read_hits, write_hits

__all__ = [
    "AlignmentHit",
    "BackendUnavailableError",
    "SearchBackend",
    "compute_coverage",
    "compute_weight",
    "get_backend",
    "parse_backend_hits",
    "read_hits",
    "write_hits",
]
