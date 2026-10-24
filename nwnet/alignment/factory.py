from __future__ import annotations

from nwnet.alignment.base import DEFAULT_MAX_TARGET_SEQS, SearchBackend
from nwnet.alignment.blastp import BlastpBackend
from nwnet.alignment.diamond import DiamondBackend
from nwnet.alignment.mmseqs import MmseqsBackend


def get_backend(
    name: str,
    diamond_mode: str = "more-sensitive",
    max_target_seqs: int = DEFAULT_MAX_TARGET_SEQS,
) -> SearchBackend:
    normalized = name.lower()
    if normalized == "diamond":
        return DiamondBackend(diamond_mode=diamond_mode, max_target_seqs=max_target_seqs)
    if normalized == "blastp":
        return BlastpBackend(max_target_seqs=max_target_seqs)
    if normalized in {"mmseqs2", "mmseqs"}:
        return MmseqsBackend(max_target_seqs=max_target_seqs)
    raise ValueError(f"Unsupported align_method: {name}")
