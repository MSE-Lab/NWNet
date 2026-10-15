from __future__ import annotations

from nwnet.alignment.base import SearchBackend
from nwnet.alignment.blastp import BlastpBackend
from nwnet.alignment.diamond import DiamondBackend
from nwnet.alignment.mmseqs import MmseqsBackend


def get_backend(name: str, diamond_mode: str = "more-sensitive") -> SearchBackend:
    normalized = name.lower()
    if normalized == "diamond":
        return DiamondBackend(diamond_mode=diamond_mode)
    if normalized == "blastp":
        return BlastpBackend()
    if normalized in {"mmseqs2", "mmseqs"}:
        return MmseqsBackend()
    raise ValueError(f"Unsupported align_method: {name}")
