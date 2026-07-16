from __future__ import annotations

import ctypes
import gc
import platform

_LIBC = None
_LIBC_LOADED = False


def release_memory() -> bool:
    """Collect Python garbage and ask glibc to return free heap pages."""
    gc.collect()
    return _malloc_trim()


def _malloc_trim() -> bool:
    if platform.system() != "Linux":
        return False
    libc = _load_libc()
    if libc is None or not hasattr(libc, "malloc_trim"):
        return False
    try:
        libc.malloc_trim.argtypes = [ctypes.c_size_t]
        libc.malloc_trim.restype = ctypes.c_int
        return bool(libc.malloc_trim(0))
    except Exception:
        return False


def _load_libc():
    global _LIBC, _LIBC_LOADED
    if _LIBC_LOADED:
        return _LIBC
    _LIBC_LOADED = True
    try:
        _LIBC = ctypes.CDLL("libc.so.6")
    except OSError:
        _LIBC = None
    return _LIBC
