from __future__ import annotations

import hashlib
import json
from collections.abc import Iterable
from typing import Any


def stable_digest(items: Iterable[Any]) -> str:
    digest = hashlib.sha256()
    for item in items:
        encoded = json.dumps(item, sort_keys=True, separators=(",", ":")).encode("utf-8")
        digest.update(encoded)
        digest.update(b"\n")
    return digest.hexdigest()


def node_signature(nodes: Iterable[int]) -> str:
    return stable_digest(sorted(int(node) for node in nodes))


def parameter_signature(parameters: dict[str, object]) -> str:
    return stable_digest([parameters])
