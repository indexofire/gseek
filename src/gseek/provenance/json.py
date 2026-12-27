"""Stable JSON normalization for content hashes and documents."""

from __future__ import annotations

import dataclasses
import json
from collections.abc import Mapping
from enum import Enum
from pathlib import Path
from typing import Any

from gseek.errors import InputError

from .hashing import sha256_text


def to_jsonable(value: Any) -> Any:
    """Best-effort conversion of dataclasses/Path/Enum/tuples to JSON values."""
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return {
            field.name: to_jsonable(getattr(value, field.name))
            for field in dataclasses.fields(value)
        }
    if isinstance(value, Mapping):
        return {str(key): to_jsonable(item) for key, item in value.items()}
    if isinstance(value, (set, frozenset)):
        # Sets have no defined iteration order; sort by a stable representation
        # so canonical JSON and content hashes do not depend on PYTHONHASHSEED.
        # Objects whose repr embeds an address would silently make the hash
        # process-dependent: reject them instead.
        for item in value:
            if not isinstance(item, (str, int, float, bool, bytes, type(None), Enum)):
                raise InputError(
                    "sets passed to canonical JSON must contain only stable scalars"
                    " (str/int/float/bool/bytes/None), "
                    f"got {type(item).__name__}",
                    context={"element_type": type(item).__name__},
                )
        ordered = sorted(value, key=lambda item: (type(item).__name__, repr(item)))
        return [to_jsonable(item) for item in ordered]
    if isinstance(value, (list, tuple)):
        return [to_jsonable(item) for item in value]
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, bytes):
        # Raw bytes (rare in params) decode lossily instead of crashing
        # canonical JSON with a bare TypeError.
        return value.decode("utf-8", errors="replace")
    if isinstance(value, Enum):
        return value.value
    return value


def canonical_json(value: Any) -> str:
    """Stable JSON encoding used for all content hashes."""
    return json.dumps(
        to_jsonable(value),
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True,
        allow_nan=False,
    )


def sha256_json(value: Any) -> str:
    return sha256_text(canonical_json(value))
