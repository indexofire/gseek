"""Timestamps, host metadata, file/input references, and semantic params."""

from __future__ import annotations

import platform
import socket
import uuid
from collections.abc import Iterable, Mapping
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, datetime
from pathlib import Path

from gseek.errors import InputError
from gseek.io import detect_input_kind, is_compressed
from gseek.model import FileRef, InputRef, ToolRef
from gseek.types import InputKind, JsonValue
from gseek.version import __version__

from . import hashing

_HASH_WORKERS = hashing._HASH_WORKERS

# Parameters that describe how a job is executed rather than what it computes.
# They are excluded from recipe_hash but preserved in the manifest.
VOLATILE_PARAM_KEYS = frozenset(
    {
        "threads",
        "num_threads",
        "timeout_s",
        "timeout",
        "keep_work",
        "work_dir",
        "cache_dir",
        "verbose",
        "quiet",
        "debug",
        "manifest",
        "manifest_path",
        "output",
        "output_path",
    }
)


def _pkg():
    from gseek import provenance

    return provenance


def utc_now_iso() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def hostname() -> str | None:
    try:
        return socket.gethostname() or None
    except OSError:  # pragma: no cover - platform-dependent
        return None


def platform_label() -> str:
    return f"{platform.system()}-{platform.release()}-{platform.machine()}"


def gseek_version() -> str:
    return __version__


def new_run_id() -> str:
    return uuid.uuid4().hex


# ---------------------------------------------------------------------------
# File/input references
# ---------------------------------------------------------------------------


def file_ref(path: Path) -> FileRef:
    _pkg().validate_path_text(path)
    resolved = path.resolve()
    if not resolved.is_file():
        raise InputError(f"file not found: {path}", context={"path": str(path)})
    return FileRef(
        path=str(resolved),
        size=resolved.stat().st_size,
        sha256=_pkg().sha256_file(resolved),
    )


def input_ref(
    path: Path,
    *,
    kind: InputKind | None = None,
    compute_records: bool = True,
) -> InputRef:
    _pkg().validate_path_text(path)
    resolved = path.resolve()
    if resolved.is_dir():
        if kind is not InputKind.SKETCH:
            raise InputError(
                "directory inputs are only supported for sketch external references",
                context={"path": str(path)},
            )
        digest, size = _pkg()._tree_digest_and_size(resolved)
        return InputRef(
            path=str(resolved),
            size=size,
            sha256=digest,
            kind=InputKind.SKETCH,
            records=None,
            compressed=False,
        )
    if not resolved.is_file():
        raise InputError(f"input file not found: {path}", context={"path": str(path)})
    resolved_kind = kind or detect_input_kind(resolved)
    if compute_records:
        digest, records = _pkg().hash_and_count(resolved, resolved_kind)
    else:
        digest, records = _pkg().sha256_file(resolved), None
    return InputRef(
        path=str(resolved),
        size=resolved.stat().st_size,
        sha256=digest,
        kind=resolved_kind,
        records=records,
        compressed=is_compressed(resolved),
    )


def input_refs(
    paths: Iterable[Path],
    *,
    kind: InputKind | None = None,
    compute_records: bool = True,
) -> tuple[InputRef, ...]:
    """Build :class:`InputRef` values for every path, in input order.

    Two or more files are hashed concurrently: ``hashlib`` releases the GIL
    on large updates, so multi-reference runs scale with cores instead of
    walking every file serially.
    """
    materialized = tuple(paths)
    if len(materialized) > 1:
        workers = min(len(materialized), _HASH_WORKERS)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            return tuple(
                pool.map(
                    lambda path: input_ref(path, kind=kind, compute_records=compute_records),
                    materialized,
                )
            )
    return tuple(
        input_ref(path, kind=kind, compute_records=compute_records) for path in materialized
    )


def tool_refs(tools: Iterable[ToolRef]) -> tuple[ToolRef, ...]:
    return tuple(sorted(tools, key=lambda tool: tool.name))


# ---------------------------------------------------------------------------
# Recipes
# ---------------------------------------------------------------------------


def semantic_params(params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
    """Drop execution-only parameters and unset values for recipe hashing."""
    return {
        str(key): value
        for key, value in params.items()
        if key not in VOLATILE_PARAM_KEYS and value is not None
    }
