"""Index cache models, key computation, and path-safety helpers."""

from __future__ import annotations

import os
from collections.abc import Mapping, Sequence
from contextlib import suppress
from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path
from typing import Any, Protocol

from gseek.model import IndexRef, InputRef
from gseek.provenance import semantic_params, sha256_json
from gseek.types import INDEX_KEY_SCHEMA, JsonValue

_DEFAULT_LOCK_TIMEOUT_S = 300.0
_LOCK_POLL_S = 0.1
_LEASE_FILE = ".inuse"
_LEASE_PREFIX = ".inuse-"
_OWNER_FILE = ".owner.json"
_LEASE_FRESH_S = 3600.0
_LEASE_REFRESH_S = 300.0
_HEX_DIGITS = frozenset("0123456789abcdefABCDEF")


class IndexPolicy(StrEnum):
    """How an alignment request should use the index cache."""

    AUTO = "auto"
    REUSE = "reuse"
    REBUILD = "rebuild"
    NONE = "none"


@dataclass(frozen=True, slots=True)
class IndexGcEntry:
    key: str
    adapter: str
    path: Path
    size_bytes: int
    created_at: str | None
    removed: bool = False
    inode: int | None = None
    mtime_ns: int | None = None


class _StoreContract(Protocol):
    root: Path
    enabled: bool
    verify_artifacts: bool
    _root_ready: bool

    @property
    def index_root(self) -> Path: ...

    def _require_enabled(self) -> None: ...

    def _ensure_root(self) -> None: ...

    def adapter_root(self, adapter: str) -> Path: ...

    def _ensure_adapter_root(self, adapter: str) -> Path: ...

    def path_for(self, adapter: str, key: str) -> Path: ...

    def lock(self, adapter: str, key: str, *, timeout_s: float | None = None) -> Any: ...

    def list_indexes(self) -> tuple[IndexGcEntry, ...]: ...

    def _stale_staging_entries(self) -> list[IndexGcEntry]: ...

    def lookup(self, adapter: str, key: str) -> IndexRef | None: ...


def default_cache_root() -> Path:
    """Resolve the cache root: ``GSEEK_CACHE_DIR`` > XDG > ``~/.cache/gseek``."""
    configured = os.environ.get("GSEEK_CACHE_DIR")
    if configured:
        return Path(configured).expanduser()
    xdg = os.environ.get("XDG_CACHE_HOME")
    if xdg:
        return Path(xdg).expanduser() / "gseek"
    return Path.home() / ".cache" / "gseek"


def compute_index_key(
    *,
    adapter: str,
    adapter_version: str,
    targets: Sequence[InputRef],
    params: Mapping[str, JsonValue],
    tool_versions: Mapping[str, str],
    tool_hashes: Mapping[str, str] | None = None,
    format_version: str = "1",
) -> str:
    """Compute the deterministic key for an index build."""
    payload = {
        "schema": INDEX_KEY_SCHEMA,
        "adapter": adapter,
        "adapter_version": adapter_version,
        "format_version": format_version,
        "params": semantic_params(params),
        "targets": [
            {"sha256": item.sha256, "kind": item.kind.value, "size": item.size} for item in targets
        ],
        "tools": {name: tool_versions[name] for name in sorted(tool_versions)},
    }
    if tool_hashes:
        payload["tool_hashes"] = {name: tool_hashes[name] for name in sorted(tool_hashes)}
    return sha256_json(payload)


def _lock_timeout_from_env() -> float:
    """Lock timeout in seconds, overridable via GSEEK_INDEX_LOCK_TIMEOUT."""
    raw = os.environ.get("GSEEK_INDEX_LOCK_TIMEOUT", "")
    if raw:
        with suppress(ValueError):
            value = float(raw)
            if value > 0:
                return value
    return _DEFAULT_LOCK_TIMEOUT_S


def _valid_key(key: str) -> bool:
    """Require the 64-char SHA-256 shape used by :func:`compute_index_key`.

    A permissive key (``"."`` in particular) would make ``path_for`` resolve to
    the adapter directory itself, so a publish could delete the whole cache.
    """
    return len(key) == 64 and all(char in _HEX_DIGITS for char in key)


def _valid_sha256(value: str) -> bool:
    return len(value) == 64 and all(char in _HEX_DIGITS for char in value)


def _valid_artifact_path(value: str) -> bool:
    """Validate an exact relative artifact path stored in ``index.json``."""
    if not value or value in {".", ".."}:
        return False
    path = Path(value)
    return not path.is_absolute() and ".." not in path.parts


def _verify_artifacts_from_env() -> bool:
    raw = os.environ.get("GSEEK_INDEX_VERIFY", "").strip().lower()
    return raw in {"1", "true", "yes", "on", "full"}


def _resolved_within(path: Path, root: Path) -> bool:
    """True when *path* resolves inside *root* without following an escape."""
    try:
        return path.resolve().is_relative_to(root.resolve())
    except (OSError, RuntimeError):
        return False


def _harden_dir(path: Path) -> None:
    """Best-effort private mode for a cache directory (never follow a link)."""
    if path.is_symlink():
        return
    with suppress(OSError):  # pragma: no cover - read-only/exotic filesystem
        os.chmod(path, 0o700)


def _harden_tree(path: Path) -> None:
    """Best-effort private modes for a freshly built index tree."""
    if path.is_symlink():
        return
    for root, _directories, files in os.walk(path):
        _harden_dir(Path(root))
        for name in files:
            child = Path(root) / name
            if child.is_symlink():
                continue
            with suppress(OSError):  # pragma: no cover - read-only/exotic filesystem
                os.chmod(child, 0o600)


def tree_size(path: Path) -> int:
    """Total regular-file size under *path* (tolerant; cf. provenance.directory_size,
    which is strict and raises on unreadable trees)."""
    total = 0
    for child in path.rglob("*"):
        if child.is_file():
            try:
                total += child.stat().st_size
            except OSError:  # pragma: no cover - race
                continue
    return total


def _valid_entry(entry: str) -> bool:
    """Reject absolute/escaping/globbing entry names from index manifests."""
    if not entry or entry in {".", ".."}:
        return False
    path = Path(entry)
    if path.is_absolute() or ".." in path.parts:
        return False
    return not any(char in entry for char in "*?[")


def _valid_artifact_pattern(pattern: str) -> bool:
    """Reject artifact glob patterns that escape the index directory.

    Wildcards are allowed (patterns are matched with ``Path.glob``); absolute
    patterns crash ``Path.glob`` and ``..`` components could match outside the
    cache, so both are cache misses instead.
    """
    if not pattern or pattern.startswith(("/", "\\")):
        return False
    return ".." not in Path(pattern).parts


def _entry_exists(directory: Path, entry: str) -> bool:
    """Return True for a file/dir entry or a prefix with artifacts."""
    if (directory / entry).exists():
        return True
    return any(directory.glob(f"{entry}.*"))
