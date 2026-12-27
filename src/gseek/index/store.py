"""Filesystem cache store with locking and leases."""

from __future__ import annotations

import os
import time
from collections.abc import Iterator
from contextlib import contextmanager, suppress
from pathlib import Path

from gseek.errors import CacheError, IndexLockError

try:  # pragma: no cover - platform-specific
    import fcntl
except ImportError:  # pragma: no cover - Windows
    fcntl = None  # type: ignore[assignment]

from .core import (
    _LEASE_FILE,
    _LEASE_REFRESH_S,
    _LOCK_POLL_S,
    _harden_dir,
    _lock_timeout_from_env,
    _resolved_within,
    _valid_key,
    _verify_artifacts_from_env,
    default_cache_root,
)
from .gc import _GcMixin
from .leases import IndexLease
from .publish import _PublishMixin


class IndexStore(_PublishMixin, _GcMixin):
    """A filesystem cache for adapter indexes."""

    def __init__(
        self,
        root: Path | None = None,
        *,
        enabled: bool = True,
        verify_artifacts: bool | None = None,
    ) -> None:
        self.root = (root or default_cache_root()).expanduser()
        self.enabled = enabled
        # Metadata (size) is checked on every hit; full hashing is opt-in so a
        # cache hit never re-reads a multi-gigabyte index by default.
        self.verify_artifacts = (
            _verify_artifacts_from_env() if verify_artifacts is None else verify_artifacts
        )
        self._root_ready = False

    @property
    def index_root(self) -> Path:
        return self.root / "index"

    def _require_enabled(self) -> None:
        if not self.enabled:
            raise CacheError("index cache is disabled (enabled=False)")

    def _ensure_root(self) -> None:
        if not self.enabled:
            return
        if self._root_ready:
            return
        try:
            self.index_root.mkdir(parents=True, exist_ok=True, mode=0o700)
        except OSError as exc:
            raise CacheError(f"cannot create cache directory {self.index_root}: {exc}") from exc
        if self.index_root.is_symlink() or not _resolved_within(self.index_root, self.root):
            raise CacheError(f"cache index directory escapes the cache root: {self.index_root}")
        _harden_dir(self.index_root)
        self._root_ready = True

    def adapter_root(self, adapter: str) -> Path:
        if (
            not adapter
            or adapter in {".", ".."}
            or "/" in adapter
            or "\\" in adapter
            or ".." in adapter
        ):
            raise CacheError(f"invalid adapter name for cache path: {adapter!r}")
        return self.index_root / adapter

    def _ensure_adapter_root(self, adapter: str) -> Path:
        root = self.adapter_root(adapter)
        try:
            root.mkdir(parents=True, exist_ok=True, mode=0o700)
        except OSError as exc:
            raise CacheError(f"cannot create cache directory {root}: {exc}") from exc
        if root.is_symlink() or not _resolved_within(root, self.index_root):
            raise CacheError(f"cache adapter directory escapes the cache root: {root}")
        _harden_dir(root)
        return root

    def path_for(self, adapter: str, key: str) -> Path:
        if not _valid_key(key):
            raise CacheError(f"invalid index key: {key!r}")
        return self.adapter_root(adapter) / key

    @contextmanager
    def lock(
        self,
        adapter: str,
        key: str,
        *,
        timeout_s: float | None = None,
    ) -> Iterator[None]:
        """Acquire an exclusive cross-process lock for one index key.

        The default timeout comes from ``GSEEK_INDEX_LOCK_TIMEOUT`` (seconds)
        or 300s: large references can legitimately index for longer, and the
        waiter should keep waiting rather than fail.
        """
        self._require_enabled()
        self._ensure_root()
        if not _valid_key(key):
            raise CacheError(f"invalid index key: {key!r}")
        if timeout_s is None:
            timeout_s = _lock_timeout_from_env()
        root = self._ensure_adapter_root(adapter)
        lock_path = root / f"{key}.lock"
        if fcntl is None:  # pragma: no cover - Windows fallback
            yield
            return
        deadline = time.monotonic() + timeout_s
        while True:
            descriptor = os.open(lock_path, os.O_CREAT | os.O_RDWR, 0o600)
            try:
                while True:
                    try:
                        fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
                        break
                    except BlockingIOError:
                        if time.monotonic() >= deadline:
                            os.close(descriptor)
                            raise IndexLockError(
                                f"timed out waiting for index lock: {lock_path}",
                                context={"adapter": adapter, "key": key},
                            ) from None
                        time.sleep(_LOCK_POLL_S)
                # A GC between open and flock may have unlinked this lock file:
                # our fd would then guard an orphan inode while a new locker
                # opens a fresh one and both "hold" the lock. Re-validate.
                try:
                    same_inode = os.fstat(descriptor).st_ino == os.stat(lock_path).st_ino
                except OSError:
                    same_inode = False
                if same_inode:
                    break
            except BaseException:
                with suppress(OSError):
                    os.close(descriptor)
                raise
            with suppress(OSError):
                os.close(descriptor)
        try:
            yield
        finally:
            try:
                fcntl.flock(descriptor, fcntl.LOCK_UN)
            finally:
                with suppress(OSError):
                    os.close(descriptor)

    def mark_in_use(self, adapter: str, key: str) -> None:
        """Refresh the in-use lease for one index.

        GC skips leased indexes: an external tool may be reading the index
        right now, and deleting it mid-run fails the pipeline. The lease is a
        dotfile inside the index directory whose mtime is the heartbeat.
        """
        index_dir = self.path_for(adapter, key)
        with suppress(OSError):
            (index_dir / _LEASE_FILE).touch()

    def lease(
        self,
        adapter: str,
        key: str,
        *,
        interval_s: float = _LEASE_REFRESH_S,
    ) -> IndexLease:
        """Return a keep-alive lease for an index used by a running command."""
        return IndexLease(self, adapter, key, interval_s=interval_s)
