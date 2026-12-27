"""Index listing and garbage-collection mixin."""

from __future__ import annotations

import json
import math
import shutil
import time
from contextlib import suppress

from gseek.errors import CacheError, IndexLockError, UsageError

from .core import (
    IndexGcEntry,
    _resolved_within,
    _StoreContract,
    tree_size,
)
from .leases import _lease_is_fresh, _same_entry_identity, _staging_owner_alive


class _GcMixin:
    def list_indexes(self: _StoreContract) -> tuple[IndexGcEntry, ...]:
        if self.index_root.is_symlink() or not self.index_root.is_dir():
            return ()
        entries: list[IndexGcEntry] = []
        for adapter_dir in sorted(self.index_root.iterdir()):
            if (
                adapter_dir.is_symlink()
                or not adapter_dir.is_dir()
                or adapter_dir.name.startswith(".")
                or not _resolved_within(adapter_dir, self.index_root)
            ):
                continue
            for index_dir in sorted(adapter_dir.iterdir()):
                if (
                    index_dir.is_symlink()
                    or not index_dir.is_dir()
                    or index_dir.name.startswith(".")
                    or not _resolved_within(index_dir, adapter_dir)
                ):
                    continue
                manifest_path = index_dir / "index.json"
                created_at: str | None = None
                if manifest_path.is_file():
                    try:
                        data = json.loads(manifest_path.read_text(encoding="utf-8"))
                    except (OSError, json.JSONDecodeError):
                        data = None
                    if isinstance(data, dict) and data.get("created_at") is not None:
                        created_at = str(data["created_at"])
                inode: int | None = None
                mtime_ns: int | None = None
                try:
                    stat_result = index_dir.stat()
                except OSError:
                    pass
                else:
                    inode = stat_result.st_ino
                    mtime_ns = stat_result.st_mtime_ns
                entries.append(
                    IndexGcEntry(
                        key=index_dir.name,
                        adapter=adapter_dir.name,
                        path=index_dir,
                        size_bytes=tree_size(index_dir),
                        created_at=created_at,
                        inode=inode,
                        mtime_ns=mtime_ns,
                    )
                )
        entries.sort(key=lambda entry: (entry.created_at or "", entry.adapter, entry.key))
        return tuple(entries)

    def _stale_staging_entries(self: _StoreContract) -> list[IndexGcEntry]:
        """Leftover ``.staging-*`` directories from crashed builds.

        A staging directory is transient by construction; its name embeds the
        builder's pid, so anything owned by a dead process is pure garbage
        that neither ``list_indexes`` nor ``gc`` would otherwise reclaim.
        """
        stale: list[IndexGcEntry] = []
        if self.index_root.is_symlink() or not self.index_root.is_dir():
            return stale
        for adapter_dir in sorted(self.index_root.iterdir()):
            if (
                adapter_dir.is_symlink()
                or not adapter_dir.is_dir()
                or not _resolved_within(adapter_dir, self.index_root)
            ):
                continue
            for child in sorted(adapter_dir.iterdir()):
                if (
                    child.is_symlink()
                    or not child.is_dir()
                    or not child.name.startswith(".staging-")
                    or not _resolved_within(child, adapter_dir)
                ):
                    continue
                if _staging_owner_alive(child):
                    continue
                stale.append(
                    IndexGcEntry(
                        key=child.name,
                        adapter=adapter_dir.name,
                        path=child,
                        size_bytes=tree_size(child),
                        created_at=None,
                    )
                )
        return stale

    def gc(
        self: _StoreContract,
        *,
        max_bytes: int | None = None,
        max_age_days: float | None = None,
        dry_run: bool = True,
    ) -> tuple[IndexGcEntry, ...]:
        """Remove old/large indexes (oldest first); returns affected entries."""
        if not self.enabled:
            return ()
        if max_bytes is not None and max_bytes < 0:
            raise UsageError(f"max_bytes must be non-negative, got {max_bytes}")
        if max_age_days is not None and (not math.isfinite(max_age_days) or max_age_days < 0):
            raise UsageError(f"max_age_days must be a non-negative number, got {max_age_days}")
        now = time.time()
        entries = list(self.list_indexes())
        total = sum(entry.size_bytes for entry in entries)
        selected: list[IndexGcEntry] = []
        for entry in entries:
            if _lease_is_fresh(entry.path):
                continue  # a run is using this index right now
            too_old = False
            if max_age_days is not None and entry.created_at:
                try:
                    from datetime import datetime

                    created = datetime.fromisoformat(
                        entry.created_at.replace("Z", "+00:00")
                    ).timestamp()
                    too_old = (now - created) > max_age_days * 86400
                except ValueError:
                    too_old = False
            too_large = max_bytes is not None and total > max_bytes
            if too_old or too_large:
                selected.append(entry)
                total -= entry.size_bytes
        # Staging leftovers are garbage independent of the budget policy.
        selected.extend(self._stale_staging_entries())
        if dry_run:
            return tuple(selected)
        removed: list[IndexGcEntry] = []
        for entry in selected:
            if entry.path.is_symlink() or not _resolved_within(entry.path, self.index_root):
                continue
            if entry.key.startswith(".staging-"):
                # Garbage from a crashed build (dead pid): re-check the owner
                # after listing, then drop.
                if _staging_owner_alive(entry.path):
                    continue
                shutil.rmtree(entry.path, ignore_errors=True)
                if not entry.path.exists():
                    removed.append(
                        IndexGcEntry(
                            key=entry.key,
                            adapter=entry.adapter,
                            path=entry.path,
                            size_bytes=entry.size_bytes,
                            created_at=entry.created_at,
                            removed=True,
                        )
                    )
                continue
            # Best-effort: never delete an index while another process holds
            # its build lock. Skip it and let a later GC retry.
            try:
                with self.lock(entry.adapter, entry.key, timeout_s=0.1):
                    # A rebuild may have replaced this directory while we were
                    # waiting for the lock; never delete the new generation.
                    if _lease_is_fresh(entry.path) or not _same_entry_identity(entry):
                        continue
                    shutil.rmtree(entry.path, ignore_errors=True)
            except (IndexLockError, CacheError):
                continue
            if entry.path.exists():
                continue
            # The flock lives on the inode; the leftover lock file would
            # otherwise accumulate one entry per GC'd index forever.
            with suppress(OSError):
                (self.adapter_root(entry.adapter) / f"{entry.key}.lock").unlink()
            removed.append(
                IndexGcEntry(
                    key=entry.key,
                    adapter=entry.adapter,
                    path=entry.path,
                    size_bytes=entry.size_bytes,
                    created_at=entry.created_at,
                    removed=True,
                )
            )
        return tuple(removed)
