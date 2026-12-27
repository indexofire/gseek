"""Index leases and cross-process staging-owner helpers."""

from __future__ import annotations

import json
import os
import threading
import time
import uuid
from contextlib import suppress
from pathlib import Path
from typing import TYPE_CHECKING

from .core import (
    _LEASE_FILE,
    _LEASE_FRESH_S,
    _LEASE_PREFIX,
    _LEASE_REFRESH_S,
    _OWNER_FILE,
    IndexGcEntry,
)

if TYPE_CHECKING:
    from .store import IndexStore


def _lease_is_fresh(index_dir: Path) -> bool:
    """True when any in-use lease was touched recently."""
    try:
        leases = tuple(index_dir.glob(f"{_LEASE_FILE}*"))
    except OSError:
        return False
    for lease in leases:
        try:
            age = time.time() - lease.stat().st_mtime
        except OSError:
            continue
        if age < _LEASE_FRESH_S:
            return True
    return False


def _same_entry_identity(entry: IndexGcEntry) -> bool:
    """True when a listed index is still the same directory at delete time."""
    if entry.inode is None:
        return True
    try:
        stat_result = entry.path.stat()
    except OSError:
        return False
    return stat_result.st_ino == entry.inode and stat_result.st_mtime_ns == entry.mtime_ns


def _process_identity() -> dict[str, str]:
    """Identity of the current process strong enough to survive pid reuse."""
    identity: dict[str, str] = {"pid": str(os.getpid())}
    with suppress(OSError):  # pragma: no cover - non-Linux
        identity["boot_id"] = Path("/proc/sys/kernel/random/boot_id").read_text().strip()
    try:
        stat = Path(f"/proc/{os.getpid()}/stat").read_text()
        # comm may contain spaces/parens: fields resume after the last ')'.
        fields = stat[stat.rfind(")") + 1 :].split()
        identity["starttime"] = fields[19]  # field 22 overall
    except (OSError, IndexError):  # pragma: no cover - non-Linux
        pass
    return identity


def _staging_owner_alive(staging: Path) -> bool:
    """Return True when the staging directory's creating process still runs.

    Prefers the recorded boot_id/pid/starttime triple (immune to pid reuse);
    directories from older versions fall back to the pid embedded in the name.
    """
    owner_file = staging / _OWNER_FILE
    if owner_file.is_file():
        try:
            owner = json.loads(owner_file.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            return False  # unreadable identity: treat as garbage
        if not isinstance(owner, dict):
            return False  # malformed identity: treat as garbage
        recorded_boot = str(owner.get("boot_id", ""))
        current_boot = _process_identity().get("boot_id", "")
        if recorded_boot and current_boot and recorded_boot != current_boot:
            return False  # different boot: the pid cannot be the same process
        pid = str(owner.get("pid", ""))
        recorded_start = str(owner.get("starttime", ""))
        if not pid.isdigit():
            return False
        try:
            os.kill(int(pid), 0)
        except ProcessLookupError:
            return False
        except (OSError, OverflowError):
            return True  # exists but is not ours; assume alive
        if recorded_start:
            try:
                stat = Path(f"/proc/{pid}/stat").read_text()
                fields = stat[stat.rfind(")") + 1 :].split()
                if fields[19] != recorded_start:
                    return False  # pid reused by a different process
            except (OSError, IndexError):  # pragma: no cover - process raced out
                return False
        return True

    parts = staging.name.split("-")  # legacy: .staging-{key}-{pid}-{uuid}
    if len(parts) < 4:
        return False
    try:
        pid = int(parts[-2])
    except ValueError:
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except (OSError, OverflowError):
        return True  # exists but is not ours; assume alive
    return True


class IndexLease:
    """A keep-alive lease for one index used by a running command."""

    def __init__(
        self,
        store: IndexStore,
        adapter: str,
        key: str,
        *,
        interval_s: float = _LEASE_REFRESH_S,
    ) -> None:
        self.store = store
        self.adapter = adapter
        self.key = key
        self.interval_s = max(0.001, interval_s)
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None
        self._lease_path: Path | None = None

    def _touch(self) -> None:
        if self._lease_path is None:
            return
        with suppress(OSError):
            self._lease_path.touch()

    def start(self) -> None:
        index_dir = self.store.path_for(self.adapter, self.key)
        self._lease_path = index_dir / f"{_LEASE_PREFIX}{os.getpid()}-{uuid.uuid4().hex[:12]}"
        self._touch()
        self._thread = threading.Thread(target=self._heartbeat, daemon=True)
        self._thread.start()

    def _heartbeat(self) -> None:
        while not self._stop.wait(self.interval_s):
            self._touch()

    def close(self) -> None:
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=1.0)
        if self._lease_path is not None:
            with suppress(OSError):
                self._lease_path.unlink()

    def __enter__(self) -> IndexLease:
        self.start()
        return self

    def __exit__(self, *args: object) -> None:
        self.close()
