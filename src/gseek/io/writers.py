"""Atomic file writers and deterministic FASTA target materialization."""

from __future__ import annotations

import os
import secrets
from collections.abc import Sequence
from contextlib import suppress
from pathlib import Path
from typing import IO, Literal

from gseek.errors import DuplicateIdError, InputError

from .base import SequenceRecord
from .fasta import expand_fasta_paths, iter_fasta

_DuplicatePolicy = Literal["error", "first", "prefix", "allow"]


def _write_fasta_record(
    handle: IO[str],
    record: SequenceRecord,
    *,
    width: int,
    uppercase: bool,
) -> None:
    handle.write(f">{record.header}\n")
    sequence = record.sequence.upper() if uppercase else record.sequence
    for start in range(0, len(sequence), width):
        handle.write(sequence[start : start + width] + "\n")
    if not sequence:
        handle.write("\n")


def _open_atomic_temp(path: Path, *, mode: int) -> tuple[int, Path]:
    """Create an exclusive temp file next to *path* with umask applied.

    ``os.open(..., mode)`` lets the kernel apply the process umask without the
    global ``os.umask`` dance (which races with other threads).
    """
    flags = os.O_RDWR | os.O_CREAT | os.O_EXCL | getattr(os, "O_BINARY", 0)
    for _ in range(100):
        candidate = path.parent / f".{path.name}.{secrets.token_hex(8)}.tmp"
        try:
            descriptor = os.open(candidate, flags, mode)
        except FileExistsError:
            continue
        return descriptor, candidate
    raise InputError(
        f"could not create a temporary file next to {path}",
        context={"path": str(path)},
    )


def _atomic_text_writer(path: Path) -> tuple[IO[str], Path]:
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = _open_atomic_temp(path, mode=0o666)
    handle = os.fdopen(descriptor, "w", encoding="utf-8", newline="\n")
    return handle, temporary


def merge_fasta(
    paths: Sequence[Path],
    dest: Path,
    *,
    width: int = 60,
    uppercase: bool = False,
    on_duplicate: _DuplicatePolicy = "error",
    sort_files: bool = True,
) -> Path:
    """Merge FASTA files into a deterministic, atomically published *dest*.

    IDs are preserved verbatim. Duplicate IDs across files are an error by
    default; ``on_duplicate="first"`` keeps the first occurrence,
    ``"prefix"`` rewrites later collisions as ``<file-stem>|<id>``, and
    ``"allow"`` keeps every record (BLAST accepts duplicate subject IDs).

    This is the canonical target materialization used before indexing. Index
    keys hash the original target files; merging is deterministic for a given
    input set, and adapter/gseek versions are part of the key.
    """
    if width < 1:
        raise InputError(f"width must be >= 1, got {width}")
    if on_duplicate not in ("error", "first", "prefix", "allow"):
        raise InputError(
            f"unknown on_duplicate policy: {on_duplicate!r}; "
            "expected one of error/first/prefix/allow"
        )
    expanded = expand_fasta_paths(paths, sort=sort_files)

    dest.parent.mkdir(parents=True, exist_ok=True)
    handle, temporary = _atomic_text_writer(dest)
    seen: dict[str, Path] = {}
    _prefix_uses: dict[str, int] = {}
    try:
        for source in expanded:
            for record in iter_fasta(source):
                sequence_id = record.sequence_id
                if sequence_id in seen:
                    if on_duplicate == "error":
                        raise DuplicateIdError(
                            f"duplicate sequence ID {sequence_id!r} in {source} "
                            f"(first seen in {seen[sequence_id]})",
                            hint="this backend rejects duplicate target IDs; "
                            "blast/minimap2 accept them (see dev/adapter-matrix.md §0.6)",
                            context={
                                "sequence_id": sequence_id,
                                "first": str(seen[sequence_id]),
                                "duplicate": str(source),
                            },
                        )
                    if on_duplicate == "first":
                        continue
                    if on_duplicate == "allow":
                        seen.setdefault(sequence_id, source)
                        _write_fasta_record(
                            handle,
                            SequenceRecord(sequence_id, record.sequence, record.description),
                            width=width,
                            uppercase=uppercase,
                        )
                        continue
                    # Prefix by source stem; same-stem sources (dir1/ref.fa,
                    # dir2/ref.fa) get deterministic _2/_3 suffixes instead of
                    # a spurious collision.
                    stem = source.stem
                    uses = _prefix_uses.get(stem, 0)
                    _prefix_uses[stem] = uses + 1
                    prefix = stem if uses == 0 else f"{stem}_{uses + 1}"
                    sequence_id = f"{prefix}|{sequence_id}"
                    if sequence_id in seen:
                        raise DuplicateIdError(
                            f"duplicate sequence ID after prefixing: {sequence_id!r}",
                            context={"sequence_id": sequence_id},
                        )
                seen[sequence_id] = source
                _write_fasta_record(
                    handle,
                    SequenceRecord(sequence_id, record.sequence, record.description),
                    width=width,
                    uppercase=uppercase,
                )
        handle.flush()
        os.fsync(handle.fileno())
    except BaseException:
        # close() re-flushes and may raise again (ENOSPC), which would mask
        # the real failure and leak the temporary file.
        with suppress(OSError):
            handle.close()
        temporary.unlink(missing_ok=True)
        raise
    else:
        with suppress(OSError):  # pragma: no cover - close after clean flush
            handle.close()
        _atomic_publish(temporary, dest)
    return dest


def _atomic_publish(temporary: Path, destination: Path, *, mode: int | None = None) -> None:
    """chmod-per-rename-per-dirsync: the visible file must be durable.

    ``mode=None`` keeps the permissions the temp file got from the umask at
    creation time. Callers that publish sensitive data (run manifests) pass an
    explicit private mode.
    """
    if mode is not None:
        os.chmod(temporary, mode)
    os.replace(temporary, destination)
    try:
        descriptor = os.open(destination.parent, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
    except OSError:  # pragma: no cover - exotic filesystems
        return
    try:
        os.fsync(descriptor)
    except OSError:  # pragma: no cover - not all filesystems support it
        pass
    finally:
        os.close(descriptor)


def atomic_write_text(
    path: Path, text: str, *, encoding: str = "utf-8", mode: int | None = None
) -> None:
    """Atomically write *text* to *path* (same-directory temp + rename)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = _open_atomic_temp(path, mode=mode if mode is not None else 0o666)
    try:
        with os.fdopen(descriptor, "w", encoding=encoding, newline="\n") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        _atomic_publish(temporary, path, mode=mode)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise


def atomic_write_bytes(path: Path, data: bytes, *, mode: int | None = None) -> None:
    """Atomically write *data* to *path*."""
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = _open_atomic_temp(path, mode=mode if mode is not None else 0o666)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        _atomic_publish(temporary, path, mode=mode)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
