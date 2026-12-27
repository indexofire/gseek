"""Content hashing and directory-tree digests."""

from __future__ import annotations

import hashlib
import os
from collections.abc import Iterable
from pathlib import Path

from gseek.errors import InputError
from gseek.io import count_records, is_compressed
from gseek.types import InputKind

_CHUNK_SIZE = 1024 * 1024
# Concurrent file-hash workers (hashlib releases the GIL on big updates).
_HASH_WORKERS = min(8, (os.cpu_count() or 2))
_DEFAULT_MAX_TREE_ENTRIES = 1_000_000


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_text(text: str) -> str:
    return sha256_bytes(text.encode("utf-8"))


def validate_path_text(path: Path) -> str:
    """Reject paths containing control characters that can forge tool output."""
    text = str(path)
    if any(ord(char) < 32 or ord(char) == 127 for char in text):
        raise InputError(
            "path contains control characters",
            context={"path": repr(text)},
        )
    return text


def sha256_file(path: Path, *, chunk_size: int = _CHUNK_SIZE) -> str:
    """Hash a file without loading it into memory."""
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            while chunk := handle.read(chunk_size):
                digest.update(chunk)
    except OSError as exc:
        raise InputError(
            f"cannot read file for hashing: {path}: {exc}", context={"path": str(path)}
        ) from exc
    return digest.hexdigest()


def hash_and_count(
    path: Path, kind: InputKind, *, chunk_size: int = _CHUNK_SIZE
) -> tuple[str, int]:
    """Hash a file and count its records in one pass when possible.

    For uncompressed FASTA the header count is accumulated from the same byte
    chunks fed to the digest (``b"\\n>"`` plus a leading ``b">"``), halving
    the full-file scans ``input_ref`` performs on every run. Compressed files
    and FASTQ fall back to the separate passes (FASTQ counting must validate
    the four-line record structure).
    """
    if kind is not InputKind.FASTA or is_compressed(path):
        return sha256_file(path, chunk_size=chunk_size), count_records(path, kind)

    digest = hashlib.sha256()
    headers = 0
    previous_byte = b""
    try:
        with path.open("rb") as handle:
            first = True
            while chunk := handle.read(chunk_size):
                digest.update(chunk)
                if first and chunk[:1] == b">":
                    headers += 1
                first = False
                # A header line starts at a record boundary: the byte before
                # '>' must be a newline. Keep one byte across chunk edges so a
                # boundary-spanning "\n>" is not missed or double-counted.
                if previous_byte == b"\n" and chunk[:1] == b">":
                    headers += 1
                headers += chunk.count(b"\n>")
                previous_byte = chunk[-1:]
    except OSError as exc:
        raise InputError(
            f"cannot read file for hashing: {path}: {exc}", context={"path": str(path)}
        ) from exc
    return digest.hexdigest(), headers


def _tree_entries(root: Path, *, max_entries: int | None = None) -> Iterable[tuple[Path, str, str]]:
    """Yield regular files/directories in deterministic relative-path order.

    Symlinks are rejected: following them would make a manifest depend on
    files outside the external reference and complicate reproducibility.
    """
    entries: list[Path] = []
    try:
        for path in root.rglob("*"):
            entries.append(path)
            if max_entries is not None and len(entries) > max_entries:
                raise InputError(
                    f"directory tree has too many entries (limit {max_entries})",
                    context={"path": str(root), "limit": str(max_entries)},
                )
        entries.sort(key=lambda path: path.relative_to(root).as_posix())
    except OSError as exc:
        raise InputError(
            f"cannot read directory for hashing: {root}: {exc}", context={"path": str(root)}
        ) from exc
    for path in entries:
        relative = path.relative_to(root).as_posix()
        if path.is_symlink():
            raise InputError(
                "external reference directory contains a symlink",
                context={"path": str(path)},
                hint="use a real directory or a single .sig/.zip file",
            )
        if path.is_dir():
            yield path, relative, "D"
        elif path.is_file():
            yield path, relative, "F"
        else:
            raise InputError(
                "external reference directory contains an unsupported entry",
                context={"path": str(path)},
            )


def sha256_tree(path: Path, *, max_entries: int | None = None) -> str:
    """Hash a directory tree deterministically (relative paths + file bytes).

    The tree hash is not a hash of a tar/zip; it is gseek's stable directory
    identity. Entries are sorted by POSIX relative path and include type, path,
    and regular-file content. Symlinks are rejected.
    """
    return _tree_digest_and_size(
        path, max_entries=_DEFAULT_MAX_TREE_ENTRIES if max_entries is None else max_entries
    )[0]


def directory_size(path: Path, *, max_entries: int | None = None) -> int:
    """Total size of regular files in a directory tree (symlinks rejected).

    Stat-only: callers that only need a size (external-reference validation)
    must not pay for a full tree hash.
    """
    root = path.resolve()
    if not root.is_dir():
        raise InputError(f"directory not found: {path}", context={"path": str(path)})
    total = 0
    for child, _relative, kind in _tree_entries(
        root, max_entries=_DEFAULT_MAX_TREE_ENTRIES if max_entries is None else max_entries
    ):
        if kind == "F":
            try:
                total += child.stat().st_size
            except OSError as exc:
                raise InputError(
                    f"cannot stat directory entry: {child}: {exc}",
                    context={"path": str(child)},
                ) from exc
    return total


def _tree_digest_and_size(path: Path, *, max_entries: int | None = None) -> tuple[str, int]:
    """One traversal producing both the tree digest and its total size.

    ``input_ref`` and ``verify_manifest`` need both; computing them with two
    separate ``rglob`` walks doubled the stat traffic on large sketch
    databases (thousands of SST files).
    """
    root = path.resolve()
    if not root.is_dir():
        raise InputError(f"directory not found: {path}", context={"path": str(path)})
    digest = hashlib.sha256(b"gseek.tree/1\0")
    total = 0
    for child, relative, kind in _tree_entries(
        root, max_entries=_DEFAULT_MAX_TREE_ENTRIES if max_entries is None else max_entries
    ):
        encoded = relative.encode("utf-8")
        digest.update(kind.encode("ascii") + b"\0")
        digest.update(encoded + b"\0")
        if kind == "F":
            try:
                size = child.stat().st_size
            except OSError as exc:
                raise InputError(
                    f"cannot stat directory entry: {child}: {exc}",
                    context={"path": str(child)},
                ) from exc
            total += size
            digest.update(bytes.fromhex(sha256_file(child)))
    return digest.hexdigest(), total
