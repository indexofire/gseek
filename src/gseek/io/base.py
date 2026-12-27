"""Shared sequence, compression, and decoded-text helpers for gseek.io."""

from __future__ import annotations

import bz2
import gzip
import lzma
import os
import re
import zlib
from collections.abc import Iterator
from contextlib import contextmanager, suppress
from dataclasses import dataclass
from pathlib import Path
from typing import IO, Literal, cast

from gseek.errors import InputError, ParseError

_FASTA_SUFFIXES = frozenset({".fa", ".fasta", ".fna", ".ffn", ".frn", ".fas", ".fsa", ".faa"})
_FASTQ_SUFFIXES = frozenset({".fq", ".fastq"})
_WHITESPACE_RE = re.compile(r"\s")
_COMPRESSION_SUFFIXES = frozenset({".gz", ".bz2", ".xz"})
_DuplicatePolicy = Literal["error", "first", "prefix", "allow"]


@dataclass(frozen=True, slots=True)
class SequenceRecord:
    """One FASTA/FASTQ record.

    ``sequence_id`` is the first whitespace-delimited token of the header;
    ``description`` is the remainder (possibly empty).
    """

    sequence_id: str
    sequence: str
    description: str = ""

    def __post_init__(self) -> None:
        if not self.sequence_id:
            raise InputError("sequence ID must not be empty")
        if _WHITESPACE_RE.search(self.sequence_id):
            raise InputError(f"sequence ID must not contain whitespace: {self.sequence_id!r}")
        if any(ord(char) < 32 or ord(char) == 127 for char in self.sequence_id):
            raise InputError(
                f"sequence ID must not contain control characters: {self.sequence_id!r}"
            )

    @property
    def header(self) -> str:
        return f"{self.sequence_id} {self.description}".strip()


def strip_compression_suffix(path: Path) -> Path:
    """Return *path* without a trailing ``.gz``/``.bz2``/``.xz`` suffix."""
    if path.suffix.lower() in _COMPRESSION_SUFFIXES:
        return path.with_suffix("")
    return path


def is_compressed(path: Path) -> bool:
    return path.suffix.lower() in _COMPRESSION_SUFFIXES


class _LimitedTextReader:
    """Count decompressed characters and fail before an expansion bomb grows."""

    _READ_CHUNK = 64 * 1024

    def __init__(self, handle: IO[str], limit: int, path: Path) -> None:
        self._handle = handle
        self._limit = limit
        self._path = path
        self._count = 0

    def _check(self, text: str) -> str:
        self._count += len(text)
        if self._count > self._limit:
            raise ParseError(
                f"decompressed input exceeds {self._limit} characters: {self._path}",
                path=str(self._path),
            )
        return text

    def _readline(self, size: int = -1) -> str:
        if size == 0:
            return ""
        parts: list[str] = []
        total = 0
        while True:
            chunk_size = min(self._READ_CHUNK, size - total) if size >= 0 else self._READ_CHUNK
            chunk = self._handle.readline(chunk_size)
            if not chunk:
                break
            parts.append(self._check(chunk))
            total += len(chunk)
            if chunk.endswith("\n") or (size >= 0 and total >= size):
                break
        return "".join(parts)

    def __iter__(self) -> _LimitedTextReader:
        return self

    def __next__(self) -> str:
        line = self._readline()
        if not line:
            raise StopIteration
        return line

    def readline(self, size: int = -1) -> str:
        return self._readline(size)

    def read(self, size: int = -1) -> str:
        if size < 0:
            size = max(1, self._limit - self._count + 1)
        return self._check(self._handle.read(size))

    def close(self) -> None:
        self._handle.close()


def _decompression_limit(path: Path) -> int | None:
    """A generous cap for compressed inputs, proportional to their disk size.

    Legitimate FASTA/FASTQ compression is usually <10x; 64x (with a small
    floor) leaves ample headroom while stopping a tiny archive from expanding
    to an unbounded stream. ``GSEEK_MAX_DECOMPRESSED_BYTES`` overrides the
    computed budget for unusually compressible, trusted inputs.
    """
    if not is_compressed(path):
        return None
    configured = os.environ.get("GSEEK_MAX_DECOMPRESSED_BYTES", "")
    if configured:
        with suppress(ValueError):
            return max(0, int(configured))
    try:
        compressed_size = path.stat().st_size
    except OSError:  # pragma: no cover - open_text will report the real error
        return None
    return max(16 * 1024 * 1024, compressed_size * 64)


@contextmanager
def _stream_guard(path: Path) -> Iterator[None]:
    """Translate mid-stream decompression/decoding failures into ParseError.

    Truncated gzip/xz files raise bare ``EOFError``/``LZMAError`` deep inside
    iteration; they must surface as typed errors carrying the path.
    """
    try:
        yield
    except (EOFError, zlib.error, lzma.LZMAError) as exc:
        raise ParseError(
            f"input stream is truncated or corrupt: {path}: {exc}",
            path=str(path),
        ) from exc
    except UnicodeDecodeError as exc:
        raise ParseError(
            f"input is not valid UTF-8 text: {path}: {exc}",
            path=str(path),
        ) from exc


@contextmanager
def open_text(
    path: Path, *, encoding: str = "utf-8", max_chars: int | None = None
) -> Iterator[IO[str]]:
    """Open a possibly compressed text file for reading.

    Compressed inputs get a generous decompressed-character budget by default
    (``max_chars`` overrides it) so a small archive cannot expand without
    bound. Uncompressed inputs have no artificial limit.
    """
    suffix = path.suffix.lower()
    limit = _decompression_limit(path) if max_chars is None else max_chars
    if suffix == ".gz":
        with gzip.open(path, "rt", encoding=encoding) as handle:
            yield (
                cast(IO[str], _LimitedTextReader(handle, limit, path))
                if limit is not None
                else handle
            )
    elif suffix == ".bz2":
        with bz2.open(path, "rt", encoding=encoding) as handle:
            yield (
                cast(IO[str], _LimitedTextReader(handle, limit, path))
                if limit is not None
                else handle
            )
    elif suffix == ".xz":
        with lzma.open(path, "rt", encoding=encoding) as handle:
            yield (
                cast(IO[str], _LimitedTextReader(handle, limit, path))
                if limit is not None
                else handle
            )
    else:
        with path.open("rt", encoding=encoding) as handle:
            yield handle
