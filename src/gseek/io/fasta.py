"""FASTA/FASTQ readers and target path expansion."""

from __future__ import annotations

import lzma
import zlib
from collections.abc import Iterable, Iterator
from pathlib import Path

from gseek.errors import InputError, ParseError
from gseek.types import InputKind

from .base import (
    _FASTA_SUFFIXES,
    _FASTQ_SUFFIXES,
    SequenceRecord,
    _stream_guard,
    open_text,
    strip_compression_suffix,
)


def detect_input_kind(path: Path, *, probe_content: bool = True) -> InputKind:
    """Detect FASTA/FASTQ by suffix, falling back to the first content byte.

    Raises :class:`InputError` when the file is missing, empty, or neither
    format.
    """
    if not path.is_file():
        raise InputError(f"input file not found or unreadable: {path}", context={"path": str(path)})

    base = strip_compression_suffix(path)
    suffix = base.suffix.lower()
    if suffix in _FASTA_SUFFIXES:
        return InputKind.FASTA
    if suffix in _FASTQ_SUFFIXES:
        return InputKind.FASTQ
    if not probe_content:
        raise InputError(
            f"cannot determine sequence format from suffix: {path}",
            hint="use .fa/.fasta/.fna for FASTA or .fq/.fastq for FASTQ",
            context={"path": str(path)},
        )

    try:
        with open_text(path) as handle:
            for line in handle:
                stripped = line.strip()
                if not stripped:
                    continue
                if stripped.startswith(">"):
                    return InputKind.FASTA
                if stripped.startswith("@"):
                    return InputKind.FASTQ
                break
    except (OSError, UnicodeDecodeError) as exc:
        raise InputError(
            f"cannot read input file {path}: {exc}", context={"path": str(path)}
        ) from exc
    except (EOFError, zlib.error, lzma.LZMAError) as exc:
        raise ParseError(
            f"input stream is truncated or corrupt: {path}: {exc}", path=str(path)
        ) from exc

    raise InputError(
        f"cannot determine sequence format (expected '>' or '@'): {path}",
        context={"path": str(path)},
    )


def iter_fasta(path: Path) -> Iterator[SequenceRecord]:
    """Yield FASTA records, preserving sequence case and order."""
    current_id: str | None = None
    current_description = ""
    chunks: list[str] = []

    with _stream_guard(path), open_text(path) as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith(">"):
                if current_id is not None:
                    yield SequenceRecord(current_id, "".join(chunks), current_description)
                header = line[1:].strip()
                if not header:
                    raise ParseError(
                        f"empty FASTA header in {path}",
                        path=str(path),
                        line_number=line_number,
                    )
                parts = header.split(maxsplit=1)
                current_id = parts[0]
                current_description = parts[1].strip() if len(parts) > 1 else ""
                chunks = []
                continue
            if current_id is None:
                raise ParseError(
                    f"FASTA sequence before first header in {path}",
                    path=str(path),
                    line_number=line_number,
                    raw_line=line,
                )
            chunks.append(line.strip())

    if current_id is not None:
        yield SequenceRecord(current_id, "".join(chunks), current_description)


def read_fasta(path: Path) -> tuple[SequenceRecord, ...]:
    """Materialize all FASTA records from *path*."""
    return tuple(iter_fasta(path))


def iter_fastq(path: Path) -> Iterator[SequenceRecord]:
    """Yield four-line FASTQ records.

    Multi-line FASTQ is intentionally not supported: every supported aligner
    consumes standard four-line records, and strict parsing catches corrupt
    files early. Gzip/bzip2/xz inputs are transparently decompressed.
    """
    with _stream_guard(path), open_text(path) as handle:
        line_number = 0
        while True:
            header = handle.readline()
            if not header:
                return
            line_number += 1
            header = header.rstrip("\r\n")
            if not header:
                continue
            if not header.startswith("@"):
                raise ParseError(
                    f"FASTQ record does not start with '@' in {path}",
                    path=str(path),
                    line_number=line_number,
                    raw_line=header,
                )
            sequence_line = handle.readline()
            plus_line = handle.readline()
            quality_line = handle.readline()
            line_number += 3
            if not sequence_line or not plus_line or not quality_line:
                raise ParseError(
                    f"truncated FASTQ record in {path}",
                    path=str(path),
                    line_number=line_number,
                )
            sequence = sequence_line.rstrip("\r\n")
            plus = plus_line.rstrip("\r\n")
            quality = quality_line.rstrip("\r\n")
            if not plus.startswith("+"):
                raise ParseError(
                    f"FASTQ plus line missing in {path}",
                    path=str(path),
                    line_number=line_number - 1,
                    raw_line=plus,
                )
            if len(sequence) != len(quality):
                raise ParseError(
                    f"FASTQ sequence/quality length mismatch in {path} "
                    f"({len(sequence)} != {len(quality)})",
                    path=str(path),
                    line_number=line_number,
                )
            header_body = header[1:].strip()
            if not header_body:
                raise ParseError(
                    f"empty FASTQ header in {path}",
                    path=str(path),
                    line_number=line_number - 3,
                )
            parts = header_body.split(maxsplit=1)
            yield SequenceRecord(
                sequence_id=parts[0],
                sequence=sequence,
                description=parts[1].strip() if len(parts) > 1 else "",
            )


def count_records(path: Path, kind: InputKind | None = None) -> int:
    """Count FASTA headers or validate/count FASTQ records.

    FASTQ counting parses four-line records, so truncated or malformed input
    fails early with :class:`ParseError` instead of producing a misleading
    manifest record count.
    """
    kind = kind or detect_input_kind(path)
    if kind is InputKind.FASTA:
        count = 0
        with _stream_guard(path), open_text(path) as handle:
            for line in handle:
                if line.startswith(">"):
                    count += 1
        return count
    return sum(1 for _ in iter_fastq(path))


def expand_fasta_paths(paths: Iterable[Path], *, sort: bool = True) -> tuple[Path, ...]:
    """Expand files/directories into a deterministic FASTA file list.

    ``sort=False`` keeps the caller's order (directory contents are still
    sorted: directory iteration order is arbitrary).
    """
    expanded: list[Path] = []
    for path in paths:
        if path.is_dir():
            candidates = sorted(
                child
                for child in path.iterdir()
                if not child.is_symlink()
                and child.is_file()
                and strip_compression_suffix(child).suffix.lower() in _FASTA_SUFFIXES
            )
            if not candidates:
                raise InputError(
                    f"no FASTA files found in directory: {path}", context={"path": str(path)}
                )
            expanded.extend(candidates)
        elif path.is_file():
            expanded.append(path)
        else:
            raise InputError(f"input path not found: {path}", context={"path": str(path)})
    if not expanded:
        raise InputError("no target FASTA files supplied")
    if not sort:
        return tuple(expanded)
    return tuple(sorted(expanded, key=lambda item: str(item.resolve())))
