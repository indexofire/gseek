"""Dependency-free FASTA/FASTQ I/O and deterministic target materialization."""

from __future__ import annotations

from .base import (
    SequenceRecord,
    is_compressed,
    open_text,
    strip_compression_suffix,
)
from .fasta import (
    count_records,
    detect_input_kind,
    expand_fasta_paths,
    iter_fasta,
    iter_fastq,
    read_fasta,
)
from .writers import (
    atomic_write_bytes,
    atomic_write_text,
    merge_fasta,
)

__all__ = [
    "SequenceRecord",
    "atomic_write_bytes",
    "atomic_write_text",
    "count_records",
    "detect_input_kind",
    "expand_fasta_paths",
    "is_compressed",
    "iter_fasta",
    "iter_fastq",
    "merge_fasta",
    "open_text",
    "read_fasta",
    "strip_compression_suffix",
]
