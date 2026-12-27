"""Shared SAM/CIGAR parsing helpers for SAM-emitting backends."""

from __future__ import annotations

import re
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from typing import TYPE_CHECKING

from gseek.errors import InputError, ParseError
from gseek.types import Strand

if TYPE_CHECKING:
    from gseek.adapter import ParseContext

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


@dataclass(frozen=True, slots=True)
class CigarStats:
    """Consumption and gap counts derived from a SAM CIGAR string."""

    query_consumed: int
    reference_consumed: int
    aligned_columns: int
    insertions: int
    deletions: int
    soft_clips: int
    hard_clips: int
    matches: int
    mismatches: int
    gap_runs: int = 0
    leading_soft_clip: int = 0
    trailing_soft_clip: int = 0
    leading_hard_clip: int = 0
    trailing_hard_clip: int = 0

    @property
    def gap_count(self) -> int:
        return self.insertions + self.deletions

    @property
    def gap_openings(self) -> int:
        """Number of indel runs (each contiguous I/D run counts once)."""
        return self.gap_runs


def parse_cigar(cigar: str) -> CigarStats:
    """Parse a SAM CIGAR string into consumption/gap statistics.

    ``M``, ``=`` and ``X`` consume both query and reference; ``I``/``S``
    consume query; ``D``/``N`` consume reference; ``H``/``P`` consume neither.

    Single pass: leading/trailing clips are detected with a pending-suffix
    accumulator (reset by every non-clip operation), so no per-op list is
    materialized — this runs for every SAM/PAF row.
    """
    if not cigar or cigar == "*":
        return CigarStats(0, 0, 0, 0, 0, 0, 0, 0, 0)
    query_consumed = 0
    reference_consumed = 0
    aligned_columns = 0
    insertions = 0
    deletions = 0
    soft_clips = 0
    hard_clips = 0
    matches = 0
    mismatches = 0
    gap_runs = 0
    leading_soft = 0
    leading_hard = 0
    in_leading = True
    tail_soft = 0
    tail_hard = 0
    position = 0
    for match in _CIGAR_RE.finditer(cigar):
        if match.start() != position:
            raise ParseError(f"invalid CIGAR string: {cigar!r}")
        position = match.end()
        length = int(match.group(1))
        operation = match.group(2)
        if operation == "M":
            query_consumed += length
            reference_consumed += length
            aligned_columns += length
            in_leading = False
            tail_soft = tail_hard = 0
        elif operation == "=":
            query_consumed += length
            reference_consumed += length
            aligned_columns += length
            matches += length
            in_leading = False
            tail_soft = tail_hard = 0
        elif operation == "X":
            query_consumed += length
            reference_consumed += length
            aligned_columns += length
            mismatches += length
            in_leading = False
            tail_soft = tail_hard = 0
        elif operation == "I":
            query_consumed += length
            insertions += length
            gap_runs += 1
            in_leading = False
            tail_soft = tail_hard = 0
        elif operation == "D":
            reference_consumed += length
            deletions += length
            gap_runs += 1
            in_leading = False
            tail_soft = tail_hard = 0
        elif operation == "N":
            reference_consumed += length
            in_leading = False
            tail_soft = tail_hard = 0
        elif operation == "S":
            query_consumed += length
            soft_clips += length
            if in_leading:
                leading_soft += length
            tail_soft += length
        elif operation == "H":
            hard_clips += length
            if in_leading:
                leading_hard += length
            tail_hard += length
        elif operation == "P":
            in_leading = False
            tail_soft = tail_hard = 0
        else:  # pragma: no cover - regex restricts operations
            raise ParseError(f"unknown CIGAR operation {operation!r} in {cigar!r}")
    if position != len(cigar):
        raise ParseError(f"invalid CIGAR string: {cigar!r}")
    return CigarStats(
        query_consumed=query_consumed,
        reference_consumed=reference_consumed,
        aligned_columns=aligned_columns,
        insertions=insertions,
        deletions=deletions,
        soft_clips=soft_clips,
        hard_clips=hard_clips,
        matches=matches,
        mismatches=mismatches,
        gap_runs=gap_runs,
        leading_soft_clip=leading_soft,
        trailing_soft_clip=tail_soft,
        leading_hard_clip=leading_hard,
        trailing_hard_clip=tail_hard,
    )


# ---------------------------------------------------------------------------
# SAM: every SAM-emitting backend (bwa, bowtie2) shares this record builder;
# the backends differ only in which optional tags they carry through.
# ---------------------------------------------------------------------------

SAM_CARRIED_TAGS: tuple[str, ...] = ("NM", "AS", "XS", "MD", "SA", "RG")


def identity_from_nm(aligned_columns: int, nm_raw: str | None) -> float | None:
    if aligned_columns <= 0 or nm_raw is None:
        return None
    try:
        edits = int(nm_raw)
    except ValueError:
        return None
    matches = max(0, aligned_columns - edits)
    return 100.0 * matches / aligned_columns


def record_sq_header(line: str, target_lengths: dict[str, int]) -> None:
    if not line.startswith("@SQ\t"):
        return
    fields = line.split("\t")
    name = next((field[3:] for field in fields if field.startswith("SN:")), None)
    length_raw = next((field[3:] for field in fields if field.startswith("LN:")), None)
    if name is None or length_raw is None:
        return
    try:
        target_lengths[name] = int(length_raw)
    except ValueError:
        return


def sam_lines(
    ctx: ParseContext,
    stream: Iterable[str] | None,
) -> Iterator[tuple[int, str]]:
    if stream is not None:
        for line_number, raw in enumerate(stream, start=1):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            yield line_number, line
        return
    for path in ctx.plan.result_files:
        with path.open(encoding="utf-8", errors="replace") as handle:
            for line_number, raw in enumerate(handle, start=1):
                line = raw.rstrip("\r\n")
                if not line.strip():
                    continue
                yield line_number, line


@contextmanager
def alignment_record_context(
    *, path: str | None, line_number: int | None, raw_line: str
) -> Iterator[None]:
    """Turn model validation errors for one parsed alignment row into ParseError.

    Adapters build normalized records from untrusted tool output; an
    out-of-range coordinate would otherwise surface as a bare ``InputError``
    with no path/line, unlike every other parse failure.
    """
    try:
        yield
    except InputError as exc:
        raise ParseError(
            f"invalid alignment record: {exc}",
            path=path,
            line_number=line_number,
            raw_line=raw_line,
        ) from exc


def blast_strand(task: str, *, qstart: int, qend: int, sstart: int, send: int) -> Strand:
    """Strand of a BLAST-family tabular row, by task.

    ``blastn``, ``tblastn`` and ``tblastx`` report the nucleotide subject's
    coordinates descending on the minus strand. ``blastx`` aligns a
    nucleotide query against protein subjects, whose coordinates never
    descend, so the query's frame (``qstart > qend``) is the only strand
    signal there. ``blastp`` is protein against protein: no strand.
    """
    if task in {"blastx", "blastx-fast"}:
        return Strand.MINUS if qstart > qend else Strand.PLUS
    if task == "blastp":
        return Strand.PLUS
    return Strand.MINUS if sstart > send else Strand.PLUS
