"""Small parsing helpers shared by concrete adapters.

No adapter-specific policy lives here: just tab/tag splitting, CIGAR arithmetic,
and nucleotide helpers. These helpers are intentionally pure and
unit-testable without external tools.
"""

from __future__ import annotations

import math
import re
from collections.abc import Iterable, Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass
from typing import TYPE_CHECKING

from gseek.adapter import AlignRequest
from gseek.errors import InputError, ParseError, UnsupportedFeatureError
from gseek.model import AlignmentRecord
from gseek.types import JsonValue, Strand

if TYPE_CHECKING:
    from gseek.adapter import ParseContext

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_COMPLEMENT = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")


def iter_data_lines(
    stream: Iterable[str],
    *,
    skip_prefixes: tuple[str, ...] = ("#",),
    start_line: int = 1,
) -> Iterator[tuple[int, str]]:
    """Yield ``(line_number, stripped_line)`` for non-empty data lines.

    Line numbers accumulate across every file yielded by *stream*: adapters
    are single-result-file by contract, so per-file resets are not attempted.
    """
    if len(skip_prefixes) == 1:
        # Fast path: a direct startswith beats the any-generator (~5x) and
        # this iterator underpins every adapter's parse loop.
        prefix = skip_prefixes[0]
        for offset, raw in enumerate(stream):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith(prefix):
                continue
            yield start_line + offset, line
        return
    for offset, raw in enumerate(stream):
        line = raw.rstrip("\r\n")
        if not line.strip():
            continue
        if any(line.startswith(prefix) for prefix in skip_prefixes):
            continue
        yield start_line + offset, line


def split_tab(
    line: str,
    *,
    path: str | None = None,
    line_number: int | None = None,
    min_fields: int = 1,
) -> list[str]:
    """Split a tab-delimited line and enforce a minimum field count."""
    fields = line.split("\t")
    if len(fields) < min_fields:
        raise ParseError(
            f"expected at least {min_fields} tab-delimited fields, got {len(fields)}",
            path=path,
            line_number=line_number,
            raw_line=line,
        )
    return fields


def parse_tag_fields(fields: Iterable[str]) -> dict[str, str]:
    """Parse ``KEY:TYPE:VALUE`` tags (PAF/SAM) into a plain mapping.

    The type character is dropped; the value is preserved verbatim. Malformed
    tags without at least two colons are skipped rather than failing the whole
    record, matching the tolerant behaviour of the consumers.
    """
    tags: dict[str, str] = {}
    for raw in fields:
        key, separator, rest = raw.partition(":")
        if not separator:
            continue
        _type, separator, value = rest.partition(":")
        if not separator:
            continue
        tags[key] = value
    return tags


def parse_sam_tags(fields: Iterable[str]) -> dict[str, str]:
    """Parse SAM optional fields (``NM:i:3`` → ``{"NM": "3"}``)."""
    return parse_tag_fields(fields)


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


def parse_sam_alignments(
    ctx: ParseContext,
    stream: Iterable[str] | None,
    *,
    secondary_mode: str,
    carried_tags: tuple[str, ...] = SAM_CARRIED_TAGS,
) -> Iterator[AlignmentRecord]:
    """Yield one ``AlignmentRecord`` per mapped SAM row.

    FLAG handling, CIGAR statistics, hard/soft-clip coordinate offsets on both
    strands, ``NM``-based identity and ``@SQ`` header lengths are the same for
    every SAM backend; ``secondary_mode="no"`` drops secondary rows before the
    expensive CIGAR/tag work, and ``carried_tags`` selects the optional tags
    copied onto ``record.tags``.
    """
    if not isinstance(ctx.request, AlignRequest):  # pragma: no cover
        raise ParseError("alignment parser received a non-alignment request")
    target_filter = ctx.request.target_filter
    target_lengths: dict[str, int] = {}
    path = str(ctx.plan.result_files[0]) if ctx.plan.result_files else None

    for line_number, line in sam_lines(ctx, stream):
        if line.startswith("@"):
            record_sq_header(line, target_lengths)
            continue
        fields = line.split("\t")
        if len(fields) < 11:
            raise ParseError(
                f"expected >= 11 SAM fields, got {len(fields)}",
                line_number=line_number,
                raw_line=line,
            )
        try:
            flag = int(fields[1])
        except ValueError as exc:
            raise ParseError(
                f"invalid SAM FLAG: {exc}",
                line_number=line_number,
                raw_line=line,
            ) from exc
        if flag & 0x4:
            continue
        target_id = fields[2]
        if target_id == "*":
            continue
        # Filter before the expensive CIGAR/tags work: secondary rows and
        # filtered targets would be discarded right after parsing anyway.
        if secondary_mode == "no" and (flag & 0x100):
            continue
        if target_filter is not None and target_id not in target_filter:
            continue
        try:
            pos = int(fields[3])
            mapq = int(fields[4])
        except ValueError as exc:
            raise ParseError(
                f"invalid SAM POS/MAPQ: {exc}",
                line_number=line_number,
                raw_line=line,
            ) from exc
        cigar = fields[5]
        if cigar == "*":
            raise ParseError(
                "mapped SAM row has no CIGAR",
                line_number=line_number,
                raw_line=line,
            )
        try:
            stats = parse_cigar(cigar)
        except ParseError as exc:
            raise ParseError(
                f"invalid SAM CIGAR: {exc}",
                line_number=line_number,
                raw_line=line,
            ) from exc

        seq = fields[9]
        hard_clipped = stats.leading_hard_clip + stats.trailing_hard_clip
        query_length = len(seq) + hard_clipped if seq != "*" else None
        tags = parse_sam_tags(fields[11:])
        is_primary = not bool(flag & 0x100)
        is_supplementary = bool(flag & 0x800)

        strand = Strand.MINUS if flag & 0x10 else Strand.PLUS
        query_start: int | None = None
        query_end: int | None = None
        if query_length is not None:
            # Hard clips drop bases from SEQ: coordinates must be offset
            # back into the original read's coordinate system.
            if strand is Strand.MINUS:
                query_start = stats.trailing_hard_clip + stats.trailing_soft_clip
                query_end = query_length - (stats.leading_soft_clip + stats.leading_hard_clip)
            else:
                query_start = stats.leading_hard_clip + stats.leading_soft_clip
                query_end = query_length - (stats.trailing_soft_clip + stats.trailing_hard_clip)
            query_start = max(0, min(query_start, query_length))
            query_end = max(query_start, min(query_end, query_length))

        target_start = pos - 1 if pos > 0 else None
        target_end = target_start + stats.reference_consumed if target_start is not None else None
        identity = identity_from_nm(stats.aligned_columns, tags.get("NM"))
        score = float_or_none(tags.get("AS"))
        record_tags = {"identity_method": "sam_nm"}
        for key in carried_tags:
            if key in tags:
                record_tags[key] = tags[key]
        with alignment_record_context(path=path, line_number=line_number, raw_line=line):
            yield AlignmentRecord(
                query_id=fields[0],
                target_id=target_id,
                query_length=query_length,
                target_length=target_lengths.get(target_id),
                query_start=query_start,
                query_end=query_end,
                target_start=target_start,
                target_end=target_end,
                strand=strand,
                identity=identity,
                aligned_length=stats.aligned_columns,
                matches=stats.matches or None,
                gap_count=stats.gap_count,
                gap_openings=stats.gap_openings,
                mapq=mapq,
                score=score,
                is_primary=is_primary,
                is_supplementary=is_supplementary,
                tags=record_tags,
            )


__all__ = [
    "SAM_CARRIED_TAGS",
    "CigarStats",
    "NumericParam",
    "alignment_record_context",
    "blast_strand",
    "check_numeric_params",
    "check_pattern_param",
    "finite_float",
    "float_or_none",
    "identity_from_nm",
    "iter_data_lines",
    "parse_cigar",
    "parse_sam_alignments",
    "parse_sam_tags",
    "parse_tag_fields",
    "record_sq_header",
    "result_lines",
    "sam_lines",
    "split_tab",
]


def result_lines(
    ctx: ParseContext,
    stream: Iterable[str] | None,
) -> Iterator[str]:
    """Yield tool output lines from *stream* when streaming, else result files."""
    if stream is not None:
        yield from stream
        return
    for path in ctx.plan.result_files:
        with path.open(encoding="utf-8", errors="replace") as handle:
            yield from handle


def finite_float(value: str) -> float:
    """Parse a float and reject non-finite values (``inf``/``nan``).

    Raising ``ValueError`` keeps the callers' existing
    ``except (TypeError, ValueError)`` mapping to a contextful
    :class:`~gseek.errors.ParseError` instead of an unlocalized model error.
    """
    parsed = float(value)
    if not math.isfinite(parsed):
        raise ValueError(f"non-finite value: {value!r}")
    return parsed


def float_or_none(value: str | None) -> float | None:
    """Parse an optional tool-provided float; absent/unparseable becomes None.

    Non-finite values (``nan``/``inf``) also become ``None``: the normalized
    record model rejects them, and a pathological tool field must not crash an
    otherwise complete parse.
    """
    if value is None:
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    return parsed if math.isfinite(parsed) else None


@dataclass(frozen=True, slots=True)
class NumericParam:
    """Type/range contract for one numeric adapter parameter.

    Values are passed to tools as their own argv element; requiring a real
    ``int``/``float`` keeps option-like strings (``"--flag"``) off the
    command line, where some tools would parse them as extra options.
    """

    integer: bool = False
    minimum: float | None = None
    maximum: float | None = None
    exclusive_minimum: bool = False
    nullable: bool = False

    def describe(self) -> str:
        kind = "an integer" if self.integer else "a finite number"
        bounds: list[str] = []
        if self.minimum is not None:
            bounds.append(f"{'>' if self.exclusive_minimum else '>='} {self.minimum:g}")
        if self.maximum is not None:
            bounds.append(f"<= {self.maximum:g}")
        return f"{kind} {' and '.join(bounds)}".rstrip()

    def accepts(self, value: JsonValue) -> bool:
        if isinstance(value, bool):
            return False
        if self.integer:
            if not isinstance(value, int):
                return False
        elif not isinstance(value, (int, float)) or not math.isfinite(value):
            return False
        number = float(value)
        if self.minimum is not None and (
            number < self.minimum or (self.exclusive_minimum and number == self.minimum)
        ):
            return False
        return self.maximum is None or number <= self.maximum


def check_numeric_params(
    params: Mapping[str, JsonValue],
    specs: Mapping[str, NumericParam],
    *,
    backend: str,
) -> None:
    """Raise :class:`UnsupportedFeatureError` for a present param that breaks its spec."""
    for name, spec in specs.items():
        if name not in params:
            continue
        value = params[name]
        if value is None and spec.nullable:
            continue
        if not spec.accepts(value):
            raise UnsupportedFeatureError(
                f"{backend} {name} must be {spec.describe()}, got {value!r}",
                context={"backend": backend, name: repr(value)},
            )


def check_pattern_param(
    params: Mapping[str, JsonValue],
    name: str,
    pattern: re.Pattern[str],
    *,
    backend: str,
    expected: str,
) -> None:
    """Raise :class:`UnsupportedFeatureError` unless a present string param fully matches."""
    if name not in params or params[name] is None:
        return
    value = params[name]
    if not isinstance(value, str) or pattern.fullmatch(value) is None:
        raise UnsupportedFeatureError(
            f"{backend} {name} must be {expected}, got {value!r}",
            context={"backend": backend, name: repr(value)},
        )
