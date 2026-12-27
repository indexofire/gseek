"""Shared SAM alignment record parser."""

from __future__ import annotations

from collections.abc import Iterable, Iterator

from gseek.adapter import AlignRequest, ParseContext
from gseek.errors import ParseError
from gseek.model import AlignmentRecord
from gseek.types import Strand

from .base_helpers import float_or_none, parse_sam_tags
from .sam_common import (
    SAM_CARRIED_TAGS,
    alignment_record_context,
    identity_from_nm,
    parse_cigar,
    record_sq_header,
    sam_lines,
)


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
