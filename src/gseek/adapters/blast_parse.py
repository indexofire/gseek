"""BLAST tabular output parser."""

from __future__ import annotations

from collections.abc import Iterable, Iterator

from gseek.adapter import AlignRequest, ParseContext
from gseek.errors import ParseError
from gseek.model import AlignmentRecord

from .base_helpers import finite_float, iter_data_lines, result_lines
from .blast_params import _OUTFMT_FIELDS, _task_from
from .sam_common import alignment_record_context, blast_strand


def parse_align(ctx: ParseContext, stream: Iterable[str] | None) -> Iterator[AlignmentRecord]:
    if not isinstance(ctx.request, AlignRequest):  # pragma: no cover
        raise ParseError("alignment parser received a non-alignment request")
    target_filter = ctx.request.target_filter

    task = _task_from(ctx.request.params)
    lines = result_lines(ctx, stream)
    path = str(ctx.plan.result_files[0]) if ctx.plan.result_files else None
    for line_number, line in iter_data_lines(lines, skip_prefixes=("#",)):
        fields = line.split("\t")
        if len(fields) < len(_OUTFMT_FIELDS) - 1:
            raise ParseError(
                f"expected >= {len(_OUTFMT_FIELDS) - 1} BLAST fields, got {len(fields)}",
                path=path,
                line_number=line_number,
                raw_line=line,
            )
        try:
            qseqid = fields[0]
            sseqid = fields[1]
            pident = finite_float(fields[2])
            length = int(fields[3])
            mismatch = int(fields[4])
            gapopen = int(fields[5])
            gaps = int(fields[6])
            qstart = int(fields[7])
            qend = int(fields[8])
            sstart = int(fields[9])
            send = int(fields[10])
            evalue = finite_float(fields[11])
            bitscore = finite_float(fields[12])
            qlen = int(fields[13])
            slen = int(fields[14])
            # The parser knows whether sseq was requested (the plan built
            # the outfmt from the same flag); trusting the column count
            # instead would let unescaped tabs in stitle leak title text
            # into target_aligned.
            if bool(ctx.request.params.get("sseq")):
                stitle = "\t".join(fields[15:-1]).strip() or None
                sseq = fields[-1].strip() or None
            else:
                stitle = "\t".join(fields[15:]).strip() or None
                sseq = None
        except (TypeError, ValueError) as exc:
            raise ParseError(
                f"invalid BLAST numeric field: {exc}",
                path=path,
                line_number=line_number,
                raw_line=line,
            ) from exc

        if target_filter is not None and sseqid not in target_filter:
            continue

        strand = blast_strand(task, qstart=qstart, qend=qend, sstart=sstart, send=send)
        with alignment_record_context(path=path, line_number=line_number, raw_line=line):
            yield AlignmentRecord(
                query_id=qseqid,
                target_id=sseqid,
                query_length=qlen,
                target_length=slen,
                query_start=min(qstart, qend) - 1,
                query_end=max(qstart, qend),
                target_start=min(sstart, send) - 1,
                target_end=max(sstart, send),
                strand=strand,
                identity=pident,
                aligned_length=length,
                matches=max(0, length - mismatch - gaps),
                mismatches=mismatch,
                gap_count=gaps,
                gap_openings=gapopen,
                evalue=evalue,
                bit_score=bitscore,
                target_description=stitle,
                target_aligned=sseq,
                tags={"identity_method": "blast_pident"},
            )
