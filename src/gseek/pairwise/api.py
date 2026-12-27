"""Public pairwise alignment API and result model."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from gseek.errors import UsageError
from gseek.io import iter_fasta
from gseek.model import AlignmentRecord
from gseek.version import __version__

from .core import (
    _MAX_DP_CELLS,
    _MAX_SITES,
    DEFAULT_GAP,
    DEFAULT_MATCH,
    DEFAULT_MISMATCH,
    MODES,
    PAIRWISE_SCHEMA,
    _cigar,
    _dp_traceback,
    _myers_scores,
    _normalise,
    _record,
    _smith_waterman,
)


@dataclass(frozen=True, slots=True)
class PairwiseResult:
    """One pairwise comparison (``gseek.pairwise/1``).

    ``distance`` is the smallest edit distance among the reported alignments
    (``global``/``infix``); ``score`` is the Smith-Waterman score (``local``).
    Either is ``None`` when nothing aligned or the mode does not produce it.
    """

    query_id: str
    target_id: str
    mode: str
    query_length: int
    target_length: int
    alignments: tuple[AlignmentRecord, ...]
    distance: int | None = None
    score: int | None = None
    params: dict[str, int] = field(default_factory=dict)
    schema: str = PAIRWISE_SCHEMA

    def to_document(self) -> dict[str, Any]:
        """The ``gseek.pairwise/1`` document (JSON-ready, schema first)."""
        return {
            "schema": self.schema,
            "tool": {"name": "gseek", "version": __version__},
            "mode": self.mode,
            "params": dict(self.params),
            "query": {"id": self.query_id, "length": self.query_length},
            "target": {"id": self.target_id, "length": self.target_length},
            "distance": self.distance,
            "score": self.score,
            "alignments": [
                {
                    "query_start": record.query_start,
                    "query_end": record.query_end,
                    "target_start": record.target_start,
                    "target_end": record.target_end,
                    "identity": record.identity,
                    "cigar": record.tags["cigar"],
                    "edit_distance": (
                        int(record.tags["edit_distance"])
                        if "edit_distance" in record.tags
                        else None
                    ),
                    "score": int(record.tags["score"]) if "score" in record.tags else None,
                }
                for record in self.alignments
            ],
        }


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------


def _validate_mode(mode: str) -> str:
    if mode not in MODES:
        raise UsageError(
            f"unknown pairwise mode {mode!r}; expected one of {', '.join(MODES)}",
            context={"mode": mode},
        )
    return mode


def _validate_scores(match: int, mismatch: int, gap: int) -> None:
    if match <= 0:
        raise UsageError("local match score must be positive", context={"match": str(match)})
    if mismatch > 0 or mismatch >= match:
        raise UsageError(
            "local mismatch score must be <= 0 and below the match score",
            context={"mismatch": str(mismatch)},
        )
    if gap >= 0:
        raise UsageError("local gap score must be negative", context={"gap": str(gap)})


def _global(
    query: bytes, target: bytes, max_edits: int | None
) -> list[tuple[int, int, int, list[tuple[str, int]], str, str]]:
    m = len(query)
    if not target:
        # Nothing to anchor to: every query base is an insertion.
        if max_edits is not None and m > max_edits:
            return []
        return [(m, 0, 0, [("I", m)], query.decode(), "-" * m)]
    distance = list(_myers_scores(query, target, free_leading=False))[-1]
    if max_edits is not None and distance > max_edits:
        return []
    if len(query) * len(target) > _MAX_DP_CELLS and (2 * distance + 1) * len(query) > _MAX_DP_CELLS:
        raise UsageError(
            f"global alignment matrix is too large ({len(query):,} x {len(target):,} with "
            f"distance {distance}); window the sequences first",
            context={"query_length": str(len(query)), "target_length": str(len(target))},
        )
    path = _dp_traceback(query, target, free_leading=False, free_trailing=False, band=distance)
    if path is None:
        return []
    found, start, end, ops, query_aligned, target_aligned = path
    return [(found, start, end, ops, query_aligned, target_aligned)]


def _infix(
    query: bytes, target: bytes, max_edits: int | None
) -> list[tuple[int, int, int, list[tuple[str, int]], str, str]]:
    m = len(query)
    scores = list(_myers_scores(query, target, free_leading=True))
    limit = min(scores) if max_edits is None else max_edits
    ends = [index + 1 for index, score in enumerate(scores) if score <= limit]
    if not ends:
        return []
    if len(ends) > _MAX_SITES:
        ends.sort(key=lambda end: (scores[end - 1], end))
        ends = ends[:_MAX_SITES]
    hits: list[tuple[int, int, int, int, list[tuple[str, int]], str, str]] = []
    for end in ends:
        window_start = max(0, end - (m + limit))
        path = _dp_traceback(
            query,
            target[window_start:end],
            free_leading=True,
            free_trailing=True,
            band=None,
        )
        if path is None:
            continue
        found, start, stop, ops, query_aligned, target_aligned = path
        hits.append(
            (
                found,
                window_start + start,
                window_start + stop,
                0,
                ops,
                query_aligned,
                target_aligned,
            )
        )
    # Lowest edits first, then drop every hit overlapping an accepted one.
    hits.sort(key=lambda hit: (hit[0], hit[1], hit[2]))
    kept: list[tuple[int, int, int, int, list[tuple[str, int]], str, str]] = []
    for hit in hits:
        if any(hit[1] < other[2] and other[1] < hit[2] for other in kept):
            continue
        kept.append(hit)
    kept.sort(key=lambda hit: (hit[1], hit[2]))
    return [(found, start, stop, ops, qa, ta) for found, start, stop, _, ops, qa, ta in kept]


def pairwise_align(
    query: str,
    target: str,
    *,
    mode: str = "infix",
    max_edits: int | None = None,
    query_id: str = "query",
    target_id: str = "target",
    match: int = DEFAULT_MATCH,
    mismatch: int = DEFAULT_MISMATCH,
    gap: int = DEFAULT_GAP,
) -> PairwiseResult:
    """Align two sequences and describe every alignment as an ``AlignmentRecord``.

    ``mode`` is ``global`` (end to end), ``infix`` (query inside target; every
    non-overlapping site within ``max_edits``, or within the best distance when
    ``max_edits`` is None) or ``local`` (Smith-Waterman with ``match`` /
    ``mismatch`` / ``gap``). Sequences are compared literally after
    upper-casing. Records carry ``cigar`` and ``edit_distance`` (or ``score``)
    tags plus the gapped ``query_aligned`` / ``target_aligned`` strings.
    """
    mode = _validate_mode(mode)
    if max_edits is not None and max_edits < 0:
        raise UsageError(f"max_edits must not be negative: {max_edits}")
    left, right = _normalise(query), _normalise(target)
    if not left:
        raise UsageError("query sequence is empty")
    if not right:
        raise UsageError("target sequence is empty")
    if mode == "local":
        _validate_scores(match, mismatch, gap)

    params: dict[str, int] = {"max_edits": -1 if max_edits is None else max_edits}
    records: list[AlignmentRecord] = []
    distance: int | None = None
    score: int | None = 0 if mode == "local" else None
    if mode == "local":
        params.update(match=match, mismatch=mismatch, gap=gap)
        found = _smith_waterman(left, right, match=match, mismatch=mismatch, gap=gap)
        if found is not None:
            score, query_start, query_end, target_start, target_end, ops, qa, ta = found
            records.append(
                _record(
                    query_id=query_id,
                    target_id=target_id,
                    query_length=len(left),
                    target_length=len(right),
                    target_start=target_start,
                    target_end=target_end,
                    query_start=query_start,
                    query_end=query_end,
                    ops=ops,
                    query_aligned=qa,
                    target_aligned=ta,
                    tags={
                        "identity_method": "pairwise_sw",
                        "mode": mode,
                        "cigar": _cigar(ops),
                        "score": str(score),
                    },
                )
            )
    else:
        method = "pairwise_edit"
        paths = (
            _global(left, right, max_edits) if mode == "global" else _infix(left, right, max_edits)
        )
        if paths:
            distance = min(found for found, *_ in paths)
        for found, target_start, target_end, ops, qa, ta in paths:
            records.append(
                _record(
                    query_id=query_id,
                    target_id=target_id,
                    query_length=len(left),
                    target_length=len(right),
                    target_start=target_start,
                    target_end=target_end,
                    query_start=0,
                    query_end=len(left),
                    ops=ops,
                    query_aligned=qa,
                    target_aligned=ta,
                    tags={
                        "identity_method": method,
                        "mode": mode,
                        "cigar": _cigar(ops),
                        "edit_distance": str(found),
                    },
                )
            )
    return PairwiseResult(
        query_id=query_id,
        target_id=target_id,
        mode=mode,
        query_length=len(left),
        target_length=len(right),
        alignments=tuple(records),
        distance=distance,
        score=score,
        params=params,
    )


def pairwise_fasta(
    query: str | Path,
    target: Path,
    *,
    mode: str = "infix",
    max_edits: int | None = None,
    **scores: int,
) -> tuple[PairwiseResult, ...]:
    """Align one query (sequence or single-record FASTA) against every target record."""
    mode = _validate_mode(mode)
    query_id, query_sequence = _single_record(query, default_id="query")
    results: list[PairwiseResult] = []
    for record in iter_fasta(Path(target)):
        results.append(
            pairwise_align(
                query_sequence,
                record.sequence,
                mode=mode,
                max_edits=max_edits,
                query_id=query_id,
                target_id=record.sequence_id,
                **scores,
            )
        )
    return tuple(results)


def _single_record(source: str | Path, *, default_id: str) -> tuple[str, str]:
    if isinstance(source, str):
        return default_id, source
    records = list(iter_fasta(Path(source)))
    if len(records) != 1:
        raise UsageError(
            f"query FASTA must contain a single record, got {len(records)}: {source}",
            context={"file": str(source), "records": str(len(records))},
        )
    return records[0].sequence_id, records[0].sequence


def pairwise_backend() -> str:
    """Return the active pairwise engine (currently always ``"python"``)."""
    return "python"
