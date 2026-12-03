"""Pairwise sequence alignment (global / infix / local) with no external tool.

Like :mod:`gseek.ispcr`, this is arithmetic on sequences: it runs inline on
the standard library (gseek's zero-dependency rule), needs no tool, no index
and no subprocess, and an optional accelerator can take over transparently
(``pairwise_backend()``).

Why it lives in gseek: every other capability answers "where does this read
or primer hit that reference *roughly*". A pairwise aligner answers the
question that settles allele calls and primer sites — "are these two sequences
the same, and exactly where do they differ" — in gseek's own record vocabulary
(``AlignmentRecord`` with a CIGAR) instead of consumers shelling out to
edlib/water/needle.

Modes (Edlib's three, under clearer names)
------------------------------------------
``global`` (Needleman-Wunsch, unit-cost edits)
    Both sequences align end to end; end gaps count. The distance is the
    Levenshtein distance.
``infix`` (semi-global, Edlib ``SHW``)
    The query must align in full; gaps before and after it in the target are
    free. This is "where does this primer / allele sit in that contig", and
    every non-overlapping site within ``max_edits`` is reported.
``local`` (Smith-Waterman)
    The best-scoring substrings of both sequences, with ``match`` / ``mismatch``
    / ``gap`` scores and a linear gap penalty.

Algorithms
----------
Distances come from Myers' bit-vector algorithm (Python integers as the bit
vectors, so patterns of any length work). The CIGAR comes from a traceback DP:
banded to ``2 * distance + 1`` diagonals for ``global`` (an unrelated pair
costs ``O(n * d)``, not ``O(n * n)``), and run on the ``len(query) + edits``
window behind each infix hit. ``local`` needs the full matrix and is capped.

Coordinates follow gseek's contract (0-based half-open on the forward strand).
CIGAR uses SAM's conventions with the target as the reference: ``=`` match,
``X`` mismatch, ``I`` a base the query has and the target lacks, ``D`` a base
the target has and the query lacks. Gaps are left-aligned inside repeats (the
first optimal path prefers diagonals, so an indel in a homopolymer lands at
its leftmost position — the GA4GH normalisation convention). Characters
compare literally after upper-casing (no IUPAC expansion: an ``N`` never
matches).
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Final

from gseek.errors import UsageError
from gseek.io import iter_fasta
from gseek.model import AlignmentRecord
from gseek.types import Strand
from gseek.version import __version__

PAIRWISE_SCHEMA: Final = "gseek.pairwise/1"
MODES: Final = ("global", "infix", "local")
DEFAULT_MATCH: Final = 1
DEFAULT_MISMATCH: Final = -1
DEFAULT_GAP: Final = -2
#: Full-matrix DP cells the pure-Python engine will build before refusing.
_MAX_DP_CELLS: Final = 16_000_000
#: Infix candidate ends kept per target; a degenerate query in a large target
#: can light up every offset, and the traceback per end is not free.
_MAX_SITES: Final = 4096
#: Cached optional accelerator module; False once probed and unavailable.
_FAST_MODULE: Any = None

_INSERTION, _DELETION, _DIAGONAL = 1, 2, 3


# ---------------------------------------------------------------------------
# Myers' bit-vector edit distance
# ---------------------------------------------------------------------------


def _myers_scores(pattern: bytes, text: bytes, *, free_leading: bool) -> Iterator[int]:
    """Yield the edit distance after each consumed text byte.

    With ``free_leading`` the first DP row is zero, so each score is the best
    distance between the whole pattern and any text substring ending here
    (approximate matching). Otherwise the score is the Levenshtein distance
    between the pattern and the text prefix.
    """
    m = len(pattern)
    if m == 0:
        for column in range(1, len(text) + 1):
            yield 0 if free_leading else column
        return
    peq: dict[int, int] = {}
    for index, byte in enumerate(pattern):
        peq[byte] = peq.get(byte, 0) | (1 << index)
    mask = (1 << m) - 1
    high = 1 << (m - 1)
    pv, mv = mask, 0
    score = m
    for byte in text:
        eq = peq.get(byte, 0)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = (mv | ~(xh | pv)) & mask
        mh = pv & xh
        if ph & high:
            score += 1
        elif mh & high:
            score -= 1
        ph = ((ph << 1) | (0 if free_leading else 1)) & mask
        mh = (mh << 1) & mask
        pv = (mh | ~(xv | ph)) & mask
        mv = ph & xv
        yield score


def edit_distance(a: str, b: str) -> int:
    """Levenshtein distance between two sequences (case-insensitive)."""
    left, right = _normalise(a), _normalise(b)
    if not left:
        return len(right)
    if not right:
        return len(left)
    scores = _myers_scores(left, right, free_leading=False)
    return list(scores)[-1]


# ---------------------------------------------------------------------------
# Traceback DP -> CIGAR
# ---------------------------------------------------------------------------


def _dp_traceback(
    query: bytes,
    target: bytes,
    *,
    free_leading: bool,
    free_trailing: bool,
    band: int | None,
) -> tuple[int, int, int, list[tuple[str, int]], str, str] | None:
    """Align ``query`` to ``target`` and return the path, or None when impossible.

    Returns ``(distance, target_start, target_end, cigar_ops, query_aligned,
    target_aligned)``. ``band`` limits the diagonals to ``|i - j| <= band``;
    ``None`` uses the full matrix.
    """
    m, n = len(query), len(target)
    infinity = m + n + 1
    lows = [0 if band is None else max(0, i - band) for i in range(m + 1)]
    highs = [n if band is None else min(n, i + band) for i in range(m + 1)]
    if lows[m] > n or highs[0] < 0:
        return None
    previous = [infinity] * (n + 1)
    if free_leading:
        for column in range(0, highs[0] + 1):
            previous[column] = 0
    else:
        for column in range(0, highs[0] + 1):
            previous[column] = column
    directions: list[bytearray] = [bytearray(highs[0] + 1)]
    for i in range(1, m + 1):
        low, high = lows[i], highs[i]
        current = [infinity] * (n + 1)
        row = bytearray(high - low + 1)
        base = query[i - 1]
        for j in range(low, high + 1):
            best, choice = infinity, 0
            if j > 0 and previous[j - 1] < infinity:
                best, choice = previous[j - 1] + (0 if base == target[j - 1] else 1), _DIAGONAL
            if previous[j] < infinity and previous[j] + 1 < best:
                best, choice = previous[j] + 1, _INSERTION
            if j > low and current[j - 1] < infinity and current[j - 1] + 1 < best:
                best, choice = current[j - 1] + 1, _DELETION
            current[j] = best
            row[j - low] = choice
        directions.append(row)
        previous = current

    if free_trailing:
        end = min(range(lows[m], highs[m] + 1), key=lambda column: (previous[column], column))
    else:
        end = n
    distance = previous[end]
    if distance >= infinity:
        return None

    ops: list[tuple[str, int]] = []
    query_aligned: list[str] = []
    target_aligned: list[str] = []
    i, j = m, end
    while i > 0 or (j > 0 and not free_leading):
        if i == 0:
            op, step_i, step_j = "D", 0, 1
        else:
            choice = directions[i][j - lows[i]]
            if choice == _DIAGONAL:
                op, step_i, step_j = ("=" if query[i - 1] == target[j - 1] else "X"), 1, 1
            elif choice == _INSERTION:
                op, step_i, step_j = "I", 1, 0
            else:
                op, step_i, step_j = "D", 0, 1
        if ops and ops[-1][0] == op:
            ops[-1] = (op, ops[-1][1] + 1)
        else:
            ops.append((op, 1))
        query_aligned.append(chr(query[i - 1]) if step_i else "-")
        target_aligned.append(chr(target[j - 1]) if step_j else "-")
        i, j = i - step_i, j - step_j
    ops.reverse()
    query_aligned.reverse()
    target_aligned.reverse()
    return distance, j, end, ops, "".join(query_aligned), "".join(target_aligned)


def _cigar(ops: Sequence[tuple[str, int]]) -> str:
    return "".join(f"{length}{op}" for op, length in ops)


def _record(
    *,
    query_id: str,
    target_id: str,
    query_length: int,
    target_length: int,
    target_start: int,
    target_end: int,
    query_start: int,
    query_end: int,
    ops: Sequence[tuple[str, int]],
    query_aligned: str,
    target_aligned: str,
    tags: Mapping[str, str],
) -> AlignmentRecord:
    columns = sum(length for _, length in ops)
    matches = sum(length for op, length in ops if op == "=")
    mismatches = sum(length for op, length in ops if op == "X")
    gaps = sum(length for op, length in ops if op in "ID")
    openings = sum(
        1
        for index, (op, _) in enumerate(ops)
        if op in "ID" and (index == 0 or ops[index - 1][0] not in "ID")
    )
    return AlignmentRecord(
        query_id=query_id,
        target_id=target_id,
        query_length=query_length,
        target_length=target_length,
        query_start=query_start,
        query_end=query_end,
        target_start=target_start,
        target_end=target_end,
        strand=Strand.PLUS,
        identity=100.0 * matches / columns if columns else 0.0,
        aligned_length=columns,
        matches=matches,
        mismatches=mismatches,
        gap_count=gaps,
        gap_openings=openings,
        query_aligned=query_aligned,
        target_aligned=target_aligned,
        tags=dict(tags),
    )


# ---------------------------------------------------------------------------
# Smith-Waterman (local)
# ---------------------------------------------------------------------------


def _smith_waterman(
    query: bytes, target: bytes, *, match: int, mismatch: int, gap: int
) -> tuple[int, int, int, int, int, list[tuple[str, int]], str, str] | None:
    """Best local alignment: (score, q_start, q_end, t_start, t_end, ops, qa, ta)."""
    m, n = len(query), len(target)
    cells = (m + 1) * (n + 1)
    if cells > _MAX_DP_CELLS:
        raise UsageError(
            f"local alignment matrix is too large ({cells:,} cells > {_MAX_DP_CELLS:,}); "
            "window the sequences to the region of interest first",
            context={"cells": str(cells), "limit": str(_MAX_DP_CELLS)},
        )
    previous = [0] * (n + 1)
    directions: list[bytearray] = [bytearray(n + 1)]
    best_score, best_i, best_j = 0, 0, 0
    for i in range(1, m + 1):
        current = [0] * (n + 1)
        row = bytearray(n + 1)
        base = query[i - 1]
        for j in range(1, n + 1):
            diagonal = previous[j - 1] + (match if base == target[j - 1] else mismatch)
            up = previous[j] + gap
            left = current[j - 1] + gap
            choice, value = _DIAGONAL, diagonal
            if up > value:
                choice, value = _INSERTION, up
            if left > value:
                choice, value = _DELETION, left
            if value <= 0:
                current[j], row[j] = 0, 0
                continue
            current[j], row[j] = value, choice
            if value > best_score:
                best_score, best_i, best_j = value, i, j
        directions.append(row)
        previous = current
    if best_score == 0:
        return None

    ops: list[tuple[str, int]] = []
    query_aligned: list[str] = []
    target_aligned: list[str] = []
    i, j = best_i, best_j
    while i > 0 and j > 0:
        choice = directions[i][j]
        if choice == 0:
            break
        if choice == _DIAGONAL:
            op, step_i, step_j = ("=" if query[i - 1] == target[j - 1] else "X"), 1, 1
        elif choice == _INSERTION:
            op, step_i, step_j = "I", 1, 0
        else:
            op, step_i, step_j = "D", 0, 1
        if ops and ops[-1][0] == op:
            ops[-1] = (op, ops[-1][1] + 1)
        else:
            ops.append((op, 1))
        query_aligned.append(chr(query[i - 1]) if step_i else "-")
        target_aligned.append(chr(target[j - 1]) if step_j else "-")
        i, j = i - step_i, j - step_j
    ops.reverse()
    query_aligned.reverse()
    target_aligned.reverse()
    return best_score, i, best_i, j, best_j, ops, "".join(query_aligned), "".join(target_aligned)


# ---------------------------------------------------------------------------
# Result model
# ---------------------------------------------------------------------------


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


def _normalise(sequence: str) -> bytes:
    if not isinstance(sequence, str):
        raise UsageError(f"sequence must be str, got {type(sequence).__name__}")
    return sequence.strip().upper().encode()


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
    """``"rust"`` when the optional accelerator is importable, else ``"python"``."""
    global _FAST_MODULE
    if _FAST_MODULE is None:
        try:  # pragma: no cover - depends on the optional wheel
            from gseek import _pairwise_fast  # type: ignore[attr-defined]

            _FAST_MODULE = _pairwise_fast
        except ImportError:  # pragma: no cover - default install
            _FAST_MODULE = False
    return "rust" if _FAST_MODULE else "python"


__all__ = [
    "MODES",
    "PAIRWISE_SCHEMA",
    "PairwiseResult",
    "edit_distance",
    "pairwise_align",
    "pairwise_backend",
    "pairwise_fasta",
]
