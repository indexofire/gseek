"""Pairwise alignment algorithms (Myers edit distance, banded DP, Smith-Waterman)."""

from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
from typing import Final

from gseek.errors import UsageError
from gseek.model import AlignmentRecord
from gseek.types import Strand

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


def _normalise(sequence: str) -> bytes:
    if not isinstance(sequence, str):
        raise UsageError(f"sequence must be str, got {type(sequence).__name__}")
    return sequence.strip().upper().encode()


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
