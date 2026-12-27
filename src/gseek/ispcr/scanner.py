"""Pure-Python primer site scanner (seed-and-verify, gapped DP)."""

from __future__ import annotations

from typing import Any

from .accelerator import _scanner_covers
from .models import _IUPAC, _MAX_SEED_HITS, _MIN_SEED, Amplicon, PrimerPair, reverse_complement


def _seed_offsets(primer: str, mismatches: int) -> list[tuple[int, str]]:
    """Unambiguous ``(offset, seed)`` pairs covering ``primer``.

    ``mismatches + 1`` seeds guarantee that at least one seed is exact for any
    tolerated site, so verification only runs on real candidates. The count is
    capped by the primer length (``_MIN_SEED``); callers must fall back to a
    full position sweep when fewer than ``mismatches + 1`` seeds are returned.
    """
    count = min(mismatches + 1, max(1, len(primer) // _MIN_SEED))
    width = max(_MIN_SEED, len(primer) // count)
    offsets: list[tuple[int, str]] = []
    for index in range(count):
        start = index * (len(primer) - width) // max(1, count - 1) if count > 1 else 0
        seed = primer[start : start + width]
        if all(base in "ACGT" for base in seed):
            offsets.append((start, seed))
    return offsets


def _banded_costs(primer: str, target: str, max_edits: int) -> list[list[int]] | None:
    """Edit-distance matrix of ``primer`` vs prefixes of ``target``, clipped at the budget.

    Cells are capped at ``max_edits + 1`` and only the diagonal band a site
    within budget can use is computed, so every value <= ``max_edits`` is exact
    and verification costs O(primer x budget). None as soon as a whole row is
    over budget: no prefix of ``target`` can then be a site.
    """
    n, m = len(primer), len(target)
    cap = max_edits + 1
    cost = [[cap] * (m + 1) for _ in range(n + 1)]
    for column in range(min(m, max_edits) + 1):
        cost[0][column] = column
    for row in range(1, n + 1):
        previous, current = cost[row - 1], cost[row]
        if row <= max_edits:
            current[0] = row
        base = primer[row - 1]
        for column in range(max(1, row - max_edits), min(m, row + max_edits) + 1):
            current[column] = min(
                previous[column - 1] + (0 if base == target[column - 1] else 1),
                previous[column] + 1,
                current[column - 1] + 1,
                cap,
            )
        if min(current) > max_edits:
            return None
    return cost


def _edit_breakdown(
    primer: str, target: str, cost: list[list[int]], column: int
) -> tuple[int, dict[str, int]]:
    """Edit distance of ``primer`` vs ``target[:column]`` and its operation mix.

    "Deletion" is a subject base the primer has and the genome lacks;
    "insertion" is an extra genome base inside the primer site.
    """
    n = len(primer)
    edits = {"substitutions": 0, "insertions": 0, "deletions": 0}
    row = n
    while row > 0 or column > 0:
        if (
            row > 0
            and column > 0
            and cost[row][column]
            == cost[row - 1][column - 1] + (0 if primer[row - 1] == target[column - 1] else 1)
        ):
            if primer[row - 1] != target[column - 1]:
                edits["substitutions"] += 1
            row, column = row - 1, column - 1
        elif row > 0 and cost[row][column] == cost[row - 1][column] + 1:
            edits["deletions"] += 1
            row -= 1
        else:
            edits["insertions"] += 1
            column -= 1
    return sum(edits.values()), edits


def _gapped_spans(
    primer: str, haystack: bytes, start: int, max_edits: int
) -> tuple[int, int, dict[str, int]] | None:
    """Best ``(distance, span, mix)`` for ``primer`` anchored at ``start``.

    The primer may consume ``len(primer) +/- max_edits`` subject bases, so the
    product size moves with the indel — which is exactly what a gel would show.
    One banded matrix over the longest window scores every span at once.
    """
    length = len(primer)
    # The break-down compares characters: decode the (short) window rather
    # than teaching the DP bytes-vs-str semantics.
    window = haystack[start : start + length + max_edits].decode()
    cost = _banded_costs(primer, window, max_edits)
    if cost is None:
        return None
    best: tuple[int, int] | None = None
    for span in range(max(1, length - max_edits), len(window) + 1):
        distance = cost[length][span]
        if distance > max_edits:
            continue
        if best is None or (distance, abs(span - length)) < (best[0], abs(best[1] - length)):
            best = (distance, span)
    if best is None:
        return None
    distance, mix = _edit_breakdown(primer, window, cost, best[1])
    return distance, best[1], mix


def _sites_gapped(
    haystack: bytes, primer: str, max_edits: int
) -> list[tuple[int, int, int, dict[str, int]]]:
    """Indel-tolerant primer sites: 6 nt seeds, shifted candidates, gapped verify."""
    length = len(primer)
    span_limit = len(haystack) - max(1, length - max_edits)
    if span_limit < 0:
        return []
    seed_length = 6
    candidates: set[int] = set()
    for offset in range(0, max(1, length - seed_length + 1), seed_length):
        seed = primer[offset : offset + seed_length]
        if len(seed) < seed_length or any(base not in "ACGT" for base in seed):
            continue
        needle = seed.encode()
        position = haystack.find(needle)
        verified = 0
        while position >= 0 and verified < _MAX_SEED_HITS:
            for shift in range(-max_edits, max_edits + 1):
                start = position - offset + shift
                if 0 <= start <= span_limit:
                    candidates.add(start)
            position = haystack.find(needle, position + 1)
            verified += 1
    found: list[tuple[int, int, int, dict[str, int]]] = []
    for start in sorted(candidates):
        best = _gapped_spans(primer, haystack, start, max_edits)
        if best is None:
            continue
        _, span, mix = best
        found.append((start, mix["substitutions"], span, mix))
    # One site per cluster: a deletion lets the primer align at several offsets,
    # and reporting all of them would multiply the products. Keep the fewest-
    # edits site, then drop anything overlapping it.
    found.sort(key=lambda site: (sum(site[3].values()), site[0]))
    kept: list[tuple[int, int, int, dict[str, int]]] = []
    for site in found:
        if any(site[0] < other[0] + other[2] and other[0] < site[0] + site[2] for other in kept):
            continue
        kept.append(site)
    return sorted(kept)


def _all_sites(
    haystack: bytes,
    primer: str,
    mismatches: int,
    max_edits: int,
    scanner: Any | None = None,
    engines: set[str] | None = None,
) -> list[tuple[int, int, int, dict[str, int]]]:
    """Every primer site: the cheap substitution scan first, indels only if it misses."""
    if scanner is not None and _scanner_covers(primer, mismatches, max_edits):
        if engines is not None:
            engines.add("rust")
        return [
            (
                position,
                substitutions,
                span,
                {
                    "substitutions": substitutions,
                    "insertions": insertions,
                    "deletions": deletions,
                },
            )
            for position, substitutions, span, insertions, deletions in scanner.sites(
                primer.encode(), mismatches, max_edits
            )
        ]
    if engines is not None:
        engines.add("python")
    hamming = _sites(haystack, primer, mismatches)
    if hamming or max_edits <= 0:
        return [
            (position, subs, len(primer), {"substitutions": subs, "insertions": 0, "deletions": 0})
            for position, subs in hamming
        ]
    return _sites_gapped(haystack, primer, max_edits)


def _matches_at(haystack: bytes, position: int, primer: str, limit: int) -> int | None:
    """Mismatch count of ``primer`` at ``position`` (None when over ``limit``)."""
    mismatches = 0
    for index, base in enumerate(primer):
        allowed = _IUPAC[base]
        if haystack[position + index] in allowed.encode():
            continue
        mismatches += 1
        if mismatches > limit:
            return None
    return mismatches


def _sites(haystack: bytes, primer: str, mismatches: int) -> list[tuple[int, int]]:
    """``(position, mismatches)`` for every primer site on ``haystack``."""
    length = len(primer)
    span = len(haystack) - length
    if span < 0:
        return []
    limit = min(mismatches, length)
    seeds = _seed_offsets(primer, limit)
    best: dict[int, int] = {}
    if len(seeds) < limit + 1:
        # The pigeonhole guarantee needs mismatches + 1 exact seeds. Short or
        # mostly degenerate primers cannot supply them (and a fully degenerate
        # primer supplies none), so sweep every position instead of silently
        # missing valid sites.
        for position in range(span + 1):
            count = _matches_at(haystack, position, primer, limit)
            if count is not None:
                best[position] = count
        return sorted(best.items())
    for offset, seed in seeds:
        needle = seed.encode()
        position = haystack.find(needle)
        verified = 0
        while position >= 0 and verified < _MAX_SEED_HITS:
            start = position - offset
            if 0 <= start <= span:
                count = _matches_at(haystack, start, primer, limit)
                if count is not None:
                    previous = best.get(start)
                    if previous is None or count < previous:
                        best[start] = count
            position = haystack.find(needle, position + 1)
            verified += 1
    return sorted(best.items())


def _pair_amplicons(
    contig: str,
    plus: bytes,
    pair: PrimerPair,
    mismatches: int,
    max_edits: int,
    *,
    order: int,
    scanner: Any | None = None,
    engines: set[str] | None = None,
) -> list[tuple[int, int, int, Amplicon]]:
    """Every amplicon this pair makes on one contig, in both orientations.

    Site records are ``(start, substitutions, span, edit mix)``; the product
    size uses each site's SPAN, so an indel in a primer site shifts the product
    exactly as it would on a gel.
    """
    forward_plus = _all_sites(plus, pair.forward, mismatches, max_edits, scanner, engines)
    reverse_minus = _all_sites(
        plus, reverse_complement(pair.reverse), mismatches, max_edits, scanner, engines
    )
    reverse_plus = _all_sites(plus, pair.reverse, mismatches, max_edits, scanner, engines)
    forward_minus = _all_sites(
        plus, reverse_complement(pair.forward), mismatches, max_edits, scanner, engines
    )

    def amplicon(
        forward: tuple[int, int, int, dict[str, int]],
        reverse: tuple[int, int, int, dict[str, int]],
        *,
        start: int,
        end: int,
    ) -> Amplicon:
        return Amplicon(
            pair=pair.name,
            contig=contig,
            start=start,
            end=end,
            size=end - start,
            forward_start=forward[0],
            forward_end=forward[0] + forward[2],
            reverse_start=reverse[0],
            reverse_end=reverse[0] + reverse[2],
            forward_mismatches=forward[1],
            reverse_mismatches=reverse[1],
            forward_edits=dict(forward[3]),
            reverse_edits=dict(reverse[3]),
            forward_span=forward[2],
            reverse_span=reverse[2],
        )

    found: list[tuple[int, int, int, Amplicon]] = []
    for forward in forward_plus:
        for reverse in reverse_minus:
            if reverse[0] < forward[0] + forward[2]:
                continue
            start = forward[0]
            end = reverse[0] + reverse[2]
            found.append((order, start, end, amplicon(forward, reverse, start=start, end=end)))
    for reverse in reverse_plus:
        for forward in forward_minus:
            if forward[0] < reverse[0] + reverse[2]:
                continue
            start = reverse[0]
            end = forward[0] + forward[2]
            found.append((order, start, end, amplicon(forward, reverse, start=start, end=end)))
    return found


def _total_edits(amplicon: Amplicon) -> int:
    """Edits across both primer sites (substitutions + insertions + deletions)."""
    return sum(amplicon.forward_edits.values()) + sum(amplicon.reverse_edits.values())
