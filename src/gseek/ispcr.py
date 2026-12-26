"""in-silico PCR: primer pairs in, amplicons out.

Every other gseek capability adapts an external aligner; isPCR is arithmetic on
sequences, so it runs inline with the standard library only (gseek's zero
dependency rule) and needs no tool, no index and no subprocess.

Why it lives in gseek: PCR confirmation is the layer that settles what an
alignment cannot. Two references may be equally good alignments, and the
published assay distinguishes them by a band of a given size. Making that a
first-class gseek capability means consumers (gspec pipelines, gside, scripts)
can express "primer pair X amplified a product of N bp" in the same result
vocabulary as their alignments, instead of shelling out to exonerate/ipcress.

Model
-----
A pair amplifies when its forward primer matches one strand and the reverse
primer's reverse complement matches the same strand downstream of it, with the
product inside the pair's size window. Both orientations are searched, so a
product may lie on either strand; reported coordinates are always on the
forward strand and 0-based half-open (gseek's coordinate contract).

Matching is seed-and-verify: the primer is split into ``mismatches + 1`` seeds
that are searched with ``bytes.find`` (C speed) and every seed hit is verified
against the full primer. Primers may carry IUPAC ambiguity codes, which match
the concrete bases of their expansion; an ambiguity code in the *target* never
matches, because it is not a base the primer can pair with.
"""

from __future__ import annotations

import csv
import json
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Final

from gseek.errors import InputError, UsageError
from gseek.io import iter_fasta
from gseek.version import __version__

ISPCR_SCHEMA: Final = "gseek.ispcr/1"
PRIMERS_SCHEMA: Final = "gseek.primers/1"

DEFAULT_MAX_MISMATCHES: Final = 2
#: Default edit budget for the gapped pass; 0 keeps substitution-only matching.
DEFAULT_MAX_EDITS: Final = 0
DEFAULT_MIN_SIZE: Final = 20
DEFAULT_MAX_SIZE: Final = 20_000
#: Shortest seed worth searching; below this a seed hit is noise in a genome.
_MIN_SEED: Final = 6
#: Bound on seed hits verified per seed — a low-complexity target can put a
#: 6-mer everywhere, and an unbounded scan would turn a 1 s run into minutes.
_MAX_SEED_HITS: Final = 4096
#: Longest primer accepted; scan cost grows with primer length, and real PCR
#: primers are well under this.
MAX_PRIMER_LENGTH: Final = 100
#: Most edits the gapped pass tolerates per primer site, whatever the length.
MAX_PRIMER_EDITS: Final = 5
#: Cached Rust accelerator module; False once probed and unavailable.
_FAST_MODULE: Any = None

_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")
_IUPAC: Final[dict[str, str]] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "AG",
    "Y": "CT",
    "S": "CG",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}


def reverse_complement(sequence: str) -> str:
    """Reverse complement of a DNA sequence (IUPAC-aware, case preserved)."""
    return sequence.translate(_COMPLEMENT)[::-1]


def _validate_primer(sequence: str, *, field_name: str, name: str) -> str:
    if not sequence:
        raise UsageError(
            f"primer pair {name!r}: {field_name} primer is empty",
            context={"pair": name, "field": field_name},
        )
    upper = sequence.upper()
    bad = sorted({base for base in upper if base not in _IUPAC})
    if bad:
        raise UsageError(
            f"primer pair {name!r}: {field_name} primer has invalid base(s) {', '.join(bad)}",
            context={"pair": name, "field": field_name, "bases": ", ".join(bad)},
        )
    if len(upper) > MAX_PRIMER_LENGTH:
        raise UsageError(
            f"primer pair {name!r}: {field_name} primer is {len(upper)} nt,"
            f" longer than {MAX_PRIMER_LENGTH}",
            context={"pair": name, "field": field_name, "length": str(len(upper))},
        )
    concrete = sum(base in "ACGT" for base in upper)
    if concrete * 2 < len(upper):
        raise UsageError(
            f"primer pair {name!r}: {field_name} primer has {concrete} of {len(upper)}"
            " non-degenerate bases; at least half must be A, C, G or T",
            context={"pair": name, "field": field_name, "concrete": str(concrete)},
        )
    return upper


def _mismatch_cap(primer: str) -> int:
    """Largest substitution budget allowed for ``primer`` (a quarter of its length)."""
    return max(DEFAULT_MAX_MISMATCHES, len(primer) // 4)


def _gapped_seed_count(primer: str) -> int:
    """Searchable disjoint 6 nt seeds the gapped pass actually uses."""
    count = 0
    for offset in range(0, max(1, len(primer) - _MIN_SEED + 1), _MIN_SEED):
        seed = primer[offset : offset + _MIN_SEED]
        if len(seed) == _MIN_SEED and all(base in "ACGT" for base in seed):
            count += 1
    return count


def _edit_cap(primer: str) -> int:
    """Largest edit budget whose seed guarantee still holds for ``primer``.

    Each edit can disrupt at most one disjoint 6 nt seed; with at least
    ``edits + 1`` searchable seeds, one seed stays exact and the site is found.
    """
    return min(
        MAX_PRIMER_EDITS,
        _mismatch_cap(primer),
        max(0, _gapped_seed_count(primer) - 1),
    )


def _check_budgets(pair: PrimerPair, mismatches: int, edits: int) -> None:
    shortest = min(pair.forward, pair.reverse, key=len)
    if mismatches > _mismatch_cap(shortest):
        raise UsageError(
            f"primer pair {pair.name!r}: max_mismatches {mismatches} exceeds"
            f" {_mismatch_cap(shortest)} for a {len(shortest)} nt primer",
            context={"pair": pair.name, "max_mismatches": str(mismatches)},
        )
    if edits > _edit_cap(shortest):
        raise UsageError(
            f"primer pair {pair.name!r}: max_edits {edits} exceeds"
            f" {_edit_cap(shortest)} for a {len(shortest)} nt primer",
            context={"pair": pair.name, "max_edits": str(edits)},
        )


@dataclass(frozen=True, slots=True)
class PrimerPair:
    """One primer pair and the product window that counts as amplification."""

    name: str
    forward: str
    reverse: str
    min_size: int = DEFAULT_MIN_SIZE
    max_size: int = DEFAULT_MAX_SIZE
    max_mismatches: int | None = None
    #: Total edits (substitutions + insertions + deletions) tolerated in EACH
    #: primer site when the gapped pass runs; None = the run default
    #: (``ispcr(max_edits=...)``, itself 0 = substitution-only).
    max_edits: int | None = None

    def __post_init__(self) -> None:
        if not self.name.strip():
            raise UsageError("primer pair name must not be empty")
        forward = _validate_primer(self.forward, field_name="forward", name=self.name)
        reverse = _validate_primer(self.reverse, field_name="reverse", name=self.name)
        object.__setattr__(self, "forward", forward)
        object.__setattr__(self, "reverse", reverse)
        if self.min_size < 0 or self.max_size < 0:
            raise UsageError(
                f"primer pair {self.name!r}: product sizes must not be negative",
                context={"pair": self.name},
            )
        if self.min_size > self.max_size:
            raise UsageError(
                f"primer pair {self.name!r}: min_size {self.min_size} exceeds"
                f" max_size {self.max_size}",
                context={"pair": self.name},
            )
        if self.max_mismatches is not None and self.max_mismatches < 0:
            raise UsageError(
                f"primer pair {self.name!r}: max_mismatches must not be negative",
                context={"pair": self.name},
            )
        if self.max_edits is not None and self.max_edits < 0:
            raise UsageError(
                f"primer pair {self.name!r}: max_edits must not be negative",
                context={"pair": self.name},
            )
        _check_budgets(self, self.max_mismatches or 0, self.max_edits or 0)


@dataclass(frozen=True, slots=True)
class Amplicon:
    """One primer site pair: a product of ``size`` bp on ``contig``.

    ``start``/``end`` are the product's 0-based half-open span on the forward
    strand; ``forward_*``/``reverse_*`` are each primer's site mapped onto that
    strand (so a minus-strand product still has ascending coordinates).
    """

    pair: str
    contig: str
    start: int
    end: int
    size: int
    forward_start: int
    forward_end: int
    reverse_start: int
    reverse_end: int
    forward_mismatches: int
    reverse_mismatches: int
    #: Edits per primer site (``substitutions`` + ``insertions`` + ``deletions``
    #: = the edit distance); substitutions-only matching leaves insertions and
    #: deletions at 0.
    forward_edits: dict[str, int] = field(default_factory=dict)
    reverse_edits: dict[str, int] = field(default_factory=dict)
    #: Bases the primer site consumed on the subject (indels shift this by the
    #: indel count, which is what makes the product size move).
    forward_span: int = 0
    reverse_span: int = 0

    def to_document(self) -> dict[str, Any]:
        return {
            "pair": self.pair,
            "contig": self.contig,
            "start": self.start,
            "end": self.end,
            "size": self.size,
            "forward_start": self.forward_start,
            "forward_end": self.forward_end,
            "reverse_start": self.reverse_start,
            "reverse_end": self.reverse_end,
            "forward_mismatches": self.forward_mismatches,
            "reverse_mismatches": self.reverse_mismatches,
            "forward_edits": self.forward_edits,
            "reverse_edits": self.reverse_edits,
            "forward_span": self.forward_span,
            "reverse_span": self.reverse_span,
        }


@dataclass(frozen=True, slots=True)
class IspcrResult:
    """One query file's in-silico PCR outcome (``gseek.ispcr/1``)."""

    query: str
    primers: tuple[PrimerPair, ...]
    amplicons: tuple[Amplicon, ...]
    max_mismatches: int = DEFAULT_MAX_MISMATCHES
    max_edits: int = DEFAULT_MAX_EDITS
    #: Run-wide product-size overrides; ``None`` keeps each pair's window.
    min_size: int | None = None
    max_size: int | None = None
    schema: str = ISPCR_SCHEMA

    @property
    def pairs(self) -> frozenset[str]:
        """Names of the pairs that produced at least one amplicon."""
        return positive_pairs(self)

    def to_document(self) -> dict[str, Any]:
        """The ``gseek.ispcr/1`` document (JSON-ready, schema first)."""
        positive = self.pairs
        return {
            "schema": self.schema,
            "tool": {"name": "gseek", "version": __version__},
            "params": {
                "max_mismatches": self.max_mismatches,
                "max_edits": self.max_edits,
                "min_size": min((pair.min_size for pair in self.primers), default=None),
                "max_size": max((pair.max_size for pair in self.primers), default=None),
                "min_size_override": self.min_size,
                "max_size_override": self.max_size,
            },
            "primers": [
                {
                    "name": pair.name,
                    "forward": pair.forward,
                    "reverse": pair.reverse,
                    "min_size": pair.min_size,
                    "max_size": pair.max_size,
                    "max_mismatches": (
                        self.max_mismatches if pair.max_mismatches is None else pair.max_mismatches
                    ),
                    "max_edits": self.max_edits if pair.max_edits is None else pair.max_edits,
                }
                for pair in self.primers
            ],
            "files": [
                {
                    "file": self.query,
                    "amplicons": [amplicon.to_document() for amplicon in self.amplicons],
                }
            ],
            "summary": {
                "pairs_tested": len(self.primers),
                "pairs_positive": len(positive),
            },
        }


def positive_pairs(result: IspcrResult) -> frozenset[str]:
    """The pairs with at least one amplicon — the PCR-positive set."""
    return frozenset(amplicon.pair for amplicon in result.amplicons)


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


def _fast_scanner(haystack: bytes) -> Any | None:
    """The bundled Rust scanner for one contig, or None for the Python fallback.

    Default gseek builds include ``gseek._ispcr_fast``. If the extension is
    unavailable (for example a source checkout without a build), the
    pure-Python engine runs and produces identical results.
    """
    global _FAST_MODULE
    if ispcr_backend() != "rust":
        return None
    scanner = getattr(_FAST_MODULE, "SiteScanner", None)
    if scanner is None:  # pragma: no cover - broken install
        _FAST_MODULE = False
        return None
    instance = scanner(haystack)
    # The Rust index is unbounded per bucket; low-complexity targets use the
    # capped Python sweep so both engines return the same truncated site set.
    if getattr(instance, "overloaded", False):
        return None
    return instance


def ispcr_backend() -> str:
    """``"rust"`` for the default bundled scanner, else ``"python"`` fallback."""
    global _FAST_MODULE
    if _FAST_MODULE is None:
        try:
            from gseek import _ispcr_fast  # type: ignore[attr-defined]

            _FAST_MODULE = _ispcr_fast
        except ImportError:
            _FAST_MODULE = False
    return "rust" if _FAST_MODULE else "python"


#: Keep in sync with ``Q`` in ``rust/ispcr/src/lib.rs``. The accelerator also
#: exports ``SEED_LENGTH``; the fallback keeps older wheels working.
_RUST_SEED_LENGTH = 8


def _seed_count(primer: str, seed_length: int, offsets: Iterable[int]) -> int:
    """Searchable seeds among fixed offsets (ACGT only, full width)."""
    count = 0
    for offset in offsets:
        seed = primer[offset : offset + seed_length]
        if len(seed) == seed_length and all(base in "ACGT" for base in seed):
            count += 1
    return count


def _rust_seed_counts(primer: str, seed_length: int) -> tuple[int, int]:
    """Searchable hamming/gapped seed counts for the Rust scanner's offsets."""
    length = len(primer)
    if length < seed_length:
        return 0, 0
    hamming_count = max(1, length // seed_length)
    hamming_offsets = (
        [0]
        if hamming_count <= 1
        else [
            index * (length - seed_length) // (hamming_count - 1) for index in range(hamming_count)
        ]
    )
    gapped_offsets = range(0, length - seed_length + 1, seed_length)
    return (
        _seed_count(primer, seed_length, hamming_offsets),
        _seed_count(primer, seed_length, gapped_offsets),
    )


def _scanner_covers(primer: str, mismatches: int, max_edits: int) -> bool:
    """Whether the Rust scanner can verify this primer/budget combination.

    The Rust accelerator indexes disjoint 8 nt ACGT seeds and compares bytes
    literally, so IUPAC degenerate primers stay on the Python engine. With
    fewer searchable seeds than the relevant budget + 1, a tolerated site can
    hide every seed; the Python scanner handles that case too, so the
    accelerator must stay out of the way.
    """
    if any(base not in "ACGT" for base in primer):
        return False
    seed_length = int(getattr(_FAST_MODULE, "SEED_LENGTH", _RUST_SEED_LENGTH))
    hamming_seeds, gapped_seeds = _rust_seed_counts(primer, seed_length)
    limit = min(mismatches, len(primer))
    if hamming_seeds < limit + 1:
        return False
    return max_edits == 0 or gapped_seeds >= max_edits + 1


def _all_sites(
    haystack: bytes,
    primer: str,
    mismatches: int,
    max_edits: int,
    scanner: Any | None = None,
) -> list[tuple[int, int, int, dict[str, int]]]:
    """Every primer site: the cheap substitution scan first, indels only if it misses."""
    if scanner is not None and _scanner_covers(primer, mismatches, max_edits):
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
) -> list[tuple[int, int, int, Amplicon]]:
    """Every amplicon this pair makes on one contig, in both orientations.

    Site records are ``(start, substitutions, span, edit mix)``; the product
    size uses each site's SPAN, so an indel in a primer site shifts the product
    exactly as it would on a gel.
    """
    forward_plus = _all_sites(plus, pair.forward, mismatches, max_edits, scanner)
    reverse_minus = _all_sites(
        plus, reverse_complement(pair.reverse), mismatches, max_edits, scanner
    )
    reverse_plus = _all_sites(plus, pair.reverse, mismatches, max_edits, scanner)
    forward_minus = _all_sites(
        plus, reverse_complement(pair.forward), mismatches, max_edits, scanner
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


def _validate_mismatches(max_mismatches: int) -> int:
    if max_mismatches < 0:
        raise UsageError(
            f"max_mismatches must not be negative: {max_mismatches}",
            context={"max_mismatches": str(max_mismatches)},
        )
    return max_mismatches


def ispcr(
    query: Path,
    primers: list[PrimerPair] | tuple[PrimerPair, ...],
    *,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    min_size: int | None = None,
    max_size: int | None = None,
    max_edits: int = DEFAULT_MAX_EDITS,
) -> IspcrResult:
    """Run in-silico PCR of ``primers`` against the assembly ``query``.

    ``max_mismatches`` is the run default for SUBSTITUTIONS; a pair may override
    it. ``max_edits`` enables the indel-tolerant pass (edits = substitutions +
    insertion + deletions per primer site) and is only paid when the cheap
    substitution scan finds nothing; 0 keeps substitution-only matching.
    ``min_size``/``max_size`` override every pair's window when given (a
    run-wide filter on top of the per-pair window: the product must satisfy
    both).
    """
    pairs = tuple(primers)
    if not pairs:
        raise UsageError("no primer pairs given")
    names = [pair.name for pair in pairs]
    duplicates = sorted({name for name in names if names.count(name) > 1})
    if duplicates:
        raise UsageError(
            f"duplicate primer pair name(s): {', '.join(duplicates)}",
            context={"pairs": ", ".join(duplicates)},
        )
    default_mismatches = _validate_mismatches(max_mismatches)
    if max_edits < 0:
        raise UsageError(
            f"max_edits must not be negative: {max_edits}", context={"max_edits": str(max_edits)}
        )
    if min_size is not None and min_size < 0:
        raise UsageError(f"min_size must not be negative: {min_size}")
    if max_size is not None and max_size < 0:
        raise UsageError(f"max_size must not be negative: {max_size}")
    if min_size is not None and max_size is not None and min_size > max_size:
        raise UsageError(f"min_size {min_size} exceeds max_size {max_size}")
    for pair in pairs:
        low = pair.min_size if min_size is None else max(pair.min_size, min_size)
        high = pair.max_size if max_size is None else min(pair.max_size, max_size)
        if low > high:
            continue
        _check_budgets(
            pair,
            default_mismatches if pair.max_mismatches is None else pair.max_mismatches,
            max_edits if pair.max_edits is None else pair.max_edits,
        )
    if not Path(query).is_file():
        raise InputError(
            f"query file not found or unreadable: {query}",
            code="INPUT_NOT_FOUND",
            context={"file": str(query)},
        )

    candidates: list[tuple[int, int, int, Amplicon]] = []
    for record in iter_fasta(Path(query)):
        plus = record.sequence.upper().encode()
        scanner = _fast_scanner(plus) if _FAST_MODULE is not False else None
        for order, pair in enumerate(pairs):
            mismatches = default_mismatches if pair.max_mismatches is None else pair.max_mismatches
            edits = max_edits if pair.max_edits is None else pair.max_edits
            low = pair.min_size if min_size is None else max(pair.min_size, min_size)
            high = pair.max_size if max_size is None else min(pair.max_size, max_size)
            if low > high:
                continue
            for order_, start, end, amplicon in _pair_amplicons(
                record.sequence_id, plus, pair, mismatches, edits, order=order, scanner=scanner
            ):
                if low <= amplicon.size <= high:
                    candidates.append((order_, start, end, amplicon))

    # One product per site pair: dedupe on (pair, contig, start, end) keeping
    # the fewest mismatches, then order by primer declaration, contig, start.
    best: dict[tuple[str, str, int, int], Amplicon] = {}
    for _, _, _, amplicon in candidates:
        key = (amplicon.pair, amplicon.contig, amplicon.start, amplicon.end)
        previous = best.get(key)
        if previous is None or (_total_edits(amplicon) < _total_edits(previous)):
            best[key] = amplicon
    rank = {pair.name: index for index, pair in enumerate(pairs)}
    ordered = sorted(
        best.values(),
        key=lambda amplicon: (
            rank[amplicon.pair],
            amplicon.contig,
            amplicon.start,
            amplicon.end,
        ),
    )
    return IspcrResult(
        query=str(query),
        primers=pairs,
        amplicons=tuple(ordered),
        max_mismatches=default_mismatches,
        max_edits=max_edits,
        min_size=min_size,
        max_size=max_size,
    )


_PRIMER_COLUMNS: Final = (
    "name",
    "forward",
    "reverse",
    "min_size",
    "max_size",
    "max_mismatches",
    "max_edits",
)


def _optional_int(value: Any, *, field: str, source: str) -> int | None:
    """Parse an optional integer, keeping an explicit ``0`` (unlike ``or``)."""
    if value is None or value == "":
        return None
    if isinstance(value, bool):
        raise UsageError(
            f"primer entry in {source} has a boolean {field}: {value!r}",
            context={"file": source, "field": field},
        )
    try:
        return int(value)
    except (TypeError, ValueError) as exc:
        raise UsageError(
            f"primer entry in {source} has a non-integer {field}: {value!r}",
            context={"file": source, "field": field},
        ) from exc


def _primer_from_mapping(row: dict[str, Any], *, source: str) -> PrimerPair:
    missing = [key for key in ("name", "forward", "reverse") if not row.get(key)]
    if missing:
        raise UsageError(
            f"primer entry in {source} lacks {', '.join(missing)}",
            context={"file": source, "missing": ", ".join(missing)},
        )
    min_size = _optional_int(row.get("min_size"), field="min_size", source=source)
    max_size = _optional_int(row.get("max_size"), field="max_size", source=source)
    return PrimerPair(
        name=str(row["name"]),
        forward=str(row["forward"]),
        reverse=str(row["reverse"]),
        min_size=DEFAULT_MIN_SIZE if min_size is None else min_size,
        max_size=DEFAULT_MAX_SIZE if max_size is None else max_size,
        max_mismatches=_optional_int(
            row.get("max_mismatches"), field="max_mismatches", source=source
        ),
        max_edits=_optional_int(row.get("max_edits"), field="max_edits", source=source),
    )


def read_primers(path: Path) -> tuple[PrimerPair, ...]:
    """Read primer pairs from a TSV table or a ``gseek.primers/1`` JSON file.

    The TSV header must carry ``name``, ``forward`` and ``reverse``; optional
    columns are ``min_size``, ``max_size``, ``max_mismatches`` and
    ``max_edits``. The JSON form is
    ``{"schema": "gseek.primers/1", "primers": [...]}``.
    """
    if not Path(path).is_file():
        raise InputError(
            f"primer file not found or unreadable: {path}",
            code="INPUT_NOT_FOUND",
            context={"file": str(path)},
        )
    text = Path(path).read_text(encoding="utf-8")
    if text.lstrip().startswith("{"):
        try:
            payload: Any = json.loads(text)
        except json.JSONDecodeError as exc:
            raise UsageError(
                f"primer file {path} is not valid JSON: {exc}",
                context={"file": str(path)},
            ) from exc
        if not isinstance(payload, dict):
            raise UsageError(f"primer file {path} must be a JSON object")
        schema = payload.get("schema", PRIMERS_SCHEMA)
        if schema != PRIMERS_SCHEMA:
            raise UsageError(
                f"primer file {path} declares schema {schema!r}, expected {PRIMERS_SCHEMA!r}",
                context={"file": str(path), "schema": str(schema)},
            )
        entries = payload.get("primers")
        if not isinstance(entries, list) or not entries:
            raise UsageError(f"primer file {path} carries no primers")
        converted: list[PrimerPair] = []
        for entry in entries:
            if not isinstance(entry, dict):
                raise UsageError(
                    f"primer file {path} has a non-object primer entry: {entry!r}",
                    context={"file": str(path)},
                )
            converted.append(_primer_from_mapping(entry, source=str(path)))
        pairs = tuple(converted)
    else:
        rows = list(csv.DictReader(text.splitlines(), delimiter="\t"))
        if not rows:
            raise UsageError(f"primer file {path} carries no data rows")
        header = {name.strip().lower() for name in (rows[0].keys() if rows else ())}
        missing = [column for column in ("name", "forward", "reverse") if column not in header]
        if missing:
            raise UsageError(
                f"primer table {path} lacks column(s): {', '.join(missing)}",
                context={"file": str(path), "missing": ", ".join(missing)},
            )
        pairs = tuple(
            _primer_from_mapping({k.lower(): v for k, v in row.items() if k}, source=str(path))
            for row in rows
        )
    names = [pair.name for pair in pairs]
    duplicates = sorted({name for name in names if names.count(name) > 1})
    if duplicates:
        raise UsageError(
            f"primer file {path} repeats pair name(s): {', '.join(duplicates)}",
            context={"file": str(path), "pairs": ", ".join(duplicates)},
        )
    return pairs


@dataclass(frozen=True, slots=True)
class IspcrBatch:
    """Several queries screened against one primer set (convenience view)."""

    primers: tuple[PrimerPair, ...]
    results: tuple[IspcrResult, ...] = field(default_factory=tuple)

    def positive_by_file(self) -> dict[str, frozenset[str]]:
        return {result.query: result.pairs for result in self.results}

    def to_document(self) -> dict[str, Any]:
        files = [
            {
                "file": result.query,
                "amplicons": [amplicon.to_document() for amplicon in result.amplicons],
            }
            for result in self.results
        ]
        positive = sum(len(positive_pairs(result)) for result in self.results)
        return {
            "schema": ISPCR_SCHEMA,
            "tool": {"name": "gseek", "version": __version__},
            "params": {"max_mismatches": DEFAULT_MAX_MISMATCHES},
            "primers": [
                {"name": pair.name, "forward": pair.forward, "reverse": pair.reverse}
                for pair in self.primers
            ],
            "files": files,
            "summary": {"pairs_tested": len(self.primers), "pairs_positive": positive},
        }


def ispcr_many(
    queries: list[Path] | tuple[Path, ...],
    primers: list[PrimerPair] | tuple[PrimerPair, ...],
    *,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
) -> IspcrBatch:
    """Run one primer set against several assemblies."""
    pairs = tuple(primers)
    results = tuple(ispcr(Path(query), pairs, max_mismatches=max_mismatches) for query in queries)
    return IspcrBatch(primers=pairs, results=results)


__all__ = [
    "DEFAULT_MAX_MISMATCHES",
    "DEFAULT_MAX_SIZE",
    "DEFAULT_MIN_SIZE",
    "ISPCR_SCHEMA",
    "PRIMERS_SCHEMA",
    "Amplicon",
    "IspcrBatch",
    "IspcrResult",
    "PrimerPair",
    "ispcr",
    "ispcr_backend",
    "ispcr_many",
    "positive_pairs",
    "read_primers",
    "reverse_complement",
]
