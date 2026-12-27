"""Data models, constants, and validation for in-silico PCR."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Final

from gseek.errors import UsageError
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
#: Primer tables are tiny in normal assays; cap untrusted input size and count.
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


def _primer_document(pair: PrimerPair, *, max_mismatches: int, max_edits: int) -> dict[str, Any]:
    return {
        "name": pair.name,
        "forward": pair.forward,
        "reverse": pair.reverse,
        "min_size": pair.min_size,
        "max_size": pair.max_size,
        "max_mismatches": max_mismatches if pair.max_mismatches is None else pair.max_mismatches,
        "max_edits": max_edits if pair.max_edits is None else pair.max_edits,
    }


def _params_document(
    primers: tuple[PrimerPair, ...],
    *,
    max_mismatches: int,
    max_edits: int,
    min_size: int | None,
    max_size: int | None,
) -> dict[str, Any]:
    return {
        "max_mismatches": max_mismatches,
        "max_edits": max_edits,
        "min_size": min((pair.min_size for pair in primers), default=None),
        "max_size": max((pair.max_size for pair in primers), default=None),
        "min_size_override": min_size,
        "max_size_override": max_size,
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
    engine: str = "python"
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
            "tool": {"name": "gseek", "version": __version__, "engine": self.engine},
            "params": _params_document(
                self.primers,
                max_mismatches=self.max_mismatches,
                max_edits=self.max_edits,
                min_size=self.min_size,
                max_size=self.max_size,
            ),
            "primers": [
                _primer_document(pair, max_mismatches=self.max_mismatches, max_edits=self.max_edits)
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
