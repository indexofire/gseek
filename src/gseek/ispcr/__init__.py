"""in-silico PCR: primer pairs in, amplicons out.

Every other gseek capability adapts an external aligner; isPCR is arithmetic on
sequences, so it runs in-process with the bundled Rust scanner by default and a
pure-Python fallback. It needs no external tool, no index and no subprocess.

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

from pathlib import Path

from gseek.errors import InputError, UsageError
from gseek.io import iter_fasta

from .accelerator import _fast_scanner, ispcr_backend
from .batch import IspcrBatch
from .models import (
    DEFAULT_MAX_EDITS,
    DEFAULT_MAX_MISMATCHES,
    DEFAULT_MAX_SIZE,
    DEFAULT_MIN_SIZE,
    ISPCR_SCHEMA,
    PRIMERS_SCHEMA,
    Amplicon,
    IspcrResult,
    PrimerPair,
    _check_budgets,
    positive_pairs,
    reverse_complement,
)
from .primers import read_primers
from .scanner import _pair_amplicons, _total_edits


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
    engines: set[str] = set()
    for record in iter_fasta(Path(query)):
        plus = record.sequence.upper().encode()
        scanner = _fast_scanner(plus)
        for order, pair in enumerate(pairs):
            mismatches = default_mismatches if pair.max_mismatches is None else pair.max_mismatches
            edits = max_edits if pair.max_edits is None else pair.max_edits
            low = pair.min_size if min_size is None else max(pair.min_size, min_size)
            high = pair.max_size if max_size is None else min(pair.max_size, max_size)
            if low > high:
                continue
            for order_, start, end, amplicon in _pair_amplicons(
                record.sequence_id,
                plus,
                pair,
                mismatches,
                edits,
                order=order,
                scanner=scanner,
                engines=engines,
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
    if not engines:
        engine = ispcr_backend()
    elif len(engines) == 1:
        engine = next(iter(engines))
    else:
        engine = "mixed"
    return IspcrResult(
        query=str(query),
        primers=pairs,
        amplicons=tuple(ordered),
        max_mismatches=default_mismatches,
        max_edits=max_edits,
        min_size=min_size,
        max_size=max_size,
        engine=engine,
    )


def ispcr_many(
    queries: list[Path] | tuple[Path, ...],
    primers: list[PrimerPair] | tuple[PrimerPair, ...],
    *,
    max_mismatches: int = DEFAULT_MAX_MISMATCHES,
    max_edits: int = DEFAULT_MAX_EDITS,
    min_size: int | None = None,
    max_size: int | None = None,
) -> IspcrBatch:
    """Run one primer set against several assemblies."""
    pairs = tuple(primers)
    results = tuple(
        ispcr(
            Path(query),
            pairs,
            max_mismatches=max_mismatches,
            min_size=min_size,
            max_size=max_size,
            max_edits=max_edits,
        )
        for query in queries
    )
    engines = {result.engine for result in results}
    batch_engine = (
        next(iter(engines)) if len(engines) == 1 else ("mixed" if engines else ispcr_backend())
    )
    return IspcrBatch(
        primers=pairs,
        results=results,
        max_mismatches=max_mismatches,
        max_edits=max_edits,
        min_size=min_size,
        max_size=max_size,
        engine=batch_engine,
    )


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
