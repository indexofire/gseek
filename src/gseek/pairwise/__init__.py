"""Pairwise sequence alignment (global / infix / local) with no external tool.

Like :mod:`gseek.ispcr`, this is arithmetic on sequences: it runs inline on
the standard library (gseek's zero-dependency rule), needs no tool, no index
and no subprocess.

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

from .api import (
    PairwiseResult,
    pairwise_align,
    pairwise_backend,
    pairwise_fasta,
)
from .core import MODES, PAIRWISE_SCHEMA, edit_distance

__all__ = [
    "MODES",
    "PAIRWISE_SCHEMA",
    "PairwiseResult",
    "edit_distance",
    "pairwise_align",
    "pairwise_backend",
    "pairwise_fasta",
]
