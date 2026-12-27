"""Rust accelerator discovery, fallback coverage, and seed accounting."""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any

_FAST_MODULE: Any = None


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
