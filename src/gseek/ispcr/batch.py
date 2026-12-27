"""Multi-query batch result view for in-silico PCR."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from gseek.version import __version__

from .models import (
    DEFAULT_MAX_EDITS,
    DEFAULT_MAX_MISMATCHES,
    ISPCR_SCHEMA,
    IspcrResult,
    PrimerPair,
    _params_document,
    _primer_document,
)


@dataclass(frozen=True, slots=True)
class IspcrBatch:
    """Several queries screened against one primer set (convenience view)."""

    primers: tuple[PrimerPair, ...]
    results: tuple[IspcrResult, ...] = field(default_factory=tuple)
    max_mismatches: int = DEFAULT_MAX_MISMATCHES
    max_edits: int = DEFAULT_MAX_EDITS
    #: Run-wide product-size overrides; ``None`` keeps each pair's window.
    min_size: int | None = None
    max_size: int | None = None
    engine: str = "python"
    schema: str = ISPCR_SCHEMA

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
        positive = {amplicon.pair for result in self.results for amplicon in result.amplicons}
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
            "files": files,
            "summary": {
                "pairs_tested": len(self.primers),
                "pairs_positive": len(positive),
            },
        }
