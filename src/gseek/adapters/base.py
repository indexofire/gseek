"""Small parsing helpers shared by concrete adapters.

No adapter-specific policy lives here: just tab/tag splitting, CIGAR arithmetic,
and nucleotide helpers. These helpers are intentionally pure and
unit-testable without external tools.
"""

from __future__ import annotations

from .base_helpers import (
    NumericParam,
    check_numeric_params,
    check_pattern_param,
    finite_float,
    float_or_none,
    iter_data_lines,
    parse_sam_tags,
    parse_tag_fields,
    result_lines,
    split_tab,
)
from .sam_common import (
    SAM_CARRIED_TAGS,
    CigarStats,
    alignment_record_context,
    blast_strand,
    identity_from_nm,
    parse_cigar,
    record_sq_header,
    sam_lines,
)
from .sam_parse import parse_sam_alignments

__all__ = [
    "SAM_CARRIED_TAGS",
    "CigarStats",
    "NumericParam",
    "alignment_record_context",
    "blast_strand",
    "check_numeric_params",
    "check_pattern_param",
    "finite_float",
    "float_or_none",
    "identity_from_nm",
    "iter_data_lines",
    "parse_cigar",
    "parse_sam_alignments",
    "parse_sam_tags",
    "parse_tag_fields",
    "record_sq_header",
    "result_lines",
    "sam_lines",
    "split_tab",
]
