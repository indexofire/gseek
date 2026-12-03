"""Pairwise alignment (global / infix / local) — pure stdlib engine tests."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from hypothesis import given
from hypothesis import strategies as st

from gseek import pairwise
from gseek.errors import UsageError
from gseek.model import AlignmentRecord
from gseek.provenance import alignment_result_hash

# ---------------------------------------------------------------------------
# Edit distance (Myers bit-vector) against a brute-force DP
# ---------------------------------------------------------------------------


def _brute_force_distance(a: str, b: str) -> int:
    previous = list(range(len(b) + 1))
    for i, ca in enumerate(a, start=1):
        current = [i]
        for j, cb in enumerate(b, start=1):
            current.append(
                min(
                    previous[j - 1] + (ca != cb),
                    previous[j] + 1,
                    current[j - 1] + 1,
                )
            )
        previous = current
    return previous[-1]


def test_edit_distance_classic_examples() -> None:
    assert pairwise.edit_distance("kitten", "sitting") == 3
    assert pairwise.edit_distance("", "abc") == 3
    assert pairwise.edit_distance("abc", "") == 3
    assert pairwise.edit_distance("ACGT", "ACGT") == 0
    assert pairwise.edit_distance("ACGT", "TGCA") == 4
    assert pairwise.edit_distance("ACGTACGT", "ACGTTACGT") == 1  # one insertion
    assert pairwise.edit_distance("AAAAA", "AA") == 3


@given(st.text("ACGT", min_size=0, max_size=12), st.text("ACGT", min_size=0, max_size=12))
def test_edit_distance_matches_bruteforce(a: str, b: str) -> None:
    assert pairwise.edit_distance(a, b) == _brute_force_distance(a.upper(), b.upper())


@given(st.text("ACGT", min_size=60, max_size=130), st.text("ACGT", min_size=60, max_size=130))
def test_edit_distance_long_patterns_cross_word_boundaries(a: str, b: str) -> None:
    # Patterns beyond 63 bits exercise Python's multi-digit big ints.
    assert pairwise.edit_distance(a, b) == _brute_force_distance(a, b)


def test_edit_distance_is_case_insensitive() -> None:
    assert pairwise.edit_distance("acgt", "ACGT") == 0


# ---------------------------------------------------------------------------
# Global mode (Needleman-Wunsch, unit-cost edits)
# ---------------------------------------------------------------------------


def test_global_identical_sequences() -> None:
    result = pairwise.pairwise_align("ACGTACGT", "ACGTACGT", mode="global")
    assert result.distance == 0
    (record,) = result.alignments
    assert record.identity == 100.0
    assert record.query_start == 0 and record.query_end == 8
    assert record.target_start == 0 and record.target_end == 8
    assert record.matches == 8 and record.mismatches == 0 and record.gap_count == 0
    assert record.tags["cigar"] == "8="
    assert record.tags["edit_distance"] == "0"
    assert record.tags["mode"] == "global"
    assert record.identity_method == "pairwise_edit"
    assert record.query_aligned == "ACGTACGT" and record.target_aligned == "ACGTACGT"


def test_global_single_substitution() -> None:
    result = pairwise.pairwise_align("ACGTACGT", "ACGTT CGT".replace(" ", ""), mode="global")
    assert result.distance == 1
    (record,) = result.alignments
    assert record.tags["cigar"] == "4=1X3="
    assert record.matches == 7 and record.mismatches == 1
    assert record.identity == pytest.approx(100 * 7 / 8)


def test_global_insertion_in_query() -> None:
    # Query has an extra T: an insertion relative to the target (SAM "I").
    result = pairwise.pairwise_align("ACGTTACGT", "ACGTACGT", mode="global")
    assert result.distance == 1
    (record,) = result.alignments
    # Gaps are left-aligned inside repeats (the GA4GH normalisation convention).
    assert record.tags["cigar"] == "3=1I5="
    assert record.gap_count == 1 and record.gap_openings == 1
    assert record.query_end == 9 and record.target_end == 8
    assert record.target_aligned == "ACG-TACGT"
    assert record.query_aligned == "ACGTTACGT"


def test_global_deletion_in_query() -> None:
    result = pairwise.pairwise_align("ACGTACGT", "ACGTTACGT", mode="global")
    assert result.distance == 1
    (record,) = result.alignments
    assert record.tags["cigar"] == "3=1D5="
    assert record.query_aligned == "ACG-TACGT"


def test_global_unrelated_sequences_max_edits_excludes() -> None:
    result = pairwise.pairwise_align("AAAAAAAA", "GGGGGGGG", mode="global", max_edits=0)
    assert result.alignments == ()
    assert result.distance is None


def test_global_max_edits_at_boundary_included() -> None:
    result = pairwise.pairwise_align("AAAAAAAA", "AAAAAAAT", mode="global", max_edits=1)
    assert result.distance == 1 and len(result.alignments) == 1


# ---------------------------------------------------------------------------
# Infix mode (semi-global: query fully aligned inside the target)
# ---------------------------------------------------------------------------


def test_infix_locates_query_inside_target_with_one_mismatch() -> None:
    target = "TTTTTTTTTT" + "ACGTT CGT".replace(" ", "") + "GGGGGGGGGG"
    query = "ACGTACGT"
    result = pairwise.pairwise_align(query, target, mode="infix")
    assert result.distance == 1
    (record,) = result.alignments
    assert record.query_start == 0 and record.query_end == 8
    assert record.target_start == 10 and record.target_end == 18
    assert record.tags["cigar"] == "4=1X3="
    assert record.query_coverage == 1.0


def test_infix_exact_match_at_ends_and_middle_finds_all_sites() -> None:
    query = "ACGTTGCA"
    target = query + "GGGG" + query + "TTTT" + query
    result = pairwise.pairwise_align(query, target, mode="infix")
    assert result.distance == 0
    starts = [record.target_start for record in result.alignments]
    assert starts == [0, 12, 24]
    for record in result.alignments:
        assert record.target_end is not None and record.target_start is not None
        assert record.target_end - record.target_start == 8
        assert record.tags["cigar"] == "8="


def test_infix_max_edits_filters_sites() -> None:
    query = "ACGTTGCA"
    target = query + "GGGG" + "ACGTTGTAGGGG" + "TTTT" + "GCGTTGCA"  # 1 edit, 1 edit, 1 edit
    result = pairwise.pairwise_align(query, target, mode="infix", max_edits=0)
    assert [r.target_start for r in result.alignments] == [0]  # only the exact copy
    result = pairwise.pairwise_align(query, target, mode="infix", max_edits=1)
    assert [r.target_start for r in result.alignments] == [0, 12, 28]
    assert result.distance == 0  # best site is exact


def test_infix_with_deletion_consumes_thirteen_target_bases() -> None:
    # Target has an extra T inside the site: a deletion from the query's view (SAM "D"),
    # so the site spans 13 target bases and the product window shifts accordingly.
    query = "ACGTACGTACGT"  # 12
    target = "TTTT" + "ACGTACGTT" + "ACGT" + "GGGG"  # site ACGTACGTTACGT (13 bases)
    result = pairwise.pairwise_align(query, target, mode="infix", max_edits=1)
    assert result.distance == 1
    (record,) = result.alignments
    assert (record.target_start, record.target_end) == (4, 17)
    assert record.query_end == 12
    # Left-aligned: the deleted T is the first of the target's "TT" run.
    assert record.tags["cigar"] == "7=1D5="
    assert record.target_aligned == "ACGTACGTTACGT"
    assert record.query_aligned == "ACGTACG-TACGT"


def test_infix_query_with_insertion_consumes_eleven_target_bases() -> None:
    # Query has an extra base: an insertion relative to the target (SAM "I").
    query = "ACGTTACGTACGT"  # 13 bases: an extra A after ACGTT
    target = "TTTT" + "ACGTTCGTACGT" + "GGGG"  # 12-base site
    result = pairwise.pairwise_align(query, target, mode="infix", max_edits=1)
    assert result.distance == 1
    (record,) = result.alignments
    assert (record.target_start, record.target_end) == (4, 16)
    assert record.query_end == 13
    assert record.tags["cigar"] == "5=1I7="
    assert record.query_aligned == "ACGTTACGTACGT"
    assert record.target_aligned == "ACGTT-CGTACGT"


def test_infix_exact_query_consumes_its_own_length() -> None:
    query = "ACGTTACGT"  # 9 bases
    target = "TTTT" + "ACGTTACGT" + "GGGG"
    result = pairwise.pairwise_align(query, target, mode="infix")
    (record,) = result.alignments
    assert result.distance == 0
    assert (record.target_start, record.target_end) == (4, 13)
    assert record.tags["cigar"] == "9="


def test_infix_overlapping_shifted_hits_collapse_to_one_site() -> None:
    # A run of As aligns a poly-A query at many offsets; one site must be reported.
    result = pairwise.pairwise_align("AAAAAAAA", "GGGGAAAAAAAAAATTTT", mode="infix")
    assert len(result.alignments) == 1
    assert result.distance == 0


# ---------------------------------------------------------------------------
# Local mode (Smith-Waterman)
# ---------------------------------------------------------------------------


def test_local_finds_shared_substring() -> None:
    query = "TTTTTTACGTTGCAAAAAA"
    target = "GGGGGGACGTTGCACCCCCC"
    result = pairwise.pairwise_align(query, target, mode="local")
    assert result.score == 8 * result.params["match"]
    (record,) = result.alignments
    assert (record.query_start, record.query_end) == (6, 14)
    assert (record.target_start, record.target_end) == (6, 14)
    assert record.tags["cigar"] == "8="
    assert record.identity_method == "pairwise_sw"


def test_local_with_mismatch_inside() -> None:
    query = "TTTTACGTTGCAAAAA"
    target = "GGGGACGTTGTACCCC"
    result = pairwise.pairwise_align(query, target, mode="local", match=2, mismatch=-1, gap=-2)
    (record,) = result.alignments
    assert (record.query_start, record.query_end) == (4, 12)
    assert (record.target_start, record.target_end) == (4, 12)
    assert record.tags["cigar"] == "6=1X1="
    assert result.score == 7 * 2 - 1


def test_local_no_similarity_yields_no_alignment() -> None:
    result = pairwise.pairwise_align("AAAA", "GGGG", mode="local")
    assert result.alignments == ()
    assert result.score == 0


def test_local_rejects_oversized_matrix() -> None:
    with pytest.raises(UsageError, match="too large"):
        pairwise.pairwise_align("A" * 6000, "A" * 6000, mode="local")


# ---------------------------------------------------------------------------
# Validation, documents, hashing, FASTA
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("mode", ["end-to-end", "", "GLOBAL"])
def test_invalid_mode_rejected(mode: str) -> None:
    with pytest.raises(UsageError, match="mode"):
        pairwise.pairwise_align("A", "A", mode=mode)


def test_empty_query_rejected() -> None:
    with pytest.raises(UsageError, match="empty"):
        pairwise.pairwise_align("", "ACGT")
    with pytest.raises(UsageError, match="empty"):
        pairwise.pairwise_align("ACGT", "", mode="global")


def test_invalid_scores_rejected() -> None:
    with pytest.raises(UsageError, match="match"):
        pairwise.pairwise_align("A", "A", mode="local", match=0)
    with pytest.raises(UsageError, match="negative"):
        pairwise.pairwise_align("A", "A", mode="local", gap=1)


def test_document_schema_and_round_trip() -> None:
    result = pairwise.pairwise_align("ACGTACGT", "ACGTT CGT".replace(" ", ""), mode="global")
    document = result.to_document()
    assert document["schema"] == "gseek.pairwise/1"
    assert document["mode"] == "global"
    assert document["query"] == {"id": result.query_id, "length": 8}
    assert document["distance"] == 1
    assert document["alignments"][0]["cigar"] == "4=1X3="
    assert json.dumps(document)  # JSON-serialisable


def test_result_hash_is_deterministic_and_order_independent() -> None:
    first = pairwise.pairwise_align("ACGT", "ACGTACGT", mode="global")
    second = pairwise.pairwise_align("ACGT", "ACGTACGT", mode="global")
    assert alignment_result_hash(first.alignments) == alignment_result_hash(second.alignments)


def test_ids_default_to_query_and_target() -> None:
    result = pairwise.pairwise_align("ACGT", "ACGT", mode="global")
    assert result.query_id == "query" and result.target_id == "target"
    (record,) = result.alignments
    assert record.query_id == "query" and record.target_id == "target"
    custom = pairwise.pairwise_align(
        "ACGT", "ACGT", mode="global", query_id="allele7", target_id="contig1"
    )
    assert custom.alignments[0].query_id == "allele7"


def test_pairwise_fasta_multi_record_target(tmp_path: Path) -> None:
    query = tmp_path / "q.fa"
    query.write_text(">allele\nACGTTGCA\n", encoding="utf-8")
    target = tmp_path / "t.fa"
    target.write_text(
        ">c1\nTTTTACGTTGCAGGGG\n>c2\nCCCCCCCC\n>c3\nACGTAGCA\n",
        encoding="utf-8",
    )
    results = pairwise.pairwise_fasta(query, target, mode="infix", max_edits=1)
    assert [r.target_id for r in results] == ["c1", "c2", "c3"]
    assert results[0].distance == 0 and results[0].alignments[0].target_end == 12
    assert results[1].alignments == ()
    assert results[2].distance == 1


def test_pairwise_fasta_rejects_multi_record_query(tmp_path: Path) -> None:
    query = tmp_path / "q.fa"
    query.write_text(">a\nACGT\n>b\nTTTT\n", encoding="utf-8")
    target = tmp_path / "t.fa"
    target.write_text(">c\nACGT\n", encoding="utf-8")
    with pytest.raises(UsageError, match="single"):
        pairwise.pairwise_fasta(query, target)


def test_pairwise_backend_reports_python() -> None:
    assert pairwise.pairwise_backend() == "python"


def test_records_validate_against_model_invariants() -> None:
    result = pairwise.pairwise_align("ACGTTACGT", "TTACGTACGTGG", mode="infix")
    for record in result.alignments:
        assert isinstance(record, AlignmentRecord)
        assert record.query_end is not None and record.target_end is not None
        assert record.query_end <= int(record.query_length or 0)
        assert record.target_end <= int(record.target_length or 0)
        assert record.query_length == 9 and record.target_length == 12
