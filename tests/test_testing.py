"""gseek.testing: golden fixtures, declarative field parity, consumer formula libraries."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest

from gseek import testing
from gseek.model import AlignmentRecord, DistanceRecord
from gseek.types import Strand


def _rec(**over: Any) -> AlignmentRecord:
    base: dict[str, Any] = {
        "query_id": "q1",
        "target_id": "t1",
        "identity": 100.0,
        "aligned_length": 300,
        "matches": 300,
        "query_length": 300,
        "target_length": 600,
        "query_start": 0,
        "query_end": 300,
        "target_start": 100,
        "target_end": 400,
        "strand": Strand.PLUS,
        "mapq": 60,
        "tags": {"identity_method": "paf_nm", "NM": "0"},
    }
    base.update(over)
    return AlignmentRecord(**base)


# ---------------------------------------------------------------------------
# Golden fixtures with provenance
# ---------------------------------------------------------------------------


def test_write_and_read_fixture_round_trip_with_provenance(tmp_path: Path) -> None:
    path = testing.write_fixture(
        tmp_path / "out.tsv",
        ["a\tb", "c\td"],
        tool="blastn",
        version="2.17.0",
        command="blastn -query q.fa ...",
    )
    assert testing.read_fixture(path) == ["a\tb", "c\td"]
    provenance = testing.fixture_provenance(path)
    assert provenance == {
        "tool": "blastn",
        "version": "2.17.0",
        "command": "blastn -query q.fa ...",
    }


def test_read_fixture_strips_only_the_provenance_header(tmp_path: Path) -> None:
    path = tmp_path / "paf"
    path.write_text(
        '# gseek-fixture: {"tool": "minimap2"}\n# ordinary comment\nq1\tt1\n', encoding="utf-8"
    )
    assert testing.read_fixture(path) == ["# ordinary comment", "q1\tt1"]
    assert testing.fixture_provenance(path) == {"tool": "minimap2"}


def test_provenance_is_none_without_header(tmp_path: Path) -> None:
    path = tmp_path / "plain"
    path.write_text("x\n", encoding="utf-8")
    assert testing.fixture_provenance(path) is None
    assert testing.read_fixture(path) == ["x"]


# ---------------------------------------------------------------------------
# Declarative field parity
# ---------------------------------------------------------------------------


def test_compare_records_matches_within_tolerance() -> None:
    fields = (
        testing.FieldSpec("query_id", lambda r: r.query_id),
        testing.FieldSpec("identity", lambda r: r.identity, tol=1e-6),
        testing.FieldSpec("target_coverage", lambda r: r.target_coverage, tol=1e-9),
    )
    expected = [
        {
            "query_id": "q1",
            "target_id": "t1",
            "query_start": 0,
            "target_start": 100,
            "identity": 100.0,
            "target_coverage": 0.5,
        },
    ]
    report = testing.compare_records([_rec()], expected, fields=fields)
    assert report.ok and report.matched == 1
    report.assert_ok()  # no raise


def test_compare_records_reports_field_diffs_with_key() -> None:
    fields = (testing.FieldSpec("identity", lambda r: r.identity, tol=1e-6),)
    report = testing.compare_records(
        [_rec(identity=99.0)],
        [
            {
                "query_id": "q1",
                "target_id": "t1",
                "query_start": 0,
                "target_start": 100,
                "identity": 100.0,
            }
        ],
        fields=fields,
    )
    assert not report.ok
    (diff,) = report.diffs
    assert diff.field == "identity" and diff.expected == 100.0 and diff.actual == 99.0
    assert diff.key == ("q1", "t1", 0, 100)  # default key: query, target, starts
    with pytest.raises(AssertionError, match="identity"):
        report.assert_ok()


def test_compare_records_reports_missing_and_unexpected() -> None:
    fields = (testing.FieldSpec("query_id", lambda r: r.query_id),)
    report = testing.compare_records(
        [_rec()],
        [{"query_id": "zzz", "target_id": "t1", "query_start": 0, "target_start": 100}],
        fields=fields,
    )
    assert report.missing and report.unexpected
    assert not report.ok


def test_custom_key_and_strand_normalisation() -> None:
    fields = (
        testing.FieldSpec("strand", lambda r: r.strand),
        testing.FieldSpec("query_id", lambda r: r.query_id),
    )
    expected = [{"query_id": "q1", "strand": "+"}]
    report = testing.compare_records([_rec()], expected, fields=fields, key_fields=("query_id",))
    assert report.ok  # Strand.PLUS compares equal to "+"


def test_compare_records_ignores_order() -> None:
    fields = (testing.FieldSpec("query_id", lambda r: r.query_id),)
    records = [_rec(query_id="b", target_id="t"), _rec(query_id="a", target_id="t")]
    expected = [{"query_id": "a", "target_id": "t"}, {"query_id": "b", "target_id": "t"}]
    assert testing.compare_records(records, expected, fields=fields, key_fields=("query_id",)).ok


def test_summary_names_the_first_diff() -> None:
    fields = (testing.FieldSpec("identity", lambda r: r.identity),)
    report = testing.compare_records(
        [_rec(identity=97.5)],
        [
            {
                "query_id": "q1",
                "target_id": "t1",
                "query_start": 0,
                "target_start": 100,
                "identity": 98.0,
            }
        ],
        fields=fields,
    )
    text = report.summary()
    assert "identity" in text and "97.5" in text and "98.0" in text


def test_to_golden_emits_expected_rows() -> None:
    fields = (
        testing.FieldSpec("query_id", lambda r: r.query_id),
        testing.FieldSpec("strand", lambda r: r.strand),
        testing.FieldSpec("target_coverage", lambda r: r.target_coverage),
    )
    rows = testing.to_golden([_rec()], fields=fields)
    assert rows == [{"query_id": "q1", "strand": "+", "target_coverage": 0.5}]
    # round-trips through compare_records unchanged
    assert testing.compare_records([_rec()], rows, fields=fields, key_fields=("query_id",)).ok


def test_distance_records_compare_too() -> None:
    rec = DistanceRecord(query_id="q", reference_id="r", ani=98.5, aligned_fraction=0.9)
    fields = (
        testing.FieldSpec("reference_id", lambda r: r.reference_id),
        testing.FieldSpec("ani", lambda r: r.ani, tol=1e-6),
    )
    report = testing.compare_records(
        [rec],
        [{"query_id": "q", "reference_id": "r", "ani": 98.5}],
        fields=fields,
        key_fields=("query_id", "reference_id"),
    )
    assert report.ok


# ---------------------------------------------------------------------------
# Consumer formula libraries
# ---------------------------------------------------------------------------


def test_gside_blast_formula_is_aligned_over_length() -> None:
    fields = {f.name: f for f in testing.gside_blast_fields()}
    rec = _rec(aligned_length=150, query_length=300, target_length=600)
    assert fields["identity"].get(rec) == 100.0
    assert fields["query_coverage"].get(rec) == pytest.approx(50.0)  # 100*150/300
    assert fields["target_coverage"].get(rec) == pytest.approx(25.0)  # 100*150/600
    assert fields["strand"].get(rec) == "+"


def test_gside_paf_formula_is_matches_over_alen() -> None:
    fields = {f.name: f for f in testing.gside_paf_fields()}
    rec = _rec(matches=290, aligned_length=300, identity=96.0)
    assert fields["identity"].get(rec) == pytest.approx(100 * 290 / 300)


def test_gspec_formulas_are_nm_first() -> None:
    blast = {f.name: f for f in testing.gspec_blast_fields()}
    rec = _rec(query_start=10, query_end=20, target_start=5, target_end=15)
    assert blast["query_start"].get(rec) == 10  # already 0-based in gseek
    paf = {f.name: f for f in testing.gspec_paf_fields()}
    nm_rec = _rec(aligned_length=300, tags={"NM": "6", "identity_method": "paf_nm"})
    assert paf["identity"].get(nm_rec) == pytest.approx(100 * (300 - 6) / 300)


def test_gmlst_formulas() -> None:
    paf = {f.name: f for f in testing.gmlst_paf_fields()}
    rec = _rec(matches=294, tags={"NM": "6"})
    assert paf["identity"].get(rec) == pytest.approx(100 * 294 / (294 + 6))
    blast = {f.name: f for f in testing.gmlst_blast_fields()}
    rec = _rec(aligned_length=150, query_length=300)
    assert blast["coverage"].get(rec) == pytest.approx(0.5)  # alen/qlen, a fraction
    kma = {f.name: f for f in testing.gmlst_kma_fields()}
    rec = _rec(identity=99.5, target_coverage=0.98)
    assert kma["identity"].get(rec) == 99.5 and kma["coverage"].get(rec) == pytest.approx(0.98)
    mummer = {f.name: f for f in testing.gmlst_mummer_fields()}
    assert mummer["identity"].get(rec) == 99.5


def test_every_library_includes_a_record_key() -> None:
    for library in (
        testing.gside_blast_fields,
        testing.gside_paf_fields,
        testing.gspec_blast_fields,
        testing.gspec_paf_fields,
        testing.gmlst_blast_fields,
        testing.gmlst_paf_fields,
        testing.gmlst_kma_fields,
        testing.gmlst_mummer_fields,
    ):
        names = {f.name for f in library()}
        assert {"query_id", "target_id"} <= names, library


# ---------------------------------------------------------------------------
# Shadow parity (two callables)
# ---------------------------------------------------------------------------


def test_shadow_compares_legacy_rows_against_gseek_records() -> None:
    fields = testing.gside_blast_fields()
    legacy_row = {
        "query_id": "q1",
        "target_id": "t1",
        "query_start": 0,
        "target_start": 100,
        "identity": 100.0,
        "query_coverage": 100.0,
        "target_coverage": 50.0,
        "strand": "+",
    }
    assert testing.shadow(lambda: [legacy_row], lambda: [_rec()], fields=fields).ok
    drifted = dict(legacy_row, identity=99.0)
    report = testing.shadow(lambda: [drifted], lambda: [_rec()], fields=fields)
    assert not report.ok and report.diffs[0].field == "identity"
