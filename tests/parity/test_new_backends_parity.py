"""Declarative parity for the backends added after the first audit, via gseek.testing.

Each golden file carries a provenance header (tool, version, command) and one
JSON row per record; ``compare_records`` lines gseek records up with those
rows using the consumer formula libraries, so a parser regression names the
drifting field instead of failing an anonymous ``assert approx``.
"""

from __future__ import annotations

import json
from pathlib import Path

from gseek import testing
from gseek.adapter import AlignPlan, AlignRequest, DistanceRequest, ParseContext
from gseek.adapters.bowtie2 import Bowtie2Adapter
from gseek.adapters.diamond import DiamondAdapter
from gseek.adapters.fastani import FastaniAdapter
from gseek.model import DistanceRecord

_FIXTURES = Path(__file__).parent.parent / "fixtures"
_GOLDEN = Path(__file__).parent / "golden"

_ANI_FIELDS = (
    testing.FieldSpec("query_id", lambda r: r.query_id),
    testing.FieldSpec("reference_id", lambda r: r.reference_id),
    testing.FieldSpec("ani", lambda r: r.ani, tol=1e-6),
    testing.FieldSpec("aligned_fraction", lambda r: r.aligned_fraction, tol=1e-9),
    testing.FieldSpec("metric", lambda r: r.metric),
)
_ANI_KEY = ("query_id", "reference_id")


def _load(name: str) -> list[dict]:
    path = _GOLDEN / name
    provenance = testing.fixture_provenance(path)
    assert provenance and provenance.get("tool"), f"{name} lacks provenance"
    return [json.loads(line) for line in testing.read_fixture(path) if line.strip()]


def _align_records(adapter, fixture: Path, tmp_path: Path, params: dict | None = None) -> list:
    (tmp_path / "q.fq").write_text("@r\nACGT\n+\nIIII\n", encoding="utf-8")
    (tmp_path / "t.fa").write_text(">t\nACGT\n", encoding="utf-8")
    request = AlignRequest(
        query=(tmp_path / "q.fq",), target=(tmp_path / "t.fa",), params=params or {}
    )
    ctx = ParseContext(
        request=request,
        plan=AlignPlan(commands=(), stream=False, result_files=(fixture,)),
        workspace=tmp_path,
    )
    return list(adapter.parse_align(ctx))


def test_diamond_blastp_golden(tmp_path: Path) -> None:
    records = _align_records(DiamondAdapter(), _FIXTURES / "diamond" / "blastp.tsv", tmp_path)
    # DIAMOND is BLAST-shaped: gside's aligned_length/length coverage applies.
    report = testing.compare_records(
        records, _load("diamond_blastp.json"), fields=testing.gside_blast_fields()
    )
    report.assert_ok("diamond blastp vs golden")


def test_diamond_blastx_golden_keeps_nucleotide_query_coordinates(tmp_path: Path) -> None:
    records = _align_records(
        DiamondAdapter(), _FIXTURES / "diamond" / "blastx.tsv", tmp_path, params={"task": "blastx"}
    )
    report = testing.compare_records(
        records, _load("diamond_blastx.json"), fields=testing.gside_blast_fields()
    )
    report.assert_ok("diamond blastx vs golden")


def test_bowtie2_sam_golden(tmp_path: Path) -> None:
    records = _align_records(Bowtie2Adapter(), _FIXTURES / "bowtie2" / "unpaired.sam", tmp_path)
    report = testing.compare_records(
        records, _load("bowtie2_unpaired.json"), fields=testing.gside_blast_fields()
    )
    report.assert_ok("bowtie2 vs golden")
    # Records regenerate the golden rows exactly (capture side of the workflow).
    assert testing.to_golden(records, fields=testing.gside_blast_fields()) == _load(
        "bowtie2_unpaired.json"
    )


def test_bowtie2_local_secondary_golden(tmp_path: Path) -> None:
    records = _align_records(
        Bowtie2Adapter(),
        _FIXTURES / "bowtie2" / "local_k5.sam",
        tmp_path,
        params={"secondary": "all"},
    )
    fields = (
        *testing.gside_blast_fields(),
        testing.FieldSpec("is_primary", lambda r: r.is_primary),
    )
    # Same read maps to several loci: the default key (query, target, starts) still separates them.
    report = testing.compare_records(records, _load("bowtie2_local_k5.json"), fields=fields)
    report.assert_ok("bowtie2 local -k 5 vs golden")


def test_fastani_golden(tmp_path: Path) -> None:
    fixture = _FIXTURES / "fastani" / "all.txt"
    (tmp_path / "q.fna").write_text(">q\nACGT\n", encoding="utf-8")
    (tmp_path / "r.fna").write_text(">r\nACGT\n", encoding="utf-8")
    ctx = ParseContext(
        request=DistanceRequest(query=(tmp_path / "q.fna",), reference=(tmp_path / "r.fna",)),
        plan=AlignPlan(commands=(), stream=False, result_files=(fixture,)),
        workspace=tmp_path,
    )
    records: list[DistanceRecord] = list(FastaniAdapter().parse_distance(ctx))
    report = testing.compare_records(
        records, _load("fastani_all.json"), fields=_ANI_FIELDS, key_fields=_ANI_KEY
    )
    report.assert_ok("fastani vs golden")
    assert testing.to_golden(records, fields=_ANI_FIELDS) == _load("fastani_all.json")


def test_golden_files_carry_tool_and_version() -> None:
    for name in ("diamond_blastp.json", "bowtie2_unpaired.json", "fastani_all.json"):
        provenance = testing.fixture_provenance(_GOLDEN / name)
        assert provenance is not None and provenance.get("tool") and provenance.get("version"), name


def test_detects_a_parser_regression_by_field(tmp_path: Path) -> None:
    # Sanity-check the tooling itself: a drifted non-key field is reported as
    # a field diff naming the field; a shifted key column shows up as a
    # missing/unexpected pair instead of being silently tolerated.
    records = _align_records(Bowtie2Adapter(), _FIXTURES / "bowtie2" / "unpaired.sam", tmp_path)
    rows = _load("bowtie2_unpaired.json")
    drifted = [dict(row) for row in rows]
    drifted[0]["identity"] = float(drifted[0]["identity"]) - 0.5
    report = testing.compare_records(records, drifted, fields=testing.gside_blast_fields())
    assert not report.ok
    assert any(diff.field == "identity" for diff in report.diffs)
    assert "identity" in report.summary()

    shifted = [dict(row) for row in rows]
    shifted[0]["target_start"] = int(shifted[0]["target_start"]) + 1
    report = testing.compare_records(records, shifted, fields=testing.gside_blast_fields())
    assert report.missing and report.unexpected and not report.diffs


def test_pytest_approx_free_fixture_write(tmp_path: Path) -> None:
    path = testing.write_fixture(
        tmp_path / "g.json", ['{"a": 1}'], tool="fake", version="0", command="fake -x"
    )
    assert testing.read_fixture(path) == ['{"a": 1}']
    provenance = testing.fixture_provenance(path)
    assert provenance is not None and provenance["command"] == "fake -x"
