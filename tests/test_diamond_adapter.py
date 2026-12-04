"""DIAMOND adapter: spec, planning, golden parsing, normalization, index."""

from __future__ import annotations

from pathlib import Path

import pytest

from gseek.adapter import (
    AlignPlan,
    AlignRequest,
    IndexRequest,
    ParseContext,
    PlanContext,
)
from gseek.adapters.diamond import DiamondAdapter
from gseek.errors import ParseError, UnsupportedFeatureError
from gseek.model import AlignmentRecord, IndexRef
from gseek.types import IndexScope, InputKind, Molecule, OutputKind, Strand

FIXTURES = Path(__file__).parent / "fixtures" / "diamond"


def _targets(tmp_path: Path) -> Path:
    path = tmp_path / "targets.faa"
    path.write_text(">refA\nMKVLAAALLA\n>refB\nMQRSTVWYNN\n", encoding="utf-8")
    return path


def _query(tmp_path: Path, name: str = "query.faa") -> Path:
    path = tmp_path / name
    path.write_text(">q1\nMKVLAAALLA\n", encoding="utf-8")
    return path


def _index() -> IndexRef:
    return IndexRef(
        key="4" * 64,
        adapter="diamond",
        adapter_version="1",
        entry="targets",
        source_sha256="5" * 64,
    )


def _plan(result: Path | None = None) -> AlignPlan:
    return AlignPlan(
        commands=(),
        stream=False,
        result_files=(result,) if result is not None else (),
    )


def _parse(
    lines: list[str] | None,
    *,
    tmp_path: Path,
    params: dict | None = None,
    query_kind: InputKind | None = None,
    result_file: Path | None = None,
) -> list[AlignmentRecord]:
    query = _query(tmp_path)
    request = AlignRequest(
        query=(query,),
        target=(_targets(tmp_path),),
        params=params or {},
    )
    ctx = ParseContext(
        request=request,
        plan=_plan(result_file),
        workspace=tmp_path,
        index=_index(),
    )
    if lines is not None:
        result_file = tmp_path / "synthetic.tsv"
        result_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
        ctx = ParseContext(
            request=request,  # type: ignore[arg-type]
            plan=_plan(result_file),
            workspace=tmp_path,
            index=_index(),
        )
    return list(DiamondAdapter().parse_align(ctx))


# ---------------------------------------------------------------------------
# 1. BackendSpec
# ---------------------------------------------------------------------------


def test_spec_declares_diamond_capabilities() -> None:
    spec = DiamondAdapter.spec
    assert spec.name == "diamond"
    assert spec.family == "diamond"
    assert spec.capabilities.inputs == frozenset({InputKind.FASTA})
    assert spec.capabilities.outputs == frozenset({OutputKind.ALIGNMENT})
    assert spec.capabilities.molecule == frozenset({Molecule.DNA, Molecule.PROTEIN})
    assert spec.capabilities.index_scope is IndexScope.TARGET
    assert spec.capabilities.paired is False
    assert spec.capabilities.streaming is False
    assert spec.capabilities.threads is True


def test_spec_tool_requirement_pins_version() -> None:
    (requirement,) = DiamondAdapter.spec.tools
    assert requirement.binary == "diamond"
    assert requirement.version_args == ("version",)
    assert requirement.min_version == (2, 1, 0)
    assert not requirement.optional
    assert requirement.hint


def test_version_pattern_matches_real_output() -> None:
    import re

    pattern = DiamondAdapter.spec.tools[0].version_pattern
    assert pattern is not None
    match = re.search(pattern, "diamond version 2.2.9\n")
    assert match and match.groups() == ("2", "2", "9")


# ---------------------------------------------------------------------------
# 2. Command planning
# ---------------------------------------------------------------------------


def test_plan_index_builds_protein_database(tmp_path: Path) -> None:
    targets = _targets(tmp_path)
    plan = DiamondAdapter().plan_index(
        IndexRequest(target=(targets,)),
        PlanContext(workspace=tmp_path / "idx", index_dir=tmp_path / "idx"),
    )
    (command,) = plan.commands
    argv = list(command.argv)
    assert argv[:3] == ["diamond", "makedb", "--in"]
    assert argv[argv.index("--in") + 1].endswith("targets.fasta")
    assert argv[argv.index("-d") + 1].endswith("targets")
    assert argv[argv.index("-d") + 1].startswith(str(tmp_path / "idx"))
    assert plan.entry == "targets"
    assert plan.artifacts == ("targets.dmnd",)


def test_plan_align_blastp_default_argv(tmp_path: Path) -> None:
    query = _query(tmp_path)
    plan = DiamondAdapter().plan_align(
        AlignRequest(query=(query,), target=(_targets(tmp_path),), threads=4),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    assert plan.stream is False
    (command,) = plan.commands
    argv = list(command.argv)
    assert argv[:2] == ["diamond", "blastp"]
    assert argv[argv.index("-q") + 1] == str(query.resolve())
    assert argv[argv.index("-d") + 1] == str(tmp_path / "idx" / "targets")
    assert argv[argv.index("-p") + 1] == "4"
    assert "-o" in argv
    # DIAMOND wants the column names as separate tokens after "6".
    format_index = argv.index("-f")
    assert argv[format_index + 1] == "6"
    assert tuple(argv[format_index + 2 : format_index + 2 + 15]) == (
        "qseqid",
        "sseqid",
        "pident",
        "length",
        "mismatch",
        "gapopen",
        "qstart",
        "qend",
        "sstart",
        "send",
        "evalue",
        "bitscore",
        "qlen",
        "slen",
        "gaps",
    )
    (result_file,) = plan.result_files
    assert result_file.name == "diamond.tsv"
    assert str(result_file) == argv[argv.index("-o") + 1]


def test_plan_align_blastx_uses_dna_query_and_same_db(tmp_path: Path) -> None:
    query = tmp_path / "reads.fna"
    query.write_text(">q\nATGAAAGTTCTT\n", encoding="utf-8")
    plan = DiamondAdapter().plan_align(
        AlignRequest(query=(query,), target=(_targets(tmp_path),), params={"task": "blastx"}),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[1] == "blastx"
    assert argv[argv.index("-d") + 1].endswith("targets")


def test_plan_align_applies_semantic_params(tmp_path: Path) -> None:
    plan = DiamondAdapter().plan_align(
        AlignRequest(
            query=(_query(tmp_path),),
            target=(_targets(tmp_path),),
            params={
                "evalue": 1e-10,
                "max_targets": 50,
                "min_identity": 70.0,
                "query_cover": 80.0,
                "sensitivity": "very-sensitive",
            },
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-e") + 1] == "1e-10"
    assert argv[argv.index("--max-target-seqs") + 1] == "50"
    assert argv[argv.index("--id") + 1] == "70.0"
    assert argv[argv.index("--query-cover") + 1] == "80.0"
    assert "--very-sensitive" in argv


@pytest.mark.parametrize(
    "sensitivity,flag",
    [
        ("fast", "--fast"),
        ("mid-sensitive", "--mid-sensitive"),
        ("sensitive", "--sensitive"),
        ("more-sensitive", "--more-sensitive"),
        ("very-sensitive", "--very-sensitive"),
        ("ultra-sensitive", "--ultra-sensitive"),
    ],
)
def test_plan_align_sensitivity_flags(tmp_path: Path, sensitivity: str, flag: str) -> None:
    plan = DiamondAdapter().plan_align(
        AlignRequest(
            query=(_query(tmp_path),),
            target=(_targets(tmp_path),),
            params={"sensitivity": sensitivity},
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    assert flag in plan.commands[0].argv


def test_plan_align_rejects_unknown_params_and_tasks(tmp_path: Path) -> None:
    with pytest.raises(UnsupportedFeatureError, match="parameters"):
        DiamondAdapter().plan_align(
            AlignRequest(
                query=(_query(tmp_path),), target=(_targets(tmp_path),), params={"bogus": 1}
            ),
            _index(),
            PlanContext(workspace=tmp_path / "work"),
        )
    with pytest.raises(UnsupportedFeatureError, match="task"):
        DiamondAdapter().plan_align(
            AlignRequest(
                query=(_query(tmp_path),), target=(_targets(tmp_path),), params={"task": "blastn"}
            ),
            _index(),
            PlanContext(workspace=tmp_path / "work"),
        )
    with pytest.raises(UnsupportedFeatureError, match="sensitivity"):
        DiamondAdapter().plan_align(
            AlignRequest(
                query=(_query(tmp_path),),
                target=(_targets(tmp_path),),
                params={"sensitivity": "turbo"},
            ),
            _index(),
            PlanContext(workspace=tmp_path / "work"),
        )


def test_plan_align_without_index_makes_db_in_workspace(tmp_path: Path) -> None:
    plan = DiamondAdapter().plan_align(
        AlignRequest(query=(_query(tmp_path),), target=(_targets(tmp_path),)),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    build, align = plan.commands
    assert build.argv[1] == "makedb"
    assert align.argv[align.argv.index("-d") + 1].startswith(str(tmp_path / "work"))


def test_plan_align_external_dmnd_database(tmp_path: Path) -> None:
    external = tmp_path / "custom.dmnd"
    external.write_bytes(b"dm")
    plan = DiamondAdapter().plan_align(
        AlignRequest(
            query=(_query(tmp_path),), target=(_targets(tmp_path),), params={"db": str(external)}
        ),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    (command,) = plan.commands
    assert command.argv[command.argv.index("-d") + 1] == str(external.resolve())
    with pytest.raises(UnsupportedFeatureError, match="database"):
        DiamondAdapter().plan_align(
            AlignRequest(
                query=(_query(tmp_path),),
                target=(_targets(tmp_path),),
                params={"db": str(tmp_path / "nope.dmnd")},
            ),
            None,
            PlanContext(workspace=tmp_path / "work"),
        )


def test_plan_index_rejects_external_db_param(tmp_path: Path) -> None:
    external = tmp_path / "custom.dmnd"
    external.write_bytes(b"dm")
    with pytest.raises(UnsupportedFeatureError, match="index='none'"):
        DiamondAdapter().plan_index(
            IndexRequest(target=(_targets(tmp_path),), params={"db": str(external)}),
            PlanContext(workspace=tmp_path / "idx"),
        )


# ---------------------------------------------------------------------------
# 3. Parser golden tests (real DIAMOND 2.2.9 output)
# ---------------------------------------------------------------------------


def test_parse_real_blastp_fixture(tmp_path: Path) -> None:
    records = _parse(None, tmp_path=tmp_path, result_file=FIXTURES / "blastp.tsv")
    assert len(records) == 2
    first = records[0]
    assert first.query_id == "qA_test" and first.target_id == "refA"
    assert first.identity == pytest.approx(98.9)
    assert first.aligned_length == 280
    assert first.mismatches == 2 and first.gap_openings == 1
    assert first.query_start == 0 and first.query_end == 279
    assert first.target_start == 0 and first.target_end == 280
    assert first.query_length == 279 and first.target_length == 300
    assert first.evalue == pytest.approx(4.67e-237)
    assert first.bit_score == pytest.approx(631.0)
    assert first.strand is Strand.PLUS
    assert first.tags["identity_method"] == "diamond_pident"
    second = records[1]
    assert second.identity == 100.0 and second.query_coverage == pytest.approx(1.0)


def test_parse_real_blastx_fixture_keeps_nucleotide_query_coordinates(tmp_path: Path) -> None:
    records = _parse(
        None,
        tmp_path=tmp_path,
        params={"task": "blastx"},
        result_file=FIXTURES / "blastx.tsv",
    )
    assert len(records) == 2
    first = records[0]
    assert first.query_end == 540 and first.query_length == 723  # DNA coordinates
    assert first.target_end == 180 and first.target_length == 180  # amino-acid coordinates
    assert first.identity == 100.0
    second = records[1]
    assert second.query_start == 543 and second.query_end == 723
    assert second.target_id == "refD"


def test_parse_real_gapped_fixture(tmp_path: Path) -> None:
    (record,) = _parse(None, tmp_path=tmp_path, result_file=FIXTURES / "gapped.tsv")
    assert record.target_id == "refB"
    assert record.gap_openings == 1
    assert record.gap_count == 5  # the 5-aa insertion, not just one opening
    assert record.aligned_length == 255
    assert record.query_length == 255 and record.target_length == 250
    assert record.matches == 255 - 0 - 5


def test_parse_crlf_fixture(tmp_path: Path) -> None:
    (record,) = _parse(None, tmp_path=tmp_path, result_file=FIXTURES / "gapped_crlf.tsv")
    assert record.target_id == "refB"
    assert record.bit_score == pytest.approx(545.0)


def test_parse_empty_result_yields_nothing(tmp_path: Path) -> None:
    assert _parse(None, tmp_path=tmp_path, result_file=FIXTURES / "empty.tsv") == []


def test_parse_stream_lines(tmp_path: Path) -> None:
    line = "q1\trefA\t100.0\t10\t0\t0\t1\t10\t1\t10\t1e-20\t50.0\t10\t10\t0"
    (record,) = _parse([line], tmp_path=tmp_path)
    assert record.identity == 100.0 and record.matches == 10


def test_parse_blastp_hit_sorts_coordinates_and_has_no_strand(tmp_path: Path) -> None:
    # blastp is protein against protein: the subject has no strand, so the
    # coordinates are sorted defensively and the record stays "+". A reverse
    # nucleotide query is a blastx case (see the reverse-frame test above).
    line = "q1\trefA\t99.0\t10\t0\t0\t1\t10\t20\t11\t1e-20\t50.0\t10\t30\t0"
    (record,) = _parse([line], tmp_path=tmp_path)
    assert record.strand is Strand.PLUS
    assert record.target_start == 10 and record.target_end == 20


@pytest.mark.parametrize(
    "line",
    [
        "q1\trefA\t100.0\t10\t0\t0\t1\t10\t1\t10\t1e-20",  # too few columns
        "q1\trefA\tnan\t10\t0\t0\t1\t10\t1\t10\t1e-20\t50.0\t10\t10\t0",  # non-finite
        "q1\trefA\t100.0\tten\t0\t0\t1\t10\t1\t10\t1e-20\t50.0\t10\t10",  # non-numeric
    ],
)
def test_parse_rejects_malformed_rows(tmp_path: Path, line: str) -> None:
    with pytest.raises(ParseError) as exc_info:
        _parse([line], tmp_path=tmp_path)
    assert exc_info.value.line_number == 1


def test_parse_rejects_stream_argument(tmp_path: Path) -> None:
    # DIAMOND writes a result file; a supplied stream is rejected explicitly.
    request = AlignRequest(query=(_query(tmp_path),), target=(_targets(tmp_path),))
    ctx = ParseContext(request=request, plan=_plan(), workspace=tmp_path)
    with pytest.raises(UnsupportedFeatureError, match="stream"):
        list(DiamondAdapter().parse_align(ctx, iter(["x"])))


# ---------------------------------------------------------------------------
# 4. Normalization
# ---------------------------------------------------------------------------


def test_matches_derive_from_length_mismatch_gaps(tmp_path: Path) -> None:
    # length 100 = 90 matches + 5 mismatches + 5 gap bases (one opening)
    line = "q1\trefA\t90.0\t100\t5\t1\t1\t100\t1\t100\t1e-20\t50.0\t100\t100\t5"
    (record,) = _parse([line], tmp_path=tmp_path)
    assert record.gap_count == 5
    assert record.gap_openings == 1
    assert record.matches == 90


def test_coverage_is_fraction_of_full_lengths(tmp_path: Path) -> None:
    line = "q1\trefA\t100.0\t50\t0\t0\t11\t60\t1\t50\t1e-20\t50.0\t100\t200\t0"
    (record,) = _parse([line], tmp_path=tmp_path)
    assert record.query_coverage == pytest.approx(0.5)
    assert record.target_coverage == pytest.approx(0.25)


def test_records_round_trip_through_hash(tmp_path: Path) -> None:
    from gseek.provenance import alignment_result_hash

    line = "q1\trefA\t100.0\t10\t0\t0\t1\t10\t1\t10\t1e-20\t50.0\t10\t10\t0"
    first = _parse([line], tmp_path=tmp_path)
    second = _parse([line], tmp_path=tmp_path)
    assert alignment_result_hash(first) == alignment_result_hash(second)


# ---------------------------------------------------------------------------
# 5. Index key / artifacts
# ---------------------------------------------------------------------------


def test_index_params_exclude_volatile_keys() -> None:
    assert DiamondAdapter().index_params({"threads": 8, "evalue": 1e-5}) == {}


def test_registered_as_builtin() -> None:
    import gseek
    from gseek.registry import _reset_for_tests

    _reset_for_tests(load_builtins=True)  # other test modules clear the registry
    try:
        assert any(spec.name == "diamond" for spec in gseek.backends())
        assert gseek.find(
            input=InputKind.FASTA, output=OutputKind.ALIGNMENT, molecule=Molecule.PROTEIN
        )
    finally:
        _reset_for_tests()


def test_parse_blastx_reverse_frame_is_minus_strand(tmp_path: Path) -> None:
    """A reverse-frame blastx hit descends on the nucleotide query, while the
    protein subject stays ascending (there is no subject strand to read)."""
    line = "\t".join(
        [
            "qrev",
            "prot1",
            "100",
            "100",
            "0",
            "0",
            "303",
            "4",
            "1",
            "100",
            "1e-50",
            "200",
            "303",
            "100",
            "0",
        ]
    )
    (record,) = _parse([line], tmp_path=tmp_path, params={"task": "blastx"})
    assert record.strand is Strand.MINUS
    assert (record.query_start, record.query_end) == (3, 303)
    assert (record.target_start, record.target_end) == (0, 100)
