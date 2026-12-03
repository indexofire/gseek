"""FastANI adapter: spec, planning, golden parsing, normalization."""

from __future__ import annotations

from pathlib import Path

import pytest

from gseek.adapter import AlignPlan, DistanceRequest, ParseContext, PlanContext
from gseek.adapters.fastani import FastaniAdapter
from gseek.errors import InputError, ParseError, UnsupportedFeatureError
from gseek.model import DistanceRecord
from gseek.types import IndexScope, InputKind, OutputKind

FIXTURES = Path(__file__).parent / "fixtures" / "fastani"


def _ref(tmp_path: Path, name: str = "ref1.fna") -> Path:
    path = tmp_path / name
    path.write_text(">ref1\nACGTACGTAC\n", encoding="utf-8")
    return path


def _query(tmp_path: Path, name: str = "q_close.fna") -> Path:
    path = tmp_path / name
    path.write_text(">q\nACGTACGTAC\n", encoding="utf-8")
    return path


def _plan(result: Path | None = None) -> AlignPlan:
    return AlignPlan(
        commands=(), stream=False, result_files=(result,) if result is not None else ()
    )


def _parse(result: Path, tmp_path: Path) -> list[DistanceRecord]:
    request = DistanceRequest(query=(_query(tmp_path),), reference=(_ref(tmp_path),))
    ctx = ParseContext(
        request=request,  # type: ignore[arg-type]
        plan=_plan(result),
        workspace=tmp_path,
    )
    return list(FastaniAdapter().parse_distance(ctx))


# ---------------------------------------------------------------------------
# 1. BackendSpec
# ---------------------------------------------------------------------------


def test_spec_declares_fastani_capabilities() -> None:
    spec = FastaniAdapter.spec
    assert spec.name == "fastani"
    assert spec.family == "ani"
    assert spec.capabilities.inputs == frozenset({InputKind.FASTA, InputKind.FASTQ})
    assert spec.capabilities.outputs == frozenset({OutputKind.DISTANCE})
    assert spec.capabilities.index_scope is IndexScope.NONE  # alignment-free, no database
    assert spec.capabilities.streaming is False
    assert spec.capabilities.threads is True


def test_spec_tool_requirement_reads_version_from_stderr_banner() -> None:
    import re

    (requirement,) = FastaniAdapter.spec.tools
    assert requirement.binary == "fastANI"
    assert requirement.version_args == ("--version",)
    assert requirement.min_version == (1, 3, 0)
    assert not requirement.optional
    assert requirement.hint
    assert requirement.version_pattern is not None
    match = re.search(requirement.version_pattern, "version 1.34\n")
    assert match and match.groups() == ("1", "34")


# ---------------------------------------------------------------------------
# 2. Command planning
# ---------------------------------------------------------------------------


def test_plan_single_query_single_reference_uses_short_flags(tmp_path: Path) -> None:
    query, ref = _query(tmp_path), _ref(tmp_path)
    plan = FastaniAdapter().plan_distance(
        DistanceRequest(query=(query,), reference=(ref,), threads=4),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    assert plan.stream is False
    (command,) = plan.commands
    argv = list(command.argv)
    assert argv[0] == "fastANI"
    assert argv[argv.index("-q") + 1] == str(query.resolve())
    assert argv[argv.index("-r") + 1] == str(ref.resolve())
    assert argv[argv.index("-t") + 1] == "4"
    assert "--ql" not in argv and "--rl" not in argv
    (result,) = plan.result_files
    assert result.name == "fastani.tsv"
    assert argv[argv.index("-o") + 1] == str(result)


def test_plan_multiple_queries_and_references_use_list_files(tmp_path: Path) -> None:
    queries = (_query(tmp_path, "a.fna"), _query(tmp_path, "b.fna"))
    refs = (_ref(tmp_path, "r1.fna"), _ref(tmp_path, "r2.fna"), _ref(tmp_path, "r3.fna"))
    plan = FastaniAdapter().plan_distance(
        DistanceRequest(query=queries, reference=refs),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    argv = list(plan.commands[0].argv)
    query_list = Path(argv[argv.index("--ql") + 1])
    ref_list = Path(argv[argv.index("--rl") + 1])
    assert "-q" not in argv and "-r" not in argv
    assert query_list.read_text(encoding="utf-8").split() == [str(p.resolve()) for p in queries]
    assert ref_list.read_text(encoding="utf-8").split() == [str(p.resolve()) for p in refs]
    assert query_list.is_file() and ref_list.is_file()


def test_plan_applies_semantic_params(tmp_path: Path) -> None:
    plan = FastaniAdapter().plan_distance(
        DistanceRequest(
            query=(_query(tmp_path),),
            reference=(_ref(tmp_path),),
            params={"kmer": 15, "frag_len": 2000, "min_fraction": 0.3, "max_ratio_diff": 5.0},
        ),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-k") + 1] == "15"
    assert argv[argv.index("--fragLen") + 1] == "2000"
    assert argv[argv.index("--minFraction") + 1] == "0.3"
    assert argv[argv.index("--maxRatioDiff") + 1] == "5.0"


def test_plan_defaults_match_fastani_documented_values(tmp_path: Path) -> None:
    plan = FastaniAdapter().plan_distance(
        DistanceRequest(query=(_query(tmp_path),), reference=(_ref(tmp_path),)),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    argv = list(plan.commands[0].argv)
    # Defaults are left to the binary (k=16, fragLen=3000, minFraction=0.2).
    assert "-k" not in argv and "--fragLen" not in argv and "--minFraction" not in argv


@pytest.mark.parametrize(
    "params,match",
    [
        ({"kmer": 17}, "kmer"),  # FastANI caps k at 16
        ({"kmer": 0}, "kmer"),
        ({"frag_len": 0}, "frag_len"),
        ({"min_fraction": 1.5}, "min_fraction"),
        ({"bogus": 1}, "parameters"),
    ],
)
def test_plan_rejects_invalid_params(tmp_path: Path, params: dict, match: str) -> None:
    with pytest.raises(UnsupportedFeatureError, match=match):
        FastaniAdapter().plan_distance(
            DistanceRequest(query=(_query(tmp_path),), reference=(_ref(tmp_path),), params=params),
            None,
            PlanContext(workspace=tmp_path / "work"),
        )


def test_plan_rejects_index(tmp_path: Path) -> None:
    # FastANI is alignment-free: an index makes no sense and must be refused.
    from gseek.model import IndexRef

    with pytest.raises(UnsupportedFeatureError, match="index"):
        FastaniAdapter().plan_distance(
            DistanceRequest(query=(_query(tmp_path),), reference=(_ref(tmp_path),)),
            IndexRef(
                key="1" * 64,
                adapter="fastani",
                adapter_version="1",
                entry="x",
                source_sha256="2" * 64,
            ),
            PlanContext(workspace=tmp_path / "work"),
        )


def test_plan_rejects_colliding_reference_basenames(tmp_path: Path) -> None:
    d1, d2 = tmp_path / "d1", tmp_path / "d2"
    d1.mkdir()
    d2.mkdir()
    (d1 / "genome.fna").write_text(">a\nACGT\n", encoding="utf-8")
    (d2 / "genome.fna").write_text(">b\nTTTT\n", encoding="utf-8")
    with pytest.raises(InputError, match=r"genome\.fna"):
        FastaniAdapter().plan_distance(
            DistanceRequest(
                query=(_query(tmp_path),), reference=(d1 / "genome.fna", d2 / "genome.fna")
            ),
            None,
            PlanContext(workspace=tmp_path / "work"),
        )


# ---------------------------------------------------------------------------
# 3. Parser golden tests (real FastANI 1.34 output)
# ---------------------------------------------------------------------------


def test_parse_real_all_vs_all_fixture(tmp_path: Path) -> None:
    records = _parse(FIXTURES / "all.txt", tmp_path)
    assert [(r.query_id, r.reference_id) for r in records] == [
        ("q_close.fna", "ref1.fna"),
        ("q_mid.fna", "ref2.fna"),
    ]
    close = records[0]
    assert close.ani == pytest.approx(97.5471)
    assert close.aligned_fraction == pytest.approx(20 / 20)
    assert close.tags["metric"] == "fastani_ani"
    assert close.tags["orthologous_matches"] == "20"
    assert close.tags["total_fragments"] == "20"
    assert close.tags["query_path"].endswith("q_close.fna")
    assert close.tags["reference_path"].endswith("ref1.fna")
    mid = records[1]
    assert mid.ani == pytest.approx(94.8547)
    assert mid.aligned_fraction == pytest.approx(18 / 18)


def test_parse_empty_result_yields_nothing(tmp_path: Path) -> None:
    # Pairs below FastANI's 80% ANI floor are silently absent: a 0-byte file.
    assert _parse(FIXTURES / "far.txt", tmp_path) == []


def test_parse_crlf_fixture(tmp_path: Path) -> None:
    records = _parse(FIXTURES / "crlf.txt", tmp_path)
    assert len(records) == 2
    assert records[0].ani == pytest.approx(97.5471)


def test_parse_rejects_non_numeric_ani_with_line_number(tmp_path: Path) -> None:
    with pytest.raises(ParseError) as exc_info:
        _parse(FIXTURES / "bad_ani.txt", tmp_path)
    assert exc_info.value.line_number == 1


def test_parse_rejects_short_row(tmp_path: Path) -> None:
    with pytest.raises(ParseError, match="fields"):
        _parse(FIXTURES / "short_row.txt", tmp_path)


def test_parse_rejects_missing_result_file(tmp_path: Path) -> None:
    with pytest.raises(ParseError, match="not found"):
        _parse(tmp_path / "nope.tsv", tmp_path)


def test_parse_rejects_stream_argument(tmp_path: Path) -> None:
    request = DistanceRequest(query=(_query(tmp_path),), reference=(_ref(tmp_path),))
    ctx = ParseContext(request=request, plan=_plan(), workspace=tmp_path)  # type: ignore[arg-type]
    with pytest.raises(UnsupportedFeatureError, match="stream"):
        list(FastaniAdapter().parse_distance(ctx, iter(["x"])))


# ---------------------------------------------------------------------------
# 4. Normalization
# ---------------------------------------------------------------------------


def test_ani_out_of_range_is_rejected(tmp_path: Path) -> None:
    bad = tmp_path / "ani.tsv"
    bad.write_text("q.fna\tr.fna\t120.0\t20\t20\n", encoding="utf-8")
    with pytest.raises(ParseError):
        _parse(bad, tmp_path)


def test_fraction_uses_smaller_genomes_fragment_total(tmp_path: Path) -> None:
    bad = tmp_path / "frac.tsv"
    bad.write_text("q.fna\tr.fna\t95.0\t3\t12\n", encoding="utf-8")
    (record,) = _parse(bad, tmp_path)
    assert record.aligned_fraction == pytest.approx(0.25)


def test_records_hash_deterministically(tmp_path: Path) -> None:
    from gseek.provenance import distance_result_hash

    first = _parse(FIXTURES / "all.txt", tmp_path)
    second = _parse(FIXTURES / "crlf.txt", tmp_path)
    assert distance_result_hash(first) == distance_result_hash(second)


def test_registered_as_builtin() -> None:
    import gseek
    from gseek.registry import _reset_for_tests

    _reset_for_tests(load_builtins=True)
    try:
        assert any(spec.name == "fastani" for spec in gseek.backends())
        fasta_distance = {
            s.name for s in gseek.find(input=InputKind.FASTA, output=OutputKind.DISTANCE)
        }
        assert "fastani" in fasta_distance
    finally:
        _reset_for_tests()
