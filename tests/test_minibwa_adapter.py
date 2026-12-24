"""Minibwa adapter: spec, indexing, command planning, and real SAM parsing."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from gseek.adapter import (
    AlignPlan,
    AlignRequest,
    IndexRequest,
    ParseContext,
    PlanContext,
)
from gseek.adapters.minibwa import MinibwaAdapter
from gseek.errors import ParseError, UnsupportedFeatureError
from gseek.model import IndexRef
from gseek.types import IndexScope, InputKind, JsonValue, OutputKind, Strand

FIXTURES = Path(__file__).parent / "fixtures" / "minibwa"


def _targets(tmp_path: Path, name: str = "targets.fa") -> Path:
    path = tmp_path / name
    path.write_text(">t1\nACGTACGT\n>t2\nTTTTGGGG\n", encoding="utf-8")
    return path


def _reads(tmp_path: Path, name: str = "reads.fq") -> Path:
    path = tmp_path / name
    path.write_text("@r1\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
    return path


def _index(name: str = "minibwa", entry: str = "targets") -> IndexRef:
    return IndexRef(
        key="9" * 64,
        adapter=name,
        adapter_version="1",
        entry=entry,
        source_sha256="8" * 64,
    )


def _parse(
    lines: list[str],
    tmp_path: Path,
    *,
    params: dict[str, JsonValue] | None = None,
    paired: bool = False,
) -> list:
    query = (
        (_reads(tmp_path, "r1.fq"), _reads(tmp_path, "r2.fq")) if paired else (_reads(tmp_path),)
    )
    request = AlignRequest(
        query=query,
        target=(_targets(tmp_path),),
        params=params or {},
        paired=paired,
    )
    ctx = ParseContext(
        request=request,
        plan=AlignPlan(commands=(), stream=True),
        workspace=tmp_path,
        index=_index(),
    )
    return list(MinibwaAdapter().parse_align(ctx, iter(lines)))


# ---------------------------------------------------------------------------
# 1. BackendSpec
# ---------------------------------------------------------------------------


def test_spec_declares_minibwa_capabilities() -> None:
    spec = MinibwaAdapter.spec
    assert spec.name == "minibwa"
    assert spec.family == "minibwa"
    assert spec.capabilities.inputs == frozenset({InputKind.FASTA, InputKind.FASTQ})
    assert spec.capabilities.outputs == frozenset({OutputKind.ALIGNMENT})
    assert spec.capabilities.paired is True
    assert spec.capabilities.index_scope is IndexScope.TARGET
    assert spec.capabilities.streaming is True
    assert spec.capabilities.threads is True
    assert spec.capabilities.presets == ("adap", "sr", "lr")


def test_spec_pins_real_version_output() -> None:
    (tool,) = MinibwaAdapter.spec.tools
    assert tool.binary == "minibwa"
    assert tool.role == "aligner"
    assert tool.version_args == ("version",)
    assert tool.min_version == (0, 7, 0)
    assert tool.version_pattern is not None
    match = re.search(tool.version_pattern, "0.7-r429-dirty\n")
    assert match is not None and match.group(1) == "0.7-r429"


# ---------------------------------------------------------------------------
# 2. Index planning
# ---------------------------------------------------------------------------


def test_index_params_defaults_and_overrides(tmp_path: Path) -> None:
    del tmp_path
    adapter = MinibwaAdapter()
    assert adapter.index_params({}) == {"seed": 11, "sample_rate": 4}
    assert adapter.index_params({"seed": 7, "sample_rate": 6, "preset": "sr", "eqx": True}) == {
        "seed": 7,
        "sample_rate": 6,
    }


@pytest.mark.parametrize(
    "params,match",
    [
        ({"seed": -1}, "seed"),
        ({"seed": True}, "seed"),
        ({"seed": "11"}, "seed"),
        ({"sample_rate": -1}, "sample_rate"),
        ({"sample_rate": 31}, "sample_rate"),
        ({"sample_rate": True}, "sample_rate"),
        ({"bogus": 1}, "parameters"),
    ],
)
def test_index_params_rejects_invalid(tmp_path: Path, params: dict, match: str) -> None:
    del tmp_path
    with pytest.raises(UnsupportedFeatureError, match=match):
        MinibwaAdapter().index_params(params)


def test_plan_index_builds_mbw_and_l2b(tmp_path: Path) -> None:
    target1 = _targets(tmp_path, "a.fa")
    target2 = tmp_path / "b.fa"
    target2.write_text(">t3\nCCCCAAAA\n", encoding="utf-8")
    staging = tmp_path / "idx"
    plan = MinibwaAdapter().plan_index(
        IndexRequest(
            target=(target1, target2),
            params={"seed": 9, "sample_rate": 5, "preset": "sr"},
            threads=4,
        ),
        PlanContext(workspace=staging, index_dir=staging),
    )
    assert plan is not None
    assert plan.entry == "targets"
    assert plan.artifacts == ("targets.mbw", "targets.l2b")
    assert plan.params == {"seed": 9, "sample_rate": 5}
    (command,) = plan.commands
    argv = list(command.argv)
    assert argv[0:2] == ["minibwa", "index"]
    assert argv[argv.index("-t") + 1] == "4"
    assert argv[argv.index("-s") + 1] == "9"
    assert argv[argv.index("-u") + 1] == "5"
    merged = staging / "targets.fasta"
    assert Path(argv[-2]) == merged.resolve()
    assert argv[-1] == str((staging / "targets").resolve())
    assert merged.exists()
    assert ">t1" in merged.read_text(encoding="utf-8")
    assert ">t3" in merged.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# 3. Alignment command planning
# ---------------------------------------------------------------------------


def test_plan_align_requires_target_index(tmp_path: Path) -> None:
    with pytest.raises(UnsupportedFeatureError, match="index"):
        MinibwaAdapter().plan_align(
            AlignRequest(query=(_reads(tmp_path),), target=(_targets(tmp_path),)),
            None,
            PlanContext(workspace=tmp_path / "work"),
        )


def test_plan_align_single_end_defaults(tmp_path: Path) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    query = _reads(tmp_path)
    plan = MinibwaAdapter().plan_align(
        AlignRequest(
            query=(query,),
            target=(_targets(tmp_path),),
            query_kind=InputKind.FASTQ,
            threads=3,
            timeout_s=12.5,
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=index_dir),
    )
    assert plan.stream is True
    assert plan.result_files == ()
    (command,) = plan.commands
    assert command.timeout_s == 12.5
    argv = list(command.argv)
    assert argv[:2] == ["minibwa", "map"]
    assert argv[argv.index("-t") + 1] == "3"
    assert "-u" in argv
    assert argv[argv.index("-x") + 1] == "adap"
    assert not any(a.startswith("--outn") for a in argv)
    assert "--eqx" not in argv
    assert argv[-2:] == [str(index_dir / "targets"), str(query.resolve())]


def test_plan_align_paired_preset_and_eqx(tmp_path: Path) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    r1, r2 = _reads(tmp_path, "r1.fq"), _reads(tmp_path, "r2.fq")
    plan = MinibwaAdapter().plan_align(
        AlignRequest(
            query=(r1, r2),
            target=(_targets(tmp_path),),
            query_kind=InputKind.FASTQ,
            paired=True,
            params={"preset": "sr", "eqx": True},
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=index_dir),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-x") + 1] == "sr"
    assert "--eqx" in argv
    assert argv[-2:] == [str(r1.resolve()), str(r2.resolve())]


def test_plan_align_secondary_cap(tmp_path: Path) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    query = _reads(tmp_path)
    target = _targets(tmp_path)
    default_all = MinibwaAdapter().plan_align(
        AlignRequest(query=(query,), target=(target,), params={"secondary": "all"}),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=index_dir),
    )
    assert "--outn=5" in default_all.commands[0].argv
    capped = MinibwaAdapter().plan_align(
        AlignRequest(
            query=(query,),
            target=(target,),
            params={"secondary": "all", "max_secondary": 2},
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=index_dir),
    )
    assert "--outn=2" in capped.commands[0].argv
    default_no = MinibwaAdapter().plan_align(
        AlignRequest(query=(query,), target=(target,)),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=index_dir),
    )
    assert not any(a.startswith("--outn") for a in default_no.commands[0].argv)


def test_plan_align_null_optional_params_are_unset(tmp_path: Path) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    plan = MinibwaAdapter().plan_align(
        AlignRequest(
            query=(_reads(tmp_path),),
            target=(_targets(tmp_path),),
            params={
                "preset": None,
                "secondary": None,
                "max_secondary": None,
                "eqx": None,
                "seed": None,
                "sample_rate": None,
            },
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=index_dir),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-x") + 1] == "adap"
    assert not any(a.startswith("--outn") for a in argv)
    assert "--eqx" not in argv


@pytest.mark.parametrize(
    "params,match",
    [
        ({"preset": "turbo"}, "preset"),
        ({"secondary": "maybe"}, "secondary"),
        ({"secondary": True}, "secondary"),
        ({"max_secondary": 0}, "max_secondary"),
        ({"max_secondary": True}, "max_secondary"),
        ({"eqx": "yes"}, "eqx"),
        ({"seed": -1}, "seed"),
        ({"sample_rate": 31}, "sample_rate"),
        ({"bogus": 1}, "parameters"),
    ],
)
def test_plan_align_rejects_bad_params(tmp_path: Path, params: dict, match: str) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    with pytest.raises(UnsupportedFeatureError, match=match):
        MinibwaAdapter().plan_align(
            AlignRequest(
                query=(_reads(tmp_path),),
                target=(_targets(tmp_path),),
                params=params,
            ),
            _index(),
            PlanContext(workspace=tmp_path / "work", index_dir=index_dir),
        )


# ---------------------------------------------------------------------------
# 4. Parser: real minibwa 0.7-r429 SAM fixture
# ---------------------------------------------------------------------------


def test_parse_real_sam_fixture(tmp_path: Path) -> None:
    lines = FIXTURES.joinpath("align.sam").read_text(encoding="utf-8").splitlines()
    records = _parse(lines, tmp_path)
    assert [r.query_id for r in records] == ["r_fwd", "r_rev", "r_mm", "r_clip"]

    fwd = records[0]
    assert (fwd.target_id, fwd.strand) == ("ctg1", Strand.PLUS)
    assert (fwd.query_start, fwd.query_end) == (0, 100)
    assert (fwd.target_start, fwd.target_end) == (100, 200)
    assert fwd.target_length == 3000
    assert fwd.query_length == 100
    assert fwd.aligned_length == 100
    assert fwd.identity == 100.0
    assert fwd.mapq == 60
    assert fwd.score == 200.0
    assert fwd.tags["identity_method"] == "sam_nm"
    assert fwd.tags["NM"] == "0" and fwd.tags["AS"] == "200"
    assert fwd.tags["ms"] == "200"

    rev = records[1]
    assert rev.strand is Strand.MINUS
    assert rev.target_start == 600 and rev.target_end == 700
    assert rev.query_start == 0 and rev.query_end == 100

    mm = records[2]
    assert mm.identity == pytest.approx(99.0)
    assert mm.tags["NM"] == "1"

    clip = records[3]
    assert clip.strand is Strand.PLUS
    assert (clip.query_start, clip.query_end) == (10, 100)
    assert (clip.target_start, clip.target_end) == (1500, 1590)
    assert clip.aligned_length == 90
    assert clip.identity == 100.0


def test_parse_secondary_filtered_by_default_and_kept_on_request(tmp_path: Path) -> None:
    lines = FIXTURES.joinpath("align.sam").read_text(encoding="utf-8").splitlines()
    secondary = "\t".join(
        [
            "r_sec",
            "256",
            "ctg1",
            "201",
            "0",
            "100M",
            "*",
            "0",
            "0",
            "A" * 100,
            "I" * 100,
            "NM:i:2",
            "AS:i:160",
        ]
    )
    default = _parse([*lines, secondary], tmp_path)
    assert [r.query_id for r in default] == ["r_fwd", "r_rev", "r_mm", "r_clip"]
    kept = _parse([*lines, secondary], tmp_path, params={"secondary": "all"})
    assert [r.query_id for r in kept][-1] == "r_sec"
    assert kept[-1].is_primary is False


def test_parse_eqx_cigar(tmp_path: Path) -> None:
    lines = FIXTURES.joinpath("align.sam").read_text(encoding="utf-8").splitlines()
    eqx = "\t".join(
        [
            "r_eqx",
            "0",
            "ctg1",
            "501",
            "42",
            "4=1X5=",
            "*",
            "0",
            "0",
            "A" * 10,
            "I" * 10,
            "NM:i:1",
            "AS:i:23",
        ]
    )
    record = _parse([*lines, eqx], tmp_path)[-1]
    assert record.aligned_length == 10
    assert record.identity == pytest.approx(90.0)
    assert (record.target_start, record.target_end) == (500, 510)
    assert (record.query_start, record.query_end) == (0, 10)


def test_parse_crlf_blank_and_unmapped_rows(tmp_path: Path) -> None:
    lines = FIXTURES.joinpath("align.sam").read_text(encoding="utf-8").splitlines()
    unmapped = "\t".join(["r_u", "4", "*", "0", "0", "*", "*", "0", "0", "ACGT", "IIII"])
    records = _parse(
        ["", *[line + "\r" for line in lines], unmapped, ""],
        tmp_path,
    )
    assert len(records) == 4


def test_parse_missing_cigar_raises_with_line_number(tmp_path: Path) -> None:
    bad = "\t".join(["r_bad", "0", "ctg1", "1", "60", "*", "*", "0", "0", "ACGT", "IIII"])
    with pytest.raises(ParseError, match="CIGAR"):
        _parse([bad], tmp_path)
