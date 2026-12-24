"""Strobealign adapter: spec, command planning, and real SAM parsing."""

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
from gseek.adapters.strobealign import StrobealignAdapter
from gseek.errors import ParseError, UnsupportedFeatureError
from gseek.model import IndexRef
from gseek.types import IndexScope, InputKind, OutputKind, Strand

FIXTURES = Path(__file__).parent / "fixtures" / "strobealign"


def _targets(tmp_path: Path, name: str = "targets.fa") -> Path:
    path = tmp_path / name
    path.write_text(">t1\nACGTACGT\n>t2\nTTTTGGGG\n", encoding="utf-8")
    return path


def _query(tmp_path: Path, name: str = "query.fa") -> Path:
    path = tmp_path / name
    path.write_text(">q1\nACGTACGT\n", encoding="utf-8")
    return path


def _reads(tmp_path: Path, name: str = "reads.fq") -> Path:
    path = tmp_path / name
    path.write_text("@r1\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
    return path


def _parse(
    lines: list[str],
    tmp_path: Path,
    *,
    params: dict | None = None,
) -> list:
    request = AlignRequest(
        query=(_query(tmp_path),),
        target=(_targets(tmp_path),),
        params=params or {},
    )
    ctx = ParseContext(
        request=request,
        plan=AlignPlan(commands=(), stream=True),
        workspace=tmp_path,
    )
    return list(StrobealignAdapter().parse_align(ctx, iter(lines)))


# ---------------------------------------------------------------------------
# 1. BackendSpec
# ---------------------------------------------------------------------------


def test_spec_declares_strobealign_capabilities() -> None:
    spec = StrobealignAdapter.spec
    assert spec.name == "strobealign"
    assert spec.family == "strobealign"
    assert spec.capabilities.inputs == frozenset({InputKind.FASTA, InputKind.FASTQ})
    assert spec.capabilities.outputs == frozenset({OutputKind.ALIGNMENT})
    assert spec.capabilities.paired is True
    assert spec.capabilities.index_scope is IndexScope.TARGET
    assert spec.capabilities.streaming is True
    assert spec.capabilities.threads is True


def test_spec_pins_real_version_output() -> None:
    (tool,) = StrobealignAdapter.spec.tools
    assert tool.binary == "strobealign"
    assert tool.role == "aligner"
    assert tool.version_args == ("--version",)
    assert tool.min_version == (0, 20, 0)
    assert tool.version_pattern is not None
    match = re.search(tool.version_pattern, "strobealign 0.20.0\n")
    assert match is not None and match.groups() == ("0", "20", "0")


# ---------------------------------------------------------------------------
# 2. Command planning
# ---------------------------------------------------------------------------


def test_plan_index_is_none_without_read_length(tmp_path: Path) -> None:
    assert (
        StrobealignAdapter().plan_index(
            IndexRequest(target=(_targets(tmp_path),)),
            PlanContext(workspace=tmp_path / "idx", index_dir=tmp_path / "idx"),
        )
        is None
    )


def test_index_params_keeps_only_read_length(tmp_path: Path) -> None:
    del tmp_path
    adapter = StrobealignAdapter()
    assert adapter.index_params(
        {"read_length": 150, "eqx": True, "secondary": "all", "mcs": "rescue"}
    ) == {"read_length": 150}
    assert adapter.index_params({"profile": "noisy"}) == {}
    assert adapter.index_params({}) == {}


def test_plan_index_builds_read_length_specific_sti(tmp_path: Path) -> None:
    target1 = _targets(tmp_path, "a.fa")
    target2 = tmp_path / "b.fa"
    target2.write_text(">t3\nCCCCAAAA\n", encoding="utf-8")
    staging = tmp_path / "idx"
    plan = StrobealignAdapter().plan_index(
        IndexRequest(target=(target1, target2), params={"read_length": 150}, threads=4),
        PlanContext(workspace=staging, index_dir=staging),
    )
    assert plan is not None
    assert plan.entry == "targets.fasta.r150.sti"
    assert plan.artifacts == ("targets.fasta", "targets.fasta.r150.sti")
    assert plan.params == {"read_length": 150}
    (command,) = plan.commands
    argv = list(command.argv)
    assert argv[:7] == [
        "strobealign",
        "--create-index",
        "-t",
        "4",
        "-r",
        "150",
        str((staging / "targets.fasta").resolve()),
    ]
    merged = staging / "targets.fasta"
    assert merged.exists()
    assert ">t1" in merged.read_text(encoding="utf-8")
    assert ">t3" in merged.read_text(encoding="utf-8")


def test_plan_index_rejects_invalid_params(tmp_path: Path) -> None:
    with pytest.raises(UnsupportedFeatureError, match="read_length"):
        StrobealignAdapter().plan_index(
            IndexRequest(target=(_targets(tmp_path),), params={"read_length": 0}),
            PlanContext(workspace=tmp_path / "idx", index_dir=tmp_path / "idx"),
        )
    with pytest.raises(UnsupportedFeatureError, match=r"read_length.*profile"):
        StrobealignAdapter().plan_index(
            IndexRequest(
                target=(_targets(tmp_path),),
                params={"read_length": 150, "profile": "noisy"},
            ),
            PlanContext(workspace=tmp_path / "idx", index_dir=tmp_path / "idx"),
        )


def test_plan_align_single_end_streams_sam(tmp_path: Path) -> None:
    query = _reads(tmp_path)
    target1 = _targets(tmp_path, "a.fa")
    target2 = tmp_path / "b.fa"
    target2.write_text(">t3\nCCCCAAAA\n", encoding="utf-8")
    plan = StrobealignAdapter().plan_align(
        AlignRequest(
            query=(query,),
            target=(target1, target2),
            query_kind=InputKind.FASTQ,
            threads=3,
            timeout_s=12.5,
        ),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    assert plan.stream is True
    assert plan.result_files == ()
    (command,) = plan.commands
    assert command.timeout_s == 12.5
    argv = list(command.argv)
    assert argv[0] == "strobealign"
    assert argv[argv.index("-t") + 1] == "3"
    assert "-U" in argv
    assert "--eqx" not in argv
    assert "-N" not in argv and "-r" not in argv and "-P" not in argv
    merged = Path(argv[-2])
    assert merged.name == "targets.fasta"
    assert merged.exists()
    assert ">t1" in merged.read_text(encoding="utf-8")
    assert ">t3" in merged.read_text(encoding="utf-8")
    assert argv[-1] == str(query.resolve())


def test_plan_align_paired_passes_both_mates_and_options(tmp_path: Path) -> None:
    r1, r2 = _reads(tmp_path, "r1.fq"), _reads(tmp_path, "r2.fq")
    plan = StrobealignAdapter().plan_align(
        AlignRequest(
            query=(r1, r2),
            target=(_targets(tmp_path),),
            query_kind=InputKind.FASTQ,
            paired=True,
            threads=4,
            params={"read_length": 150, "eqx": True},
        ),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-t") + 1] == "4"
    assert argv[argv.index("-r") + 1] == "150"
    assert "--eqx" in argv
    assert "-P" not in argv
    assert argv[-2:] == [str(r1.resolve()), str(r2.resolve())]


def test_plan_align_uses_index_and_read_length(tmp_path: Path) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    (index_dir / "targets.fasta").write_text(">t1\nACGTACGT\n", encoding="utf-8")
    index = IndexRef(
        key="9" * 64,
        adapter="strobealign",
        adapter_version="1",
        entry="targets.fasta.r150.sti",
        source_sha256="8" * 64,
    )
    query = _reads(tmp_path)
    plan = StrobealignAdapter().plan_align(
        AlignRequest(
            query=(query,),
            target=(_targets(tmp_path),),
            query_kind=InputKind.FASTQ,
            params={"read_length": 150},
            threads=2,
        ),
        index,
        PlanContext(workspace=tmp_path / "work", index_dir=index_dir),
    )
    argv = list(plan.commands[0].argv)
    assert "--use-index" in argv
    assert argv[argv.index("-r") + 1] == "150"
    assert str(index_dir / "targets.fasta") in argv
    assert not (tmp_path / "work" / "targets.fasta").exists()


def test_plan_align_derives_read_length_from_index_and_rejects_mismatch(
    tmp_path: Path,
) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    (index_dir / "targets.fasta").write_text(">t1\nACGTACGT\n", encoding="utf-8")
    index = IndexRef(
        key="9" * 64,
        adapter="strobealign",
        adapter_version="1",
        entry="targets.fasta.r100.sti",
        source_sha256="8" * 64,
    )
    plan = StrobealignAdapter().plan_align(
        AlignRequest(query=(_reads(tmp_path),), target=(_targets(tmp_path),)),
        index,
        PlanContext(workspace=tmp_path / "work", index_dir=index_dir),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-r") + 1] == "100"
    with pytest.raises(UnsupportedFeatureError, match="read_length"):
        StrobealignAdapter().plan_align(
            AlignRequest(
                query=(_reads(tmp_path),),
                target=(_targets(tmp_path),),
                params={"read_length": 150},
            ),
            index,
            PlanContext(workspace=tmp_path / "work2", index_dir=index_dir),
        )


def test_plan_align_rejects_profile_with_index(tmp_path: Path) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    index = IndexRef(
        key="9" * 64,
        adapter="strobealign",
        adapter_version="1",
        entry="targets.fasta.r100.sti",
        source_sha256="8" * 64,
    )
    with pytest.raises(UnsupportedFeatureError, match="profile"):
        StrobealignAdapter().plan_align(
            AlignRequest(
                query=(_reads(tmp_path),),
                target=(_targets(tmp_path),),
                params={"profile": "noisy"},
            ),
            index,
            PlanContext(workspace=tmp_path / "work", index_dir=index_dir),
        )


def test_plan_align_profile_and_secondary_all(tmp_path: Path) -> None:
    plan = StrobealignAdapter().plan_align(
        AlignRequest(
            query=(_reads(tmp_path),),
            target=(_targets(tmp_path),),
            params={"profile": "noisy", "secondary": "all"},
        ),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-P") + 1] == "noisy"
    assert argv[argv.index("-N") + 1] == "5"
    assert "-r" not in argv


def test_plan_align_passes_mcs_and_max_secondary_and_normalizes_case(tmp_path: Path) -> None:
    plan = StrobealignAdapter().plan_align(
        AlignRequest(
            query=(_reads(tmp_path),),
            target=(_targets(tmp_path),),
            params={
                "profile": "NOISY",
                "secondary": "ALL",
                "max_secondary": 2,
                "mcs": "RESCUE",
            },
        ),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-P") + 1] == "noisy"
    assert argv[argv.index("-N") + 1] == "2"
    assert argv[argv.index("--mcs") + 1] == "rescue"


def test_plan_align_null_optional_params_are_unset(tmp_path: Path) -> None:
    plan = StrobealignAdapter().plan_align(
        AlignRequest(
            query=(_reads(tmp_path),),
            target=(_targets(tmp_path),),
            params={
                "read_length": None,
                "profile": None,
                "secondary": None,
                "max_secondary": None,
                "mcs": None,
                "eqx": None,
            },
        ),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    argv = list(plan.commands[0].argv)
    assert "-r" not in argv and "-P" not in argv and "-N" not in argv
    assert "--mcs" not in argv and "--eqx" not in argv


@pytest.mark.parametrize(
    "params,match",
    [
        ({"read_length": 0}, "read_length"),
        ({"read_length": True}, "read_length"),
        ({"read_length": "150"}, "read_length"),
        ({"profile": "fast"}, "profile"),
        ({"profile": 1}, "profile"),
        ({"secondary": "maybe"}, "secondary"),
        ({"secondary": True}, "secondary"),
        ({"eqx": "yes"}, "eqx"),
        ({"max_secondary": 0}, "max_secondary"),
        ({"max_secondary": True}, "max_secondary"),
        ({"mcs": "turbo"}, "mcs"),
        ({"mcs": 1}, "mcs"),
        ({"read_length": 150, "profile": "noisy"}, "read_length.*profile|profile.*read_length"),
        ({"bogus": 1}, "parameters"),
    ],
)
def test_plan_align_rejects_bad_params(tmp_path: Path, params: dict, match: str) -> None:
    with pytest.raises(UnsupportedFeatureError, match=match):
        StrobealignAdapter().plan_align(
            AlignRequest(
                query=(_reads(tmp_path),),
                target=(_targets(tmp_path),),
                params=params,
            ),
            None,
            PlanContext(workspace=tmp_path / "work"),
        )


# ---------------------------------------------------------------------------
# 3. Parser: real strobealign 0.20.0 SAM fixture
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
    assert fwd.score == 220.0
    assert fwd.tags["identity_method"] == "sam_nm"
    assert fwd.tags["NM"] == "0" and fwd.tags["AS"] == "220"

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


def test_parse_secondary_is_filtered_by_default_and_kept_on_request(tmp_path: Path) -> None:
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
            "AS:i:180",
        ]
    )
    default = _parse([*lines, secondary], tmp_path)
    assert [r.query_id for r in default] == ["r_fwd", "r_rev", "r_mm", "r_clip"]
    kept = _parse([*lines, secondary], tmp_path, params={"secondary": "all"})
    assert [r.query_id for r in kept][-1] == "r_sec"
    assert kept[-1].is_primary is False


def test_parse_eqx_cigar_uses_aligned_columns_for_identity(tmp_path: Path) -> None:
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
    records = _parse([*lines, eqx], tmp_path)
    record = records[-1]
    assert record.aligned_length == 10
    assert record.identity == pytest.approx(90.0)
    assert record.target_start == 500 and record.target_end == 510
    assert record.query_start == 0 and record.query_end == 10


def test_parse_crlf_and_blank_lines(tmp_path: Path) -> None:
    lines = FIXTURES.joinpath("align.sam").read_text(encoding="utf-8").splitlines()
    records = _parse(["", *[line + "\r" for line in lines], ""], tmp_path)
    assert len(records) == 4


def test_parse_missing_cigar_raises_with_line_number(tmp_path: Path) -> None:
    bad = "\t".join(["r_bad", "0", "ctg1", "1", "60", "*", "*", "0", "0", "ACGT", "IIII"])
    with pytest.raises(ParseError, match="CIGAR"):
        _parse([bad], tmp_path)


def test_parse_unmapped_and_missing_target_rows_are_skipped(tmp_path: Path) -> None:
    unmapped = "\t".join(["r_u", "4", "*", "0", "0", "*", "*", "0", "0", "ACGT", "IIII"])
    no_rname = "\t".join(["r_x", "0", "*", "1", "60", "4M", "*", "0", "0", "ACGT", "IIII"])
    assert _parse([unmapped, no_rname], tmp_path) == []
