"""Bowtie2 adapter: spec, planning, golden parsing (via the shared SAM parser)."""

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
from gseek.adapters.bowtie2 import Bowtie2Adapter
from gseek.errors import UnsupportedFeatureError
from gseek.model import AlignmentRecord, IndexRef
from gseek.types import IndexScope, InputKind, OutputKind, Strand

FIXTURES = Path(__file__).parent / "fixtures" / "bowtie2"


def _targets(tmp_path: Path) -> Path:
    path = tmp_path / "targets.fa"
    path.write_text(">t1\nACGTACGT\n", encoding="utf-8")
    return path


def _reads(tmp_path: Path, name: str = "reads.fq") -> Path:
    path = tmp_path / name
    path.write_text("@r1\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
    return path


def _index() -> IndexRef:
    return IndexRef(
        key="6" * 64,
        adapter="bowtie2",
        adapter_version="1",
        entry="targets",
        source_sha256="7" * 64,
    )


def _parse(
    result: Path, tmp_path: Path, *, params: dict | None = None, paired: bool = False
) -> list[AlignmentRecord]:
    query = (
        (_reads(tmp_path, "r1.fq"), _reads(tmp_path, "r2.fq")) if paired else (_reads(tmp_path),)
    )
    request = AlignRequest(
        query=query, target=(_targets(tmp_path),), params=params or {}, paired=paired
    )
    ctx = ParseContext(
        request=request,
        plan=AlignPlan(commands=(), stream=False, result_files=(result,)),
        workspace=tmp_path,
        index=_index(),
    )
    return list(Bowtie2Adapter().parse_align(ctx))


# ---------------------------------------------------------------------------
# 1. BackendSpec
# ---------------------------------------------------------------------------


def test_spec_declares_bowtie2_capabilities() -> None:
    spec = Bowtie2Adapter.spec
    assert spec.name == "bowtie2"
    assert spec.family == "bowtie2"
    assert spec.capabilities.inputs == frozenset({InputKind.FASTA, InputKind.FASTQ})
    assert spec.capabilities.outputs == frozenset({OutputKind.ALIGNMENT})
    assert spec.capabilities.index_scope is IndexScope.TARGET
    assert spec.capabilities.paired is True
    assert spec.capabilities.streaming is False
    assert spec.capabilities.threads is True


def test_spec_pins_both_binaries_with_real_version_patterns() -> None:
    import re

    tools = {tool.binary: tool for tool in Bowtie2Adapter.spec.tools}
    assert set(tools) == {"bowtie2", "bowtie2-build"}
    aligner, indexer = tools["bowtie2"], tools["bowtie2-build"]
    assert aligner.role == "aligner" and indexer.role == "indexer"
    assert aligner.min_version == (2, 3, 0) == indexer.min_version
    assert aligner.version_args == ("--version",) == indexer.version_args
    # Real `--version` first lines (2.5.5): the aligner names its binary, the
    # builder names bowtie2-build-s; "Bowtie 2 version" is only the --help banner.
    assert aligner.version_pattern is not None and indexer.version_pattern is not None
    aligner_match = re.search(
        aligner.version_pattern, "/opt/bin/bowtie2-align-s-v256 version 2.5.5\n"
    )
    build_match = re.search(indexer.version_pattern, "/opt/bin/bowtie2-build-s version 2.5.5\n")
    assert aligner_match and aligner_match.groups() == ("2", "5", "5")
    assert build_match and build_match.groups() == ("2", "5", "5")


# ---------------------------------------------------------------------------
# 2. Command planning
# ---------------------------------------------------------------------------


def test_plan_index_builds_bt2_prefix(tmp_path: Path) -> None:
    plan = Bowtie2Adapter().plan_index(
        IndexRequest(target=(_targets(tmp_path),)),
        PlanContext(workspace=tmp_path / "idx", index_dir=tmp_path / "idx"),
    )
    (command,) = plan.commands
    argv = list(command.argv)
    assert argv[0] == "bowtie2-build"
    assert "--quiet" in argv
    assert argv[-2].endswith("targets.fasta")
    assert argv[-1].endswith("targets")
    assert plan.entry == "targets"
    assert plan.artifacts == (
        "targets.1.bt2",
        "targets.2.bt2",
        "targets.3.bt2",
        "targets.4.bt2",
        "targets.rev.1.bt2",
        "targets.rev.2.bt2",
    )
    assert plan.params == {}  # content-only index key


def test_plan_align_unpaired_default_argv(tmp_path: Path) -> None:
    reads = _reads(tmp_path)
    plan = Bowtie2Adapter().plan_align(
        AlignRequest(query=(reads,), target=(_targets(tmp_path),), threads=3),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    assert plan.stream is False
    (command,) = plan.commands
    argv = list(command.argv)
    assert argv[0] == "bowtie2"
    assert argv[argv.index("-p") + 1] == "3"
    assert argv[argv.index("-x") + 1] == str(tmp_path / "idx" / "targets")
    assert argv[argv.index("-U") + 1] == str(reads.resolve())
    assert "--no-unal" in argv
    (result,) = plan.result_files
    assert result.name == "bowtie2.sam"
    assert argv[argv.index("-S") + 1] == str(result)
    # Default preset adds no sensitivity flag.
    assert not any(flag.startswith("--very") or flag in ("--fast", "--sensitive") for flag in argv)


def test_plan_align_paired_uses_dash1_dash2(tmp_path: Path) -> None:
    r1, r2 = _reads(tmp_path, "r1.fq"), _reads(tmp_path, "r2.fq")
    plan = Bowtie2Adapter().plan_align(
        AlignRequest(query=(r1, r2), target=(_targets(tmp_path),), paired=True),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-1") + 1] == str(r1.resolve())
    assert argv[argv.index("-2") + 1] == str(r2.resolve())
    assert "-U" not in argv


@pytest.mark.parametrize(
    "preset,flag",
    [
        ("very-fast", "--very-fast"),
        ("fast", "--fast"),
        ("sensitive", "--sensitive"),
        ("very-sensitive", "--very-sensitive"),
        ("very-fast-local", "--very-fast-local"),
        ("fast-local", "--fast-local"),
        ("sensitive-local", "--sensitive-local"),
        ("very-sensitive-local", "--very-sensitive-local"),
    ],
)
def test_plan_align_sensitivity_presets(tmp_path: Path, preset: str, flag: str) -> None:
    plan = Bowtie2Adapter().plan_align(
        AlignRequest(
            query=(_reads(tmp_path),), target=(_targets(tmp_path),), params={"preset": preset}
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    assert flag in plan.commands[0].argv


def test_plan_align_treats_null_params_as_unset(tmp_path: Path) -> None:
    plan = Bowtie2Adapter().plan_align(
        AlignRequest(
            query=(_reads(tmp_path),),
            target=(_targets(tmp_path),),
            params={"secondary": "all", "max_hits": None, "score_min": None},
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-k") + 1] == "5"  # the default, not "None"
    assert "--score-min" not in argv


def test_plan_align_secondary_all_adds_k(tmp_path: Path) -> None:
    plan = Bowtie2Adapter().plan_align(
        AlignRequest(
            query=(_reads(tmp_path),),
            target=(_targets(tmp_path),),
            params={"secondary": "all", "max_hits": 3},
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-k") + 1] == "3"
    plain = Bowtie2Adapter().plan_align(
        AlignRequest(query=(_reads(tmp_path),), target=(_targets(tmp_path),)),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    assert "-k" not in plain.commands[0].argv


def test_plan_align_passes_score_min(tmp_path: Path) -> None:
    plan = Bowtie2Adapter().plan_align(
        AlignRequest(
            query=(_reads(tmp_path),),
            target=(_targets(tmp_path),),
            params={"score_min": "L,0,-0.4"},
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("--score-min") + 1] == "L,0,-0.4"


def test_plan_align_rejects_bad_params(tmp_path: Path) -> None:
    base = AlignRequest(query=(_reads(tmp_path),), target=(_targets(tmp_path),))
    for params, match in (
        ({"preset": "turbo"}, "preset"),
        ({"secondary": "maybe"}, "secondary"),
        ({"max_hits": 0}, "max_hits"),
        ({"bogus": 1}, "parameters"),
    ):
        request = AlignRequest(query=base.query, target=base.target, params=params)
        with pytest.raises(UnsupportedFeatureError, match=match):
            Bowtie2Adapter().plan_align(request, _index(), PlanContext(workspace=tmp_path / "work"))


def test_plan_align_requires_index_or_builds_in_workspace(tmp_path: Path) -> None:
    plan = Bowtie2Adapter().plan_align(
        AlignRequest(query=(_reads(tmp_path),), target=(_targets(tmp_path),)),
        None,
        PlanContext(workspace=tmp_path / "work"),
    )
    build, align = plan.commands
    assert build.argv[0] == "bowtie2-build"
    assert Path(align.argv[align.argv.index("-x") + 1]).is_relative_to(tmp_path / "work")


# ---------------------------------------------------------------------------
# 3. Parser golden tests (real bowtie2 2.5.5 SAM)
# ---------------------------------------------------------------------------


def test_parse_real_unpaired_fixture(tmp_path: Path) -> None:
    records = _parse(FIXTURES / "unpaired.sam", tmp_path)
    assert [r.query_id for r in records] == ["r_fwd", "r_rev", "r_mm", "r_clip"]
    fwd = records[0]
    assert fwd.target_id == "ctg1" and fwd.strand is Strand.PLUS
    assert fwd.target_start == 100 and fwd.target_end == 200
    assert fwd.query_start == 0 and fwd.query_end == 100
    assert fwd.identity == 100.0 and fwd.mapq == 42
    assert fwd.tags["identity_method"] == "sam_nm"
    assert fwd.tags["NM"] == "0" and fwd.tags["AS"] == "0"  # bowtie2: 0 is a perfect score
    assert fwd.tags["MD"] == "100"
    assert fwd.tags["YT"] == "UU"
    rev = records[1]
    assert rev.strand is Strand.MINUS and rev.target_start == 600
    mm = records[2]
    assert mm.identity == pytest.approx(99.0) and mm.tags["NM"] == "1" and mm.tags["XM"] == "1"
    clip = records[3]
    assert clip.gap_count == 9 and clip.gap_openings == 1 and clip.tags["XG"] == "9"
    assert clip.target_length == 3000


def test_parse_real_paired_fixture(tmp_path: Path) -> None:
    records = _parse(FIXTURES / "paired.sam", tmp_path, paired=True)
    assert [r.query_id for r in records] == ["pair", "pair"]
    first, second = records
    # FLAG 65 = paired+proper+first, FLAG 129 = paired+proper+second; neither
    # mate is reverse (0x10) in this fixture, so both are on the plus strand.
    assert first.strand is Strand.PLUS and second.strand is Strand.PLUS
    assert first.target_start == 400 and second.target_start == 700
    assert first.tags["YT"] == "DP" and first.tags["YS"] == "0"


def test_parse_secondary_rows_kept_only_when_asked(tmp_path: Path) -> None:
    default = _parse(FIXTURES / "local_k5.sam", tmp_path)
    assert [r.query_id for r in default] == ["rm", "rm_local"]  # secondaries dropped
    assert all(r.is_primary and not r.is_supplementary for r in default)
    everything = _parse(FIXTURES / "local_k5.sam", tmp_path, params={"secondary": "all"})
    assert len(everything) == 6  # 2 primaries + 2 secondaries each
    assert sum(1 for r in everything if not r.is_primary) == 4
    # local mode soft clips: 10S60M10S keeps the read coordinates at both ends
    local = next(r for r in everything if r.query_id == "rm_local" and r.is_primary)
    assert local.query_start == 10 and local.query_end == 70 and local.query_length == 80
    assert local.gap_count == 0


def test_parse_crlf_fixture(tmp_path: Path) -> None:
    records = _parse(FIXTURES / "unpaired_crlf.sam", tmp_path)
    assert len(records) == 4 and records[0].target_end == 200


def test_parse_empty_sam_yields_nothing(tmp_path: Path) -> None:
    assert _parse(FIXTURES / "empty.sam", tmp_path) == []


def test_records_hash_deterministically(tmp_path: Path) -> None:
    from gseek.provenance import alignment_result_hash

    assert alignment_result_hash(
        _parse(FIXTURES / "unpaired.sam", tmp_path)
    ) == alignment_result_hash(_parse(FIXTURES / "unpaired_crlf.sam", tmp_path))


def test_registered_as_builtin() -> None:
    import gseek
    from gseek.registry import _reset_for_tests

    _reset_for_tests(load_builtins=True)
    try:
        assert any(spec.name == "bowtie2" for spec in gseek.backends())
        fastq_paired = {
            s.name
            for s in gseek.find(input=InputKind.FASTQ, output=OutputKind.ALIGNMENT, paired=True)
        }
        assert "bowtie2" in fastq_paired
    finally:
        _reset_for_tests()
