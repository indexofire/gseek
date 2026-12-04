"""bwa-mem2 backend: a BWA-MEM2 variant of the BWA adapter (same SAM, own index)."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from gseek.adapter import AlignPlan, AlignRequest, IndexRequest, ParseContext, PlanContext
from gseek.adapters.bwa import BwaAdapter
from gseek.adapters.bwamem2 import BwaMem2Adapter
from gseek.model import IndexRef
from gseek.types import InputKind, OutputKind

FIXTURES = Path(__file__).parent / "fixtures" / "bwa"


def _targets(tmp_path: Path) -> Path:
    path = tmp_path / "targets.fa"
    path.write_text(">t1\nACGTACGT\n", encoding="utf-8")
    return path


def _reads(tmp_path: Path) -> Path:
    path = tmp_path / "reads.fq"
    path.write_text("@r1\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
    return path


def _index() -> IndexRef:
    return IndexRef(
        key="9" * 64,
        adapter="bwa-mem2",
        adapter_version="1",
        entry="targets",
        source_sha256="8" * 64,
    )


# ---------------------------------------------------------------------------
# Spec
# ---------------------------------------------------------------------------


def test_spec_is_a_distinct_backend_with_its_own_binary() -> None:
    spec = BwaMem2Adapter.spec
    assert spec.name == "bwa-mem2"
    assert spec.capabilities == BwaAdapter.spec.capabilities
    (requirement,) = spec.tools
    assert requirement.binary == "bwa-mem2"
    assert requirement.min_version == (2, 0, 0)
    assert "bwa-mem2" in (requirement.hint or "")


def test_version_pattern_ignores_launcher_noise() -> None:
    requirement = BwaMem2Adapter.spec.tools[0]
    assert requirement.version_pattern is not None
    raw = (
        'Looking to launch executable "/x/bin/bwa-mem2.avx2", simd = .avx2\n'
        'Launching executable "/x/bin/bwa-mem2.avx2"\n2.2.1\n'
    )
    match = re.search(requirement.version_pattern, raw)
    assert match and match.groups() == ("2", "2", "1")


# ---------------------------------------------------------------------------
# Planning
# ---------------------------------------------------------------------------


def test_plan_index_uses_bwamem2_binary_and_artifacts(tmp_path: Path) -> None:
    plan = BwaMem2Adapter().plan_index(
        IndexRequest(target=(_targets(tmp_path),)),
        PlanContext(workspace=tmp_path / "idx", index_dir=tmp_path / "idx"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[:2] == ["bwa-mem2", "index"]
    assert plan.artifacts == (
        "targets.0123",
        "targets.amb",
        "targets.ann",
        "targets.bwt.2bit.64",
        "targets.pac",
    )
    # BWA's .sa/.bwt artifacts are NOT what bwa-mem2 writes.
    assert "targets.sa" not in plan.artifacts and "targets.bwt" not in plan.artifacts


def test_plan_align_uses_bwamem2_mem(tmp_path: Path) -> None:
    plan = BwaMem2Adapter().plan_align(
        AlignRequest(query=(_reads(tmp_path),), target=(_targets(tmp_path),), threads=2),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    argv = list(plan.commands[0].argv)
    assert argv[:2] == ["bwa-mem2", "mem"]
    assert argv[argv.index("-t") + 1] == "2"
    assert argv[argv.index("-t") + 2].endswith("targets")


def test_bwamem2_shares_bwa_param_surface(tmp_path: Path) -> None:
    # The variant inherits BWA's planner: same params, same validations.
    with pytest.raises(Exception, match="bwa mem"):
        BwaMem2Adapter().plan_align(
            AlignRequest(
                query=(_reads(tmp_path),), target=(_targets(tmp_path),), params={"algorithm": "aln"}
            ),
            _index(),
            PlanContext(workspace=tmp_path / "work"),
        )


# ---------------------------------------------------------------------------
# Parsing: identical SAM → identical records as BWA
# ---------------------------------------------------------------------------


def test_parse_matches_bwa_record_for_record(tmp_path: Path) -> None:
    sam = tmp_path / "out.sam"
    sam.write_text(
        "@SQ\tSN:t1\tLN:600\n"
        "r1\t0\tt1\t101\t60\t10M2I3D5M\t*\t0\t0\tACGTACGTACGTACGTA\t*\tNM:i:5\tAS:i:80\n",
        encoding="utf-8",
    )
    request = AlignRequest(query=(_reads(tmp_path),), target=(_targets(tmp_path),))
    ctx = ParseContext(
        request=request,
        plan=AlignPlan(commands=(), stream=False, result_files=(sam,)),
        workspace=tmp_path,
    )
    from gseek.adapters.base import parse_sam_alignments

    bwa_records = list(parse_sam_alignments(ctx, None, secondary_mode="no"))
    mem2_records = list(BwaMem2Adapter().parse_align(ctx))
    assert mem2_records == bwa_records


def test_registered_as_builtin() -> None:
    import gseek
    from gseek.registry import _reset_for_tests

    _reset_for_tests(load_builtins=True)
    try:
        assert any(spec.name == "bwa-mem2" for spec in gseek.backends())
        fastq = {
            s.name
            for s in gseek.find(input=InputKind.FASTQ, output=OutputKind.ALIGNMENT, paired=True)
        }
        assert "bwa-mem2" in fastq
    finally:
        _reset_for_tests()


def test_plan_index_accepts_align_only_params(tmp_path: Path) -> None:
    """The index-building run must accept what the align-only rerun accepts."""
    index_dir = tmp_path / "index"
    plan = BwaMem2Adapter().plan_index(
        IndexRequest(target=(_targets(tmp_path),), params={"secondary": "all", "min_score": 20}),
        PlanContext(workspace=index_dir, index_dir=index_dir),
    )
    assert plan is not None
    assert plan.commands[0].argv[:2] == ("bwa-mem2", "index")
    assert plan.params == {}
