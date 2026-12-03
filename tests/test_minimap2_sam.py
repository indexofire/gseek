"""minimap2 SAM output (``output_format="sam"``) on the shared SAM parser."""

from __future__ import annotations

from pathlib import Path

import pytest

from gseek.adapter import AlignPlan, AlignRequest, ParseContext, PlanContext
from gseek.adapters.minimap2 import Minimap2Adapter
from gseek.errors import UnsupportedFeatureError
from gseek.model import IndexRef
from gseek.types import Strand

FIXTURES = Path(__file__).parent / "fixtures" / "minimap2_sam"
BOWTIE = Path(__file__).parent / "fixtures" / "bowtie2"


def _reads(tmp_path: Path, name: str = "reads.fq") -> Path:
    path = tmp_path / name
    path.write_text("@r\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
    return path


def _index() -> IndexRef:
    return IndexRef(
        key="c" * 64,
        adapter="minimap2",
        adapter_version="1",
        entry="targets.mmi",
        source_sha256="d" * 64,
    )


def _parse(stream_lines: list[str], tmp_path: Path, **params) -> list:
    request = AlignRequest(
        query=(_reads(tmp_path),),
        target=(_reads(tmp_path, "t.fa"),),
        params={"preset": "sr", "output_format": "sam", **params},
    )
    ctx = ParseContext(
        request=request,
        plan=AlignPlan(commands=(), stream=True),
        workspace=tmp_path,
        index=_index(),
    )
    return list(Minimap2Adapter().parse_align(ctx, iter(stream_lines)))


def _sam_lines(name: str) -> list[str]:
    return FIXTURES.joinpath(name).read_text(encoding="utf-8").splitlines()


# ---------------------------------------------------------------------------
# Planning
# ---------------------------------------------------------------------------


def test_plan_sam_adds_a_and_hit_only(tmp_path: Path) -> None:
    plan = Minimap2Adapter().plan_align(
        AlignRequest(
            query=(_reads(tmp_path),),
            target=(_reads(tmp_path, "t.fa"),),
            params={"preset": "sr", "output_format": "sam"},
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    argv = list(plan.commands[0].argv)
    assert "-a" in argv
    assert "--sam-hit-only" in argv
    assert "--secondary=no" in argv  # default, as in PAF mode
    assert plan.stream is True  # SAM goes to stdout like PAF


def test_plan_paf_default_has_no_sam_flags(tmp_path: Path) -> None:
    plan = Minimap2Adapter().plan_align(
        AlignRequest(
            query=(_reads(tmp_path),), target=(_reads(tmp_path, "t.fa"),), params={"preset": "sr"}
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    argv = list(plan.commands[0].argv)
    assert "-a" not in argv and "--sam-hit-only" not in argv


def test_plan_sam_keeps_secondary_all_and_md_eqx(tmp_path: Path) -> None:
    plan = Minimap2Adapter().plan_align(
        AlignRequest(
            query=(_reads(tmp_path),),
            target=(_reads(tmp_path, "t.fa"),),
            params={
                "preset": "sr",
                "output_format": "sam",
                "secondary": "all",
                "md": True,
                "eqx": True,
            },
        ),
        _index(),
        PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx"),
    )
    argv = list(plan.commands[0].argv)
    assert "--secondary=no" not in argv
    assert "--MD" in argv and "--eqx" in argv


def test_invalid_output_format_rejected(tmp_path: Path) -> None:
    with pytest.raises(UnsupportedFeatureError, match="output_format"):
        Minimap2Adapter().plan_align(
            AlignRequest(
                query=(_reads(tmp_path),),
                target=(_reads(tmp_path, "t.fa"),),
                params={"preset": "sr", "output_format": "bam"},
            ),
            _index(),
            PlanContext(workspace=tmp_path / "work"),
        )


# ---------------------------------------------------------------------------
# Parsing: real minimap2 2.31 SAM
# ---------------------------------------------------------------------------


def test_parse_real_sam_unpaired(tmp_path: Path) -> None:
    records = _parse(_sam_lines("unpaired.sam"), tmp_path)
    assert [r.query_id for r in records] == ["r_fwd", "r_rev", "r_mm", "r_clip"]
    fwd = records[0]
    assert fwd.identity_method == "sam_nm"
    assert fwd.target_length == 3000  # from the @SQ header
    assert (fwd.query_start, fwd.query_end, fwd.target_start, fwd.target_end) == (0, 100, 100, 200)
    assert fwd.tags["tp"] == "P" and fwd.tags["de"] == "0"  # type char dropped: de:f:0
    rev = records[1]
    assert rev.strand is Strand.MINUS and rev.target_start == 600
    mm = records[2]
    assert mm.identity == pytest.approx(99.0) and mm.tags["NM"] == "1"
    clip = records[3]
    assert (clip.query_start, clip.query_end, clip.target_start, clip.target_end) == (
        10,
        100,
        1500,
        1590,
    )


def test_parse_real_sam_paired(tmp_path: Path) -> None:
    records = _parse(_sam_lines("paired.sam"), tmp_path)
    assert [(r.query_id, r.target_start) for r in records] == [("pair", 400), ("pair", 700)]


def test_parse_real_sam_chimeric_supplementary_with_hard_clip(tmp_path: Path) -> None:
    records = _parse(_sam_lines("chimeric.sam"), tmp_path)
    assert len(records) == 2
    primary, supplementary = records
    assert primary.is_primary and not primary.is_supplementary
    assert (primary.query_start, primary.query_end) == (0, 200)  # 200M200S
    assert supplementary.is_supplementary and supplementary.is_primary  # tp:A:P + SA
    # 200H200M: hard-clipped SEQ must still map back onto the 400 bp read.
    assert supplementary.query_length == 400
    assert (supplementary.query_start, supplementary.query_end) == (200, 400)
    assert supplementary.target_start == 2000
    assert "SA" in supplementary.tags


def test_sam_and_paf_agree_on_coordinates_and_identity(tmp_path: Path) -> None:
    paf_lines = FIXTURES.joinpath("unpaired.paf").read_text(encoding="utf-8").splitlines()
    request = AlignRequest(
        query=(_reads(tmp_path),), target=(_reads(tmp_path, "t.fa"),), params={"preset": "sr"}
    )
    ctx = ParseContext(
        request=request,
        plan=AlignPlan(commands=(), stream=True),
        workspace=tmp_path,
        index=_index(),
    )
    paf = list(Minimap2Adapter().parse_align(ctx, iter(paf_lines)))
    sam = _parse(_sam_lines("unpaired.sam"), tmp_path)
    assert len(paf) == len(sam) == 4
    for p, s in zip(paf, sam, strict=True):
        assert p.query_id == s.query_id and p.strand == s.strand
        assert (p.query_start, p.query_end, p.target_start, p.target_end) == (
            s.query_start,
            s.query_end,
            s.target_start,
            s.target_end,
        )
        assert p.identity == pytest.approx(s.identity)
        assert p.mapq == s.mapq


def test_sam_secondary_rows_dropped_by_default_kept_when_all(tmp_path: Path) -> None:
    # A synthetic secondary row (FLAG 256) next to a primary.
    lines = [
        "@SQ\tSN:ctg1\tLN:3000",
        "r\t0\tctg1\t101\t60\t100M\t*\t0\t0\t*\t*\tNM:i:0\ttp:A:P",
        "r\t256\tctg1\t2101\t0\t100M\t*\t0\t0\t*\t*\tNM:i:0\ttp:A:S",
    ]
    assert len(_parse(lines, tmp_path)) == 1
    assert len(_parse(lines, tmp_path, secondary="all")) == 2
