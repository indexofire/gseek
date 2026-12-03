"""Real-BWA-MEM2 integration: index + mem through the public API."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from gseek.api import align, replay

pytestmark = pytest.mark.integration

FIXTURES = Path(__file__).parent.parent / "fixtures" / "bowtie2"  # same genomes/reads work


@pytest.fixture(scope="module")
def work(tmp_path_factory: pytest.TempPathFactory) -> Path:
    if shutil.which("bwa-mem2") is None:
        pytest.skip("bwa-mem2 not installed")
    return tmp_path_factory.mktemp("bwamem2")


def test_bwamem2_end_to_end(work: Path) -> None:
    result = align(
        query=FIXTURES / "reads.fq",
        target=FIXTURES / "ref.fa",
        backend="bwa-mem2",
        work_dir=work,
        manifest=work / "mem2.json",
    )
    assert result.backend == "bwa-mem2"
    assert sorted(r.query_id for r in result.records) == ["r_clip", "r_fwd", "r_mm", "r_rev"]
    mm = next(r for r in result.records if r.query_id == "r_mm")
    assert mm.identity == pytest.approx(99.0) and mm.tags["identity_method"] == "sam_nm"
    clip = next(r for r in result.records if r.query_id == "r_clip")
    assert clip.query_start == 10 and clip.gap_count == 0  # soft-clipped, not an insertion
    assert replay(str(work / "mem2.json"), check=True, strict_paths=False).matches


def test_bwamem2_index_artifacts_are_validated(work: Path) -> None:
    result = align(
        query=FIXTURES / "reads.fq", target=FIXTURES / "ref.fa", backend="bwa-mem2", work_dir=work
    )
    assert result.index is not None and result.index.cache_hit
    assert result.index.artifacts == (
        "targets.0123",
        "targets.amb",
        "targets.ann",
        "targets.bwt.2bit.64",
        "targets.pac",
    )
