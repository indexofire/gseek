"""Real-Bowtie2 integration: build + align (unpaired/paired/local) through the API."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from gseek.api import align, replay, verify
from gseek.provenance import alignment_result_hash

pytestmark = pytest.mark.integration

FIXTURES = Path(__file__).parent.parent / "fixtures" / "bowtie2"


@pytest.fixture(scope="module")
def work(tmp_path_factory: pytest.TempPathFactory) -> Path:
    if shutil.which("bowtie2") is None or shutil.which("bowtie2-build") is None:
        pytest.skip("bowtie2 not installed")
    return tmp_path_factory.mktemp("bowtie2")


def test_bowtie2_unpaired_end_to_end(work: Path) -> None:
    result = align(
        query=FIXTURES / "reads.fq",
        target=FIXTURES / "ref.fa",
        backend="bowtie2",
        work_dir=work,
        manifest=work / "unpaired.json",
    )
    assert result.backend == "bowtie2"
    # AlignmentResult orders records canonically (by stable_key), not SAM order.
    assert sorted(r.query_id for r in result.records) == ["r_clip", "r_fwd", "r_mm", "r_rev"]
    mm = next(r for r in result.records if r.query_id == "r_mm")
    assert mm.identity == pytest.approx(99.0) and mm.tags["XM"] == "1"
    assert mm.target_length == 3000
    assert replay(str(work / "unpaired.json"), check=True, strict_paths=False).matches
    assert verify(str(work / "unpaired.json"), strict_paths=False) == ()


def test_bowtie2_paired(work: Path) -> None:
    result = align(
        query=(FIXTURES / "p1.fq", FIXTURES / "p2.fq"),
        target=FIXTURES / "ref.fa",
        backend="bowtie2",
        paired=True,
        work_dir=work,
    )
    assert len(result.records) == 2
    assert all(r.query_id == "pair" and r.identity == 100.0 for r in result.records)
    assert {r.target_start for r in result.records} == {400, 700}


def test_bowtie2_local_preset_with_secondary(work: Path) -> None:
    ref = "".join(
        line for line in (FIXTURES / "ref.fa").read_text().splitlines() if not line.startswith(">")
    )
    core = ref[3000 + 500 : 3000 + 560]  # a 60 bp slice of ctg2
    reads = work / "local_reads.fq"
    reads.write_text(
        "@rm_local\nTTTTTTTTTT" + core + "AAAAAAAAAA\n+\n" + "I" * 80 + "\n",
        encoding="utf-8",
    )
    result = align(
        query=reads,
        target=FIXTURES / "ref.fa",
        backend="bowtie2",
        params={"preset": "very-sensitive-local", "secondary": "all", "max_hits": 3},
        work_dir=work,
    )
    (hit,) = result.records
    assert hit.identity == pytest.approx(100.0)
    # local mode soft-clips the flanking noise at both ends (how much depends
    # on where the random noise happens to match the reference)
    assert hit.query_start is not None and hit.query_end is not None
    assert 0 < hit.query_start <= 10 and 70 <= hit.query_end < 80
    assert hit.query_length == 80


def test_bowtie2_deterministic_and_index_reused(work: Path) -> None:
    first = align(
        query=FIXTURES / "reads.fq", target=FIXTURES / "ref.fa", backend="bowtie2", work_dir=work
    )
    second = align(
        query=FIXTURES / "reads.fq", target=FIXTURES / "ref.fa", backend="bowtie2", work_dir=work
    )
    assert first.index is not None and second.index is not None
    assert second.index.cache_hit and first.index.key == second.index.key
    assert alignment_result_hash(first.records) == alignment_result_hash(second.records)


def test_bowtie2_no_hits_is_empty(work: Path) -> None:
    reads = work / "none.fq"
    reads.write_text("@x\n" + "ACGT" * 25 + "\n+\n" + "I" * 100 + "\n", encoding="utf-8")
    result = align(query=reads, target=FIXTURES / "ref.fa", backend="bowtie2", work_dir=work)
    assert result.records == ()
