"""Real-strobealign integration: SAM alignment through the public API."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from gseek.api import align, replay, verify
from gseek.index import IndexStore
from gseek.provenance import alignment_result_hash

pytestmark = pytest.mark.integration

FIXTURES = Path(__file__).parent.parent / "fixtures"


@pytest.fixture(scope="module")
def work(tmp_path_factory: pytest.TempPathFactory) -> Path:
    if shutil.which("strobealign") is None:
        pytest.skip("strobealign not installed")
    return tmp_path_factory.mktemp("strobealign")


def test_strobealign_unpaired_end_to_end(work: Path) -> None:
    result = align(
        query=FIXTURES / "bowtie2" / "reads.fq",
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="strobealign",
        work_dir=work,
        manifest=work / "unpaired.json",
    )
    assert result.backend == "strobealign"
    assert result.index is None
    assert sorted(r.query_id for r in result.records) == ["r_clip", "r_fwd", "r_mm", "r_rev"]
    mm = next(r for r in result.records if r.query_id == "r_mm")
    assert mm.identity == pytest.approx(99.0)
    assert mm.tags["identity_method"] == "sam_nm"
    assert mm.tags["NM"] == "1"
    assert replay(str(work / "unpaired.json"), check=True).matches
    assert verify(str(work / "unpaired.json")) == ()


def test_strobealign_paired(work: Path) -> None:
    result = align(
        query=(FIXTURES / "bowtie2" / "p1.fq", FIXTURES / "bowtie2" / "p2.fq"),
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="strobealign",
        paired=True,
        work_dir=work,
    )
    assert result.records
    assert all(r.target_id in {"ctg1", "ctg2"} for r in result.records)


def test_strobealign_optional_index_is_cached_and_matches_on_the_fly(work: Path) -> None:
    store = IndexStore(work / "cache-indexed")
    manifest = work / "indexed.json"
    indexed = align(
        query=FIXTURES / "bowtie2" / "reads.fq",
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="strobealign",
        params={"read_length": 100},
        store=store,
        work_dir=work / "indexed-1",
        manifest=manifest,
    )
    assert indexed.index is not None
    assert indexed.index.cache_hit is False
    assert indexed.manifest is not None
    assert [command.phase for command in indexed.manifest.commands] == ["index", "align"]
    assert any("--create-index" in command.argv for command in indexed.manifest.commands)
    assert verify(manifest) == ()
    replayed = replay(str(manifest), check=True, store=store)
    assert replayed.matches is True

    again = align(
        query=FIXTURES / "bowtie2" / "reads.fq",
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="strobealign",
        params={"read_length": 100},
        store=store,
        work_dir=work / "indexed-2",
    )
    assert again.index is not None and again.index.cache_hit is True
    assert again.manifest is not None
    assert [command.phase for command in again.manifest.commands] == ["align"]
    assert alignment_result_hash(indexed.records) == alignment_result_hash(again.records)

    on_fly = align(
        query=FIXTURES / "bowtie2" / "reads.fq",
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="strobealign",
        work_dir=work / "on-fly",
    )
    assert on_fly.index is None
    assert alignment_result_hash(on_fly.records) == alignment_result_hash(indexed.records)


def test_strobealign_index_policy_none_with_read_length_still_maps(work: Path) -> None:
    result = align(
        query=FIXTURES / "bowtie2" / "reads.fq",
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="strobealign",
        params={"read_length": 100},
        index="none",
        work_dir=work / "none-index",
    )
    assert result.index is None
    assert result.records


def test_strobealign_deterministic_and_no_persistent_index(work: Path) -> None:
    first = align(
        query=FIXTURES / "bowtie2" / "reads.fq",
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="strobealign",
        work_dir=work,
    )
    second = align(
        query=FIXTURES / "bowtie2" / "reads.fq",
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="strobealign",
        work_dir=work,
    )
    assert first.index is None and second.index is None
    assert alignment_result_hash(first.records) == alignment_result_hash(second.records)


def test_strobealign_no_hits_is_empty(work: Path) -> None:
    reads = work / "none.fq"
    reads.write_text("@x\n" + "ACGT" * 25 + "\n+\n" + "I" * 100 + "\n", encoding="utf-8")
    result = align(
        query=reads,
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="strobealign",
        work_dir=work,
    )
    assert result.records == ()
