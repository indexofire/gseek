"""Real-minibwa integration: index, SAM alignment, cache reuse and replay."""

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
    if shutil.which("minibwa") is None:
        pytest.skip("minibwa not installed")
    return tmp_path_factory.mktemp("minibwa")


def test_minibwa_unpaired_index_reuse_and_replay(work: Path) -> None:
    store = IndexStore(work / "cache-unpaired")
    manifest = work / "unpaired.json"
    first = align(
        query=FIXTURES / "bowtie2" / "reads.fq",
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="minibwa",
        store=store,
        work_dir=work / "unpaired-1",
        manifest=manifest,
    )
    assert first.backend == "minibwa"
    assert first.index is not None
    assert first.index.cache_hit is False
    assert sorted(r.query_id for r in first.records) == ["r_clip", "r_fwd", "r_mm", "r_rev"]
    mm = next(r for r in first.records if r.query_id == "r_mm")
    assert mm.identity == pytest.approx(99.0)
    assert mm.tags["identity_method"] == "sam_nm"
    assert mm.tags["NM"] == "1"
    assert first.manifest is not None
    assert [command.phase for command in first.manifest.commands] == ["index", "align"]
    assert any("index" in command.argv[:2] for command in first.manifest.commands)
    assert verify(manifest) == ()
    replayed = replay(str(manifest), check=True, store=store)
    assert replayed.matches is True

    second = align(
        query=FIXTURES / "bowtie2" / "reads.fq",
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="minibwa",
        store=store,
        work_dir=work / "unpaired-2",
    )
    assert second.index is not None and second.index.cache_hit is True
    assert second.manifest is not None
    assert [command.phase for command in second.manifest.commands] == ["align"]
    assert alignment_result_hash(first.records) == alignment_result_hash(second.records)


def test_minibwa_paired_and_preset(work: Path) -> None:
    result = align(
        query=(FIXTURES / "bowtie2" / "p1.fq", FIXTURES / "bowtie2" / "p2.fq"),
        target=FIXTURES / "bowtie2" / "ref.fa",
        backend="minibwa",
        paired=True,
        params={"preset": "sr"},
        store=IndexStore(work / "cache-paired"),
        work_dir=work / "paired",
    )
    assert result.index is not None
    assert result.records
    assert all(r.target_id in {"ctg1", "ctg2"} for r in result.records)


def test_minibwa_policy_none_requires_index(work: Path) -> None:
    from gseek.errors import UnsupportedFeatureError

    with pytest.raises(UnsupportedFeatureError, match="index"):
        align(
            query=FIXTURES / "bowtie2" / "reads.fq",
            target=FIXTURES / "bowtie2" / "ref.fa",
            backend="minibwa",
            index="none",
            work_dir=work / "none",
        )
