"""Real-FastANI integration: all-vs-all ANI through the public API."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from gseek.api import distance, replay, verify
from gseek.provenance import distance_result_hash

pytestmark = pytest.mark.integration

FIXTURES = Path(__file__).parent.parent / "fixtures" / "fastani"


@pytest.fixture(scope="module")
def work(tmp_path_factory: pytest.TempPathFactory) -> Path:
    if shutil.which("fastANI") is None:
        pytest.skip("fastANI not installed")
    return tmp_path_factory.mktemp("fastani")


def test_fastani_all_vs_all(work: Path) -> None:
    result = distance(
        query=(FIXTURES / "q_close.fna", FIXTURES / "q_mid.fna", FIXTURES / "q_far.fna"),
        reference=(FIXTURES / "ref1.fna", FIXTURES / "ref2.fna"),
        backend="fastani",
        index="none",
        work_dir=work,
        manifest=work / "ani.json",
    )
    assert result.backend == "fastani"
    pairs = {(r.query_id, r.reference_id) for r in result.records}
    assert pairs == {("q_close.fna", "ref1.fna"), ("q_mid.fna", "ref2.fna")}  # q_far below 80%
    close = next(r for r in result.records if r.query_id == "q_close.fna")
    assert close.ani is not None
    assert 97.0 < close.ani < 98.5
    assert close.aligned_fraction == pytest.approx(1.0)
    assert replay(str(work / "ani.json"), check=True, strict_paths=False).matches
    assert verify(str(work / "ani.json"), strict_paths=False) == ()


def test_fastani_single_pair(work: Path) -> None:
    first = distance(
        query=FIXTURES / "q_close.fna",
        reference=FIXTURES / "ref1.fna",
        backend="fastani",
        work_dir=work,
    )
    second = distance(
        query=FIXTURES / "q_close.fna",
        reference=FIXTURES / "ref1.fna",
        backend="fastani",
        work_dir=work,
    )
    assert len(first.records) == 1
    assert distance_result_hash(first.records) == distance_result_hash(second.records)


def test_fastani_distant_pair_is_empty_not_an_error(work: Path) -> None:
    result = distance(
        query=FIXTURES / "q_far.fna",
        reference=FIXTURES / "ref1.fna",
        backend="fastani",
        work_dir=work,
    )
    assert result.records == ()
