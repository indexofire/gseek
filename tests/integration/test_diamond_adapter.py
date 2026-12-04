"""Real-DIAMOND integration: makedb + blastp/blastx through the public API."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from gseek.api import align, replay, verify
from gseek.provenance import alignment_result_hash

pytestmark = pytest.mark.integration

FIXTURES = Path(__file__).parent.parent / "fixtures" / "diamond"


@pytest.fixture(scope="module")
def diamond_env(tmp_path_factory: pytest.TempPathFactory) -> Path:
    if shutil.which("diamond") is None:
        pytest.skip("diamond not installed")
    return tmp_path_factory.mktemp("diamond")


def test_diamond_blastp_end_to_end(diamond_env: Path) -> None:
    result = align(
        query=FIXTURES / "query.faa",
        target=FIXTURES / "refs.faa",
        backend="diamond",
        work_dir=diamond_env,
        manifest=diamond_env / "blastp.json",
    )
    assert result.backend == "diamond"
    assert {(r.query_id, r.target_id) for r in result.records} == {
        ("qA_test", "refA"),
        ("qB_test", "refB"),
    }
    best = next(r for r in result.records if r.query_id == "qA_test")
    assert best.identity == pytest.approx(98.9)
    assert best.gap_count == 1 and best.gap_openings == 1
    assert best.matches == 280 - 2 - 1
    assert best.target_start == 0 and best.target_end == 280
    assert replay(str(diamond_env / "blastp.json"), check=True).matches
    assert verify(str(diamond_env / "blastp.json")) == ()


def test_diamond_blastx_dna_query(diamond_env: Path) -> None:
    result = align(
        query=FIXTURES / "query.fna",
        target=FIXTURES / "refs.faa",
        backend="diamond",
        params={"task": "blastx"},
        work_dir=diamond_env,
    )
    refc = next(r for r in result.records if r.target_id == "refC")
    assert refc.identity == 100.0
    assert refc.query_length == 723 and refc.query_end == 540  # nucleotide coordinates
    assert refc.target_length == 180 and refc.target_end == 180  # amino-acid coordinates


def test_diamond_index_reuse_is_deterministic(diamond_env: Path) -> None:
    first = align(
        query=FIXTURES / "query.faa",
        target=FIXTURES / "refs.faa",
        backend="diamond",
        work_dir=diamond_env,
    )
    second = align(
        query=FIXTURES / "query.faa",
        target=FIXTURES / "refs.faa",
        backend="diamond",
        work_dir=diamond_env,
    )
    # An earlier test in this module already built the content-addressed index
    # for these targets, so both runs resolve to the same cached key.
    assert first.index is not None and second.index is not None
    assert first.index.key == second.index.key
    assert first.index.cache_hit and second.index.cache_hit
    assert alignment_result_hash(first.records) == alignment_result_hash(second.records)


def test_diamond_empty_result(diamond_env: Path) -> None:
    none = diamond_env / "none.faa"
    none.write_text(">q\nWWWWWWWWWW\n", encoding="utf-8")
    result = align(
        query=none, target=FIXTURES / "refs.faa", backend="diamond", work_dir=diamond_env
    )
    assert result.records == ()


def test_diamond_blastx_reverse_frame_reports_minus_strand(diamond_env: Path) -> None:
    """A reverse-complement nucleotide query hits a protein reference through a
    reverse frame: the protein subject never descends, so the strand must come
    from the query coordinates (qstart > qend)."""
    import random

    codons = {
        "A": "GCT",
        "C": "TGT",
        "D": "GAT",
        "E": "GAA",
        "F": "TTT",
        "G": "GGT",
        "H": "CAT",
        "I": "ATT",
        "K": "AAA",
        "L": "CTG",
        "M": "ATG",
        "N": "AAT",
        "P": "CCT",
        "Q": "CAA",
        "R": "CGT",
        "S": "TCT",
        "T": "ACT",
        "V": "GTT",
        "W": "TGG",
        "Y": "TAT",
    }
    rng = random.Random(20261204)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    protein = "M" + "".join(rng.choice(alphabet) for _ in range(119))
    coding = "".join(codons[aa] for aa in protein)
    complement = str.maketrans("ACGT", "TGCA")
    (diamond_env / "protein.faa").write_text(f">prot\n{protein}\n", encoding="utf-8")
    (diamond_env / "reverse.fna").write_text(
        f">qrev\n{coding.translate(complement)[::-1]}\n", encoding="utf-8"
    )
    result = align(
        query=diamond_env / "reverse.fna",
        target=diamond_env / "protein.faa",
        backend="diamond",
        params={"task": "blastx"},
        work_dir=diamond_env,
    )
    (record,) = result.records
    assert record.strand.value == "-"
    assert (record.query_start, record.query_end) == (0, len(coding))
    assert (record.target_start, record.target_end) == (0, len(protein))
    assert record.identity == pytest.approx(100.0)
