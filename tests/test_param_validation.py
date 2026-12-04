"""Numeric/enum param validation: option-like values never reach tool argv."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from gseek.adapter import AlignRequest, DistanceRequest, IndexRequest, PlanContext
from gseek.adapters.base import NumericParam, check_numeric_params
from gseek.adapters.blast import BlastAdapter
from gseek.adapters.bowtie2 import Bowtie2Adapter
from gseek.adapters.bwa import BwaAdapter
from gseek.adapters.diamond import DiamondAdapter
from gseek.adapters.mash import MashAdapter
from gseek.adapters.mummer import MummerAdapter
from gseek.adapters.sourmash import SourmashAdapter
from gseek.errors import UnsupportedFeatureError
from gseek.model import IndexRef
from gseek.types import JsonValue

INJECTED = "--no-self-hits"


def _fasta(tmp_path: Path, name: str, body: str = "ACGTACGTACGT") -> Path:
    path = tmp_path / name
    path.write_text(f">s1\n{body}\n", encoding="utf-8")
    return path


def _index(adapter: str, entry: str = "targets") -> IndexRef:
    return IndexRef(
        key="a" * 64,
        adapter=adapter,
        adapter_version="1",
        entry=entry,
        source_sha256="b" * 64,
    )


def _ctx(tmp_path: Path) -> PlanContext:
    return PlanContext(workspace=tmp_path / "work", index_dir=tmp_path / "idx")


def _align(tmp_path: Path, params: dict[str, JsonValue]) -> AlignRequest:
    return AlignRequest(
        query=(_fasta(tmp_path, "query.fa"),),
        target=(_fasta(tmp_path, "targets.fa"),),
        params=params,
    )


def _distance(tmp_path: Path, params: dict[str, JsonValue]) -> DistanceRequest:
    return DistanceRequest(
        query=(_fasta(tmp_path, "query.fa"),),
        reference=(_fasta(tmp_path, "ref.fa"),),
        params=params,
    )


# ---------------------------------------------------------------------------
# Shared helper
# ---------------------------------------------------------------------------


def test_check_numeric_params_accepts_in_range_numbers() -> None:
    specs = {
        "n": NumericParam(integer=True, minimum=1),
        "x": NumericParam(minimum=0, maximum=1),
        "e": NumericParam(minimum=0, exclusive_minimum=True),
    }
    check_numeric_params({"n": 3, "x": 0.5, "e": 1e-10}, specs, backend="test")
    check_numeric_params({}, specs, backend="test")


@pytest.mark.parametrize(
    "params",
    [
        {"n": INJECTED},
        {"n": "5"},
        {"n": True},
        {"n": 1.5},
        {"n": 0},
        {"n": None},
        {"x": math.nan},
        {"x": math.inf},
        {"x": 1.5},
        {"x": [0.1]},
        {"e": 0},
    ],
)
def test_check_numeric_params_rejects_bad_values(params: dict[str, JsonValue]) -> None:
    specs = {
        "n": NumericParam(integer=True, minimum=1),
        "x": NumericParam(minimum=0, maximum=1),
        "e": NumericParam(minimum=0, exclusive_minimum=True),
    }
    with pytest.raises(UnsupportedFeatureError, match=next(iter(params))):
        check_numeric_params(params, specs, backend="test")


def test_check_numeric_params_allows_null_when_nullable() -> None:
    check_numeric_params({"n": None}, {"n": NumericParam(nullable=True)}, backend="test")


# ---------------------------------------------------------------------------
# DIAMOND (the reported finding)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("key", ["evalue", "max_targets", "min_identity", "query_cover"])
def test_diamond_rejects_option_like_numeric_values(tmp_path: Path, key: str) -> None:
    with pytest.raises(UnsupportedFeatureError, match=key):
        DiamondAdapter().plan_align(
            _align(tmp_path, {key: INJECTED}), _index("diamond"), _ctx(tmp_path)
        )


@pytest.mark.parametrize(
    "params",
    [
        {"evalue": 0},
        {"evalue": -1.0},
        {"max_targets": -1},
        {"max_targets": 2.5},
        {"max_targets": True},
        {"min_identity": 101},
        {"query_cover": -5},
        {"evalue": None},
    ],
)
def test_diamond_rejects_out_of_range_values(tmp_path: Path, params: dict[str, JsonValue]) -> None:
    with pytest.raises(UnsupportedFeatureError, match=next(iter(params))):
        DiamondAdapter().plan_align(_align(tmp_path, params), _index("diamond"), _ctx(tmp_path))


def test_diamond_accepts_zero_max_targets_for_all_hits(tmp_path: Path) -> None:
    plan = DiamondAdapter().plan_align(
        _align(tmp_path, {"max_targets": 0}), _index("diamond"), _ctx(tmp_path)
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("--max-target-seqs") + 1] == "0"


def test_diamond_keeps_null_optional_filters(tmp_path: Path) -> None:
    plan = DiamondAdapter().plan_align(
        _align(tmp_path, {"min_identity": None, "query_cover": None}),
        _index("diamond"),
        _ctx(tmp_path),
    )
    assert "--id" not in plan.commands[0].argv
    assert "--query-cover" not in plan.commands[0].argv


# ---------------------------------------------------------------------------
# BLAST
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "key",
    [
        "evalue",
        "max_targets",
        "max_target_seqs",
        "min_identity",
        "perc_identity",
        "culling_limit",
        "max_hsps",
        "qcov_hsp_perc",
        "word_size",
        "strand",
        "dust",
    ],
)
def test_blast_rejects_option_like_values(tmp_path: Path, key: str) -> None:
    with pytest.raises(UnsupportedFeatureError, match=key):
        BlastAdapter().plan_align(
            _align(tmp_path, {key: INJECTED}), _index("blast"), _ctx(tmp_path)
        )


def test_blast_rejects_option_like_seg(tmp_path: Path) -> None:
    request = _align(tmp_path, {"task": "blastp", "seg": INJECTED})
    with pytest.raises(UnsupportedFeatureError, match="seg"):
        BlastAdapter().plan_align(request, None, _ctx(tmp_path))


def test_blast_accepts_valid_strand_and_dust(tmp_path: Path) -> None:
    plan = BlastAdapter().plan_align(
        _align(tmp_path, {"strand": "plus", "dust": "20 64 1", "word_size": 11}),
        _index("blast"),
        _ctx(tmp_path),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-strand") + 1] == "plus"
    assert argv[argv.index("-dust") + 1] == "20 64 1"
    assert argv[argv.index("-word_size") + 1] == "11"


# ---------------------------------------------------------------------------
# BWA / BWA-MEM2
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "key",
    [
        "min_score",
        "k",
        "w",
        "A",
        "B",
        "O",
        "E",
        "L",
        "c",
        "D",
        "W",
        "m",
        "x",
        "H",
        "batch_bases",
        "verbosity",
    ],
)
def test_bwa_rejects_option_like_values(tmp_path: Path, key: str) -> None:
    with pytest.raises(UnsupportedFeatureError, match=key):
        BwaAdapter().plan_align(_align(tmp_path, {key: INJECTED}), _index("bwa"), _ctx(tmp_path))


def test_bwa_accepts_pair_penalties_and_presets(tmp_path: Path) -> None:
    plan = BwaAdapter().plan_align(
        _align(tmp_path, {"O": "6,6", "E": 1, "L": "5,5", "x": "ont2d", "D": 0.5, "H": "@CO\tx"}),
        _index("bwa"),
        _ctx(tmp_path),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-O") + 1] == "6,6"
    assert argv[argv.index("-E") + 1] == "1"
    assert argv[argv.index("-x") + 1] == "ont2d"


@pytest.mark.parametrize("params", [{"block_size": INJECTED}, {"algorithm": INJECTED}])
def test_bwa_align_rejects_bad_index_params(tmp_path: Path, params: dict[str, JsonValue]) -> None:
    with pytest.raises(UnsupportedFeatureError, match=next(iter(params))):
        BwaAdapter().plan_align(_align(tmp_path, params), _index("bwa"), _ctx(tmp_path))


def test_bwa_accepts_pbref_preset(tmp_path: Path) -> None:
    plan = BwaAdapter().plan_align(_align(tmp_path, {"x": "pbref"}), _index("bwa"), _ctx(tmp_path))
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-x") + 1] == "pbref"


@pytest.mark.parametrize(
    "params",
    [
        {"block_size": INJECTED},
        {"block_size": 0},
        {"block_size": "10X"},
        {"block_size": "-5M"},
        {"algorithm": INJECTED},
    ],
)
def test_bwa_index_rejects_bad_params(tmp_path: Path, params: dict[str, JsonValue]) -> None:
    with pytest.raises(UnsupportedFeatureError, match=next(iter(params))):
        BwaAdapter().plan_index(
            IndexRequest(target=(_fasta(tmp_path, "targets.fa"),), params=params),
            _ctx(tmp_path),
        )


@pytest.mark.parametrize("value", [10000000, "10000000", "10M", "512k", "1G"])
def test_bwa_index_accepts_block_size_units(tmp_path: Path, value: JsonValue) -> None:
    plan = BwaAdapter().plan_index(
        IndexRequest(target=(_fasta(tmp_path, "targets.fa"),), params={"block_size": value}),
        _ctx(tmp_path),
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("-b") + 1] == str(value)


# ---------------------------------------------------------------------------
# Bowtie 2
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("value", [INJECTED, "L", "X,0,-0.6", 5, "L,0,-0.6;", "-L,0,1"])
def test_bowtie2_rejects_bad_score_min(tmp_path: Path, value: JsonValue) -> None:
    with pytest.raises(UnsupportedFeatureError, match="score_min"):
        Bowtie2Adapter().plan_align(
            _align(tmp_path, {"score_min": value}), _index("bowtie2"), _ctx(tmp_path)
        )


@pytest.mark.parametrize(
    "value",
    [
        "L,0,-0.6",
        "G,20,8",
        "C,-18,0",
        "S,1.5,.3",
        "C,-18",
        "Linear,0,-0.6",
        "L,0,-6e-1",
        "L,-0.6,-0.6,-30,0",
    ],
)
def test_bowtie2_accepts_score_min_functions(tmp_path: Path, value: str) -> None:
    plan = Bowtie2Adapter().plan_align(
        _align(tmp_path, {"score_min": value}), _index("bowtie2"), _ctx(tmp_path)
    )
    argv = list(plan.commands[0].argv)
    assert argv[argv.index("--score-min") + 1] == value


# ---------------------------------------------------------------------------
# MUMmer
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("key", ["min_cluster", "min_match"])
def test_mummer_rejects_option_like_values(tmp_path: Path, key: str) -> None:
    with pytest.raises(UnsupportedFeatureError, match=key):
        MummerAdapter().plan_align(_align(tmp_path, {key: INJECTED}), None, _ctx(tmp_path))


# ---------------------------------------------------------------------------
# mash
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("key", ["k", "sketch_size", "seed", "max_distance"])
def test_mash_rejects_option_like_values(tmp_path: Path, key: str) -> None:
    with pytest.raises(UnsupportedFeatureError, match=key):
        MashAdapter().plan_distance(_distance(tmp_path, {key: INJECTED}), None, _ctx(tmp_path))


@pytest.mark.parametrize("key", ["k", "sketch_size", "seed"])
def test_mash_index_rejects_option_like_values(tmp_path: Path, key: str) -> None:
    with pytest.raises(UnsupportedFeatureError, match=key):
        MashAdapter().plan_index(
            IndexRequest(target=(_fasta(tmp_path, "targets.fa"),), params={key: INJECTED}),
            _ctx(tmp_path),
        )


@pytest.mark.parametrize("params", [{"k": 0}, {"k": 33}, {"max_distance": 1.5}])
def test_mash_rejects_out_of_range_values(tmp_path: Path, params: dict[str, JsonValue]) -> None:
    with pytest.raises(UnsupportedFeatureError, match=next(iter(params))):
        MashAdapter().plan_distance(_distance(tmp_path, params), None, _ctx(tmp_path))


# ---------------------------------------------------------------------------
# sourmash
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "params",
    [
        {"k": INJECTED},
        {"scaled": INJECTED},
        {"k": "21,num=5"},
        {"scaled": "100,abund"},
        {"threshold": INJECTED},
        {"num_results": INJECTED},
        {"mode": "gather", "threshold_bp": INJECTED},
    ],
)
def test_sourmash_rejects_option_like_values(tmp_path: Path, params: dict[str, JsonValue]) -> None:
    key = next(key for key in params if key != "mode")
    with pytest.raises(UnsupportedFeatureError, match=key):
        SourmashAdapter().plan_distance(_distance(tmp_path, params), None, _ctx(tmp_path))


@pytest.mark.parametrize("params", [{"k": INJECTED}, {"scaled": "1000,abund"}])
def test_sourmash_index_rejects_bad_sketch_params(
    tmp_path: Path, params: dict[str, JsonValue]
) -> None:
    with pytest.raises(UnsupportedFeatureError, match=next(iter(params))):
        SourmashAdapter().plan_index(
            IndexRequest(target=(_fasta(tmp_path, "targets.fa"),), params=params),
            _ctx(tmp_path),
        )
