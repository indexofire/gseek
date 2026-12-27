"""in-silico PCR (isPCR) — primer pairs in, amplicons out.

The default build uses the bundled Rust q-gram scanner; a pure-Python
seed-and-verify engine remains as the fallback, so any consumer (gspec, gside,
scripts) can ask "does this pair amplify, and what is the product size" without
adding an exonerate/ipcress dependency.

Behaviour pinned here:

- a pair amplifies when the forward primer matches the forward strand and the
  reverse primer's reverse complement matches the forward strand *downstream*
  of it, with the product inside the pair's size window;
- mismatches are allowed on both primers, counted per primer, never silently;
- both strands are searched: a pair whose primers sit on the minus strand
  amplifies as well (coordinates are reported on the forward strand);
- products spanning contigs do not exist (one contig per amplicon);
- IUPAC ambiguity codes in a primer match any base; an ambiguity code in the
  *target* never matches (it is not a concrete base);
- zero-amplification files report zero amplicons instead of failing.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, cast

import pytest

from gseek.errors import InputError, UsageError
from gseek.ispcr import (
    ISPCR_SCHEMA,
    PRIMERS_SCHEMA,
    Amplicon,
    PrimerPair,
    ispcr,
    positive_pairs,
    read_primers,
    reverse_complement,
)

FWD = "ACGTACGTACGTACGTACGT"  # 20 nt
REV = "TTTTGGGGCCCCAAAATTTT"  # 20 nt


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def _genome(tmp_path: Path, sequence: str, name: str = "ctg1") -> Path:
    return _write(tmp_path / "genome.fna", f">{name}\n{sequence}\n")


def _rc(sequence: str) -> str:
    table = str.maketrans("ACGTacgt", "TGCAtgca")
    return sequence.translate(table)[::-1]


def test_amplicon_is_found_with_expected_coordinates_and_size(tmp_path: Path) -> None:
    spacer = "A" * 200
    genome = _genome(tmp_path, "C" * 50 + FWD + spacer + _rc(REV) + "G" * 50)
    result = ispcr(genome, [PrimerPair("p1", FWD, REV, min_size=100, max_size=400)])
    assert result.schema == ISPCR_SCHEMA
    assert len(result.amplicons) == 1
    amplicon = result.amplicons[0]
    assert (amplicon.pair, amplicon.contig) == ("p1", "ctg1")
    assert amplicon.start == 50
    assert amplicon.size == len(FWD) + len(spacer) + len(REV)
    assert amplicon.end == 50 + amplicon.size
    assert amplicon.forward_mismatches == 0
    assert amplicon.reverse_mismatches == 0


def test_product_outside_the_size_window_is_not_reported(tmp_path: Path) -> None:
    genome = _genome(tmp_path, FWD + "A" * 500 + _rc(REV))
    assert not ispcr(genome, [PrimerPair("p", FWD, REV, min_size=100, max_size=200)]).amplicons
    assert ispcr(genome, [PrimerPair("p", FWD, REV, min_size=500, max_size=600)]).amplicons


def test_mismatches_are_allowed_and_counted(tmp_path: Path) -> None:
    """One mismatch per primer still amplifies and is reported per primer."""
    fwd_mut = "A" + FWD[1:]  # first base differs from the target's ACGT...
    target_fwd = "T" + FWD[1:]  # target carries the mutated base
    genome = _genome(tmp_path, target_fwd + "A" * 100 + _rc("G" + REV[1:]))
    result = ispcr(
        genome, [PrimerPair("p", fwd_mut, REV, min_size=100, max_size=300)], max_mismatches=1
    )
    assert len(result.amplicons) == 1
    assert result.amplicons[0].forward_mismatches == 1
    assert result.amplicons[0].reverse_mismatches == 1


def test_short_primer_with_two_mismatches_still_amplifies(tmp_path: Path) -> None:
    """A 10 nt primer fits only one 6 nt seed, so two mismatches can hide every
    exact seed; the scanner must fall back to a full position sweep instead of
    silently reporting no site."""
    primer = "ACGTTGCAAC"
    mutated = "TCGTTGCAAG"  # two substitutions, no exact primer occurrence
    genome = _genome(tmp_path, mutated + "A" * 120 + _rc(REV))
    pair = PrimerPair("p", primer, REV, min_size=100, max_size=300)
    result = ispcr(genome, [pair], max_mismatches=2)
    assert len(result.amplicons) == 1
    assert result.amplicons[0].forward_mismatches == 2


def test_too_many_mismatches_does_not_amplify(tmp_path: Path) -> None:
    target_fwd = "TTTT" + FWD[4:]
    genome = _genome(tmp_path, target_fwd + "A" * 100 + _rc(REV))
    assert not ispcr(
        genome, [PrimerPair("p", FWD, REV, min_size=100, max_size=300)], max_mismatches=2
    ).amplicons


def test_pair_on_the_minus_strand_amplifies(tmp_path: Path) -> None:
    """A pair whose sites sit on the minus strand still yields a product, with
    coordinates reported on the forward strand."""
    forward_sequence = FWD + "A" * 150 + _rc(REV)
    genome = _genome(tmp_path, _rc(forward_sequence))
    result = ispcr(genome, [PrimerPair("p", FWD, REV, min_size=150, max_size=300)])
    assert len(result.amplicons) == 1
    assert result.amplicons[0].size == len(forward_sequence)


def test_iupac_ambiguity_in_a_primer_matches(tmp_path: Path) -> None:
    genome = _genome(tmp_path, "ACGTAAGTACGTACGTACGT" + "A" * 120 + _rc(REV))
    degenerate = PrimerPair("p", "ACGTARGTACGTACGTACGT", REV, min_size=100, max_size=300)
    assert len(ispcr(genome, [degenerate]).amplicons) == 1


def test_ambiguity_in_the_target_is_a_mismatch_not_a_match(tmp_path: Path) -> None:
    """A target ambiguity code is not a base the primer can pair with, so it
    counts against the mismatch budget instead of matching."""
    genome = _genome(tmp_path, "ACGTARGTACGTACGTACGT" + "A" * 120 + _rc(REV))
    pair = PrimerPair("p", "ACGTACGTACGTACGTACGT", REV, min_size=100, max_size=300)
    assert not ispcr(genome, [pair], max_mismatches=0).amplicons
    lenient = ispcr(genome, [pair], max_mismatches=1)
    assert lenient.amplicons[0].forward_mismatches == 1


def test_multiple_pairs_and_multiple_products_are_all_reported(tmp_path: Path) -> None:
    sequence = FWD + "A" * 100 + _rc(REV) + "C" * 100 + FWD + "A" * 100 + _rc(REV)
    genome = _genome(tmp_path, sequence)
    result = ispcr(
        genome,
        [
            PrimerPair("p1", FWD, REV, min_size=100, max_size=300),
            PrimerPair("p2", FWD, FWD, min_size=10, max_size=10_000),
        ],
    )
    assert {amplicon.pair for amplicon in result.amplicons} == {"p1", "p2"}
    assert [amplicon.pair for amplicon in result.amplicons].count("p1") == 2
    assert positive_pairs(result) == frozenset({"p1", "p2"})


def test_multiple_contigs_are_not_joined(tmp_path: Path) -> None:
    genome = _write(
        tmp_path / "two.fna",
        f">a\n{FWD}{'A' * 100}\n>b\n{_rc(REV)}{'A' * 100}\n",
    )
    assert not ispcr(genome, [PrimerPair("p", FWD, REV, min_size=10, max_size=10_000)]).amplicons


# ---------------------------------------------------------------- indels
#: Long primers (30 nt) keep the indel cases unambiguous: a Hamming alignment
#: across a mid-primer deletion would need ~15 substitutions, so only the
#: gapped pass can find these sites.
FWD30 = "ACGTACGTACGTACGTACGTACGTACGTAC"
REV30 = "TTTTGGGGCCCCAAAATTTTGGGGCCCCAA"


def _pair() -> PrimerPair:
    return PrimerPair("p", FWD30, REV30, min_size=100, max_size=400)


def test_one_base_deletion_in_the_forward_primer_site_amplifies(tmp_path: Path) -> None:
    mutated = FWD30[:15] + FWD30[16:]  # one base deleted mid-primer
    genome = _genome(tmp_path, mutated + "A" * 150 + _rc(REV30))
    assert not ispcr(genome, [_pair()]).amplicons
    result = ispcr(genome, [_pair()], max_edits=1)
    assert len(result.amplicons) == 1
    amplicon = result.amplicons[0]
    assert amplicon.forward_edits == {"substitutions": 0, "insertions": 0, "deletions": 1}
    assert amplicon.forward_span == len(FWD30) - 1
    assert amplicon.size == len(mutated) + 150 + len(REV30)


def test_one_base_insertion_in_the_reverse_primer_site_amplifies(tmp_path: Path) -> None:
    reverse_site = _rc(REV30)
    mutated = reverse_site[:15] + "A" + reverse_site[15:]
    genome = _genome(tmp_path, FWD30 + "A" * 150 + mutated)
    assert not ispcr(genome, [_pair()]).amplicons
    result = ispcr(genome, [_pair()], max_edits=1)
    assert len(result.amplicons) == 1
    assert result.amplicons[0].reverse_edits == {
        "substitutions": 0,
        "insertions": 1,
        "deletions": 0,
    }
    assert result.amplicons[0].reverse_span == len(REV30) + 1


def test_indel_plus_substitution_within_budget(tmp_path: Path) -> None:
    mutated = "T" + FWD30[1:15] + FWD30[16:]  # one substitution + one deletion
    genome = _genome(tmp_path, mutated + "A" * 150 + _rc(REV30))
    result = ispcr(genome, [_pair()], max_edits=2)
    assert len(result.amplicons) == 1
    edits = result.amplicons[0].forward_edits
    assert sum(edits.values()) == 2  # within the budget, mix as the DP finds it
    assert edits["deletions"] >= 1


def test_indels_beyond_the_budget_do_not_amplify(tmp_path: Path) -> None:
    mutated = FWD30[:14] + FWD30[16:]  # two bases deleted
    genome = _genome(tmp_path, mutated + "A" * 150 + _rc(REV30))
    pair = _pair()
    assert not ispcr(genome, [pair], max_edits=1).amplicons
    assert len(ispcr(genome, [pair], max_edits=2).amplicons) == 1


def test_max_edits_zero_keeps_the_substitution_only_behaviour(tmp_path: Path) -> None:
    mutated = FWD30[:15] + FWD30[16:]
    genome = _genome(tmp_path, mutated + "A" * 150 + _rc(REV30))
    assert ispcr(genome, [_pair()], max_edits=0).amplicons == ()


def test_primer_pair_may_override_max_edits(tmp_path: Path) -> None:
    mutated = FWD30[:15] + FWD30[16:]
    genome = _genome(tmp_path, mutated + "A" * 150 + _rc(REV30))
    lenient = PrimerPair("p", FWD30, REV30, min_size=100, max_size=400, max_edits=1)
    assert len(ispcr(genome, [lenient]).amplicons) == 1


def test_missing_input_file_is_a_typed_error(tmp_path: Path) -> None:
    with pytest.raises(InputError):
        ispcr(tmp_path / "missing.fna", [PrimerPair("p", FWD, REV)])


def test_primers_tsv_and_json_round_trip(tmp_path: Path) -> None:
    tsv = _write(
        tmp_path / "primers.tsv",
        "name\tforward\treverse\tmin_size\tmax_size\tmax_mismatches\np1\tACGT\tTGCA\t70\t120\t1\n",
    )
    pairs = read_primers(tsv)
    assert pairs == (PrimerPair("p1", "ACGT", "TGCA", 70, 120, 1),)

    document = {
        "schema": PRIMERS_SCHEMA,
        "primers": [
            {"name": "p1", "forward": "ACGT", "reverse": "TGCA"},
            {"name": "p2", "forward": "AAAA", "reverse": "CCCC", "min_size": 50},
            {
                "name": "p3",
                "forward": "ACGTACGTACGT",
                "reverse": "TGCATGCATGCA",
                "min_size": 0,
                "max_size": 0,
                "max_edits": 1,
            },
        ],
    }
    json_path = _write(tmp_path / "primers.json", json.dumps(document))
    parsed = read_primers(json_path)
    assert [pair.name for pair in parsed] == ["p1", "p2", "p3"]
    assert parsed[1].min_size == 50
    assert parsed[2] == PrimerPair(
        "p3", "ACGTACGTACGT", "TGCATGCATGCA", min_size=0, max_size=0, max_edits=1
    )


def test_duplicate_primer_names_are_rejected(tmp_path: Path) -> None:
    path = _write(tmp_path / "dup.tsv", "name\tforward\treverse\np\tACGT\tTGCA\np\tACGT\tTGCA\n")
    with pytest.raises(UsageError):
        read_primers(path)


def test_invalid_primer_bases_are_rejected() -> None:
    with pytest.raises(UsageError):
        PrimerPair("p", "ACGTX", "TGCA")
    with pytest.raises(UsageError):
        PrimerPair("p", "ACGT", "")


def test_short_primer_bypasses_the_optional_scanner(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import importlib

    importlib.import_module("gseek.ispcr")

    class ExplodingScanner:
        def __init__(self, haystack: bytes) -> None:
            self.haystack = haystack

        def sites(self, *args: object) -> None:
            raise AssertionError("short primers must use the full Python sweep")

    fake = type("FakeModule", (), {"SiteScanner": ExplodingScanner})()
    import importlib

    accelerator = importlib.import_module("gseek.ispcr.accelerator")
    monkeypatch.setattr(accelerator, "_FAST_MODULE", fake)
    forward = "ACGTA"
    reverse = "TGCAT"
    genome = _genome(tmp_path, forward + "A" * 50 + _rc(reverse))
    result = ispcr(
        genome,
        [PrimerPair("p", forward, reverse, min_size=0, max_size=1000)],
        max_mismatches=0,
    )
    assert len(result.amplicons) == 1


def _require_rust_backend() -> Any:
    import importlib

    module = importlib.import_module("gseek.ispcr")
    if module.ispcr_backend() != "rust":
        message = (
            "Rust ispcr extension is not available; build it with "
            "`uv pip install -e .` (or set GSEEK_REQUIRE_RUST_ISPCR=1 to require it)"
        )
        if os.environ.get("GSEEK_REQUIRE_RUST_ISPCR") == "1":
            pytest.fail(message)
        pytest.skip(message)
    return module


def test_overlapping_seed_window_still_finds_a_mismatched_primer(
    tmp_path: Path,
) -> None:
    _require_rust_backend()
    primer = "TCGACTTAGCCGGGTAC"  # 17 nt: two disjoint 8 nt seeds at 0 and 9
    mutated = primer[:5] + "A" + primer[6:]  # mismatch inside the first seed
    genome = _write(
        tmp_path / "seed-window.fna",
        f">ctg\n{'G' * 10}{mutated}{'A' * 120}{_rc(REV)}\n",
    )
    result = ispcr(
        genome,
        [PrimerPair("p", primer, REV, min_size=100, max_size=1000)],
        max_mismatches=1,
    )
    assert len(result.amplicons) == 1
    assert result.amplicons[0].forward_mismatches == 1


def test_low_complexity_target_falls_back_to_the_capped_python_sweep() -> None:
    module = _require_rust_backend()
    assert module._fast_scanner(b"A" * 5000) is None
    assert module._fast_scanner(b"A" * 100) is not None


def test_short_target_with_a_deleted_primer_base_is_found() -> None:
    _require_rust_backend()
    primer = "ACGTTGCAGATCCGTAAGCTTGACCGTAGCTAG"
    haystack = (primer[:3] + primer[4:]).encode()  # deletion leaves 32 < 33 nt
    import importlib

    accelerator = importlib.import_module("gseek.ispcr.accelerator")
    scanner_module = importlib.import_module("gseek.ispcr.scanner")
    fast = accelerator._FAST_MODULE
    scanner = fast.SiteScanner(haystack) if fast else None
    rust = scanner_module._all_sites(haystack, primer, 0, 1, scanner)
    python = scanner_module._all_sites(haystack, primer, 0, 1, None)
    assert rust == python


def test_iupac_primer_that_passes_the_seed_threshold_stays_exact(
    tmp_path: Path,
) -> None:
    _require_rust_backend()
    primer = "ACGTTGCAGATCCGTAAGCTTGACCGTAGCTAG"
    degenerate = primer[:2] + "R" + primer[3:]  # R matches the target's G
    genome = _write(
        tmp_path / "iupac.fna",
        f">ctg\n{primer}{'A' * 120}{_rc(REV)}\n",
    )
    result = ispcr(
        genome,
        [PrimerPair("p", degenerate, REV, min_size=100, max_size=1000)],
        max_mismatches=2,
    )
    assert len(result.amplicons) == 1
    assert result.amplicons[0].forward_mismatches == 0


def test_rust_scanner_finds_an_insertion_near_the_primer_start(
    tmp_path: Path,
) -> None:
    _require_rust_backend()
    primer = "ACGTTGCAGATCCGTAAGCTTGACCGTAGCTAG"
    inserted = primer[:4] + "T" + primer[4:]
    genome = _write(
        tmp_path / "insertion.fna",
        f">ctg\n{inserted}{'A' * 120}{_rc(REV)}\n",
    )
    result = ispcr(
        genome,
        [PrimerPair("p", primer, REV, min_size=100, max_size=1000)],
        max_mismatches=0,
        max_edits=1,
    )
    assert len(result.amplicons) == 1
    amplicon = result.amplicons[0]
    assert amplicon.forward_start == 0
    assert amplicon.forward_span == len(primer) + 1
    assert amplicon.forward_edits == {
        "substitutions": 0,
        "insertions": 1,
        "deletions": 0,
    }


def test_rust_reverse_complement_matches_python_iupac_and_case() -> None:
    _require_rust_backend()
    import importlib

    accelerator = importlib.import_module("gseek.ispcr.accelerator")
    fast = accelerator._FAST_MODULE
    for sequence in (FWD, "acgtACGT", "ACGTRYSWKMBDHVN", "acgtryswkmbdhvn"):
        native = fast.SiteScanner.reverse_complement(sequence.encode()).decode()
        assert native == reverse_complement(sequence)


def test_python_fallback_when_rust_extension_is_unavailable(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import builtins
    import importlib

    module = importlib.import_module("gseek.ispcr")
    accelerator = importlib.import_module("gseek.ispcr.accelerator")
    monkeypatch.setattr(accelerator, "_FAST_MODULE", None)
    real_import = builtins.__import__

    def blocked(name: str, *args: Any, **kwargs: Any) -> Any:
        fromlist = args[2] if len(args) > 2 else kwargs.get("fromlist", ())
        if name == "gseek._ispcr_fast" or (
            name == "gseek" and isinstance(fromlist, (tuple, list)) and "_ispcr_fast" in fromlist
        ):
            raise ImportError("accelerator unavailable")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", blocked)
    assert module.ispcr_backend() == "python"

    genome = _genome(tmp_path, FWD + "A" * 120 + _rc(REV))
    result = ispcr(
        genome,
        [PrimerPair("p", FWD, REV, min_size=100, max_size=300)],
    )
    assert len(result.amplicons) == 1


def test_accelerator_matches_the_python_engine_when_installed(tmp_path: Path) -> None:
    """The optional Rust scanner is a performance knob, never a behaviour change."""
    import importlib

    module = importlib.import_module("gseek.ispcr")
    assert hasattr(module, "ispcr_backend")
    if module.ispcr_backend() != "rust":
        message = "default gseek build must include the Rust ispcr accelerator"
        if os.environ.get("GSEEK_REQUIRE_RUST_ISPCR") == "1":
            pytest.fail(message)
        pytest.skip(f"{message} (run outside a packaged build)")
    primers = [
        PrimerPair("p1", FWD, REV, min_size=100, max_size=400),
        PrimerPair("p2", FWD30, REV30, min_size=100, max_size=400),
    ]
    genomes = [
        _write(
            tmp_path / f"g{i}.fna",
            f">ctg1\n{'A' * i}{FWD}{'C' * (120 + i)}{_rc(REV)}{'G' * i}\n"
            f">ctg2\n{FWD30[:15]}{FWD30[16:]}{'A' * 130}{_rc(REV30)}\n",
        )
        for i in range(3)
    ]

    accelerator_module = importlib.import_module("gseek.ispcr.accelerator")
    accelerator = cast(Any, accelerator_module)

    def collect(force_python: bool) -> dict[str, set[tuple[object, ...]]]:
        saved = accelerator._FAST_MODULE
        if force_python:
            accelerator._FAST_MODULE = False
        try:
            return {
                genome.name: {
                    (
                        amplicon.pair,
                        amplicon.contig,
                        amplicon.start,
                        amplicon.end,
                        amplicon.size,
                        amplicon.forward_mismatches,
                        amplicon.reverse_mismatches,
                        tuple(sorted(amplicon.forward_edits.items())),
                    )
                    for amplicon in module.ispcr(genome, primers, max_edits=1).amplicons
                }
                for genome in genomes
            }
        finally:
            accelerator._FAST_MODULE = saved

    accelerated = collect(force_python=False)
    plain = collect(force_python=True)
    assert accelerated == plain


def test_result_serializes_to_the_documented_schema(tmp_path: Path) -> None:
    genome = _genome(tmp_path, FWD + "A" * 100 + _rc(REV))
    document = ispcr(genome, [PrimerPair("p", FWD, REV, min_size=100, max_size=300)]).to_document()
    assert document["schema"] == ISPCR_SCHEMA
    assert document["params"]["max_mismatches"] == 2
    assert document["files"][0]["file"].endswith("genome.fna")
    amplicon = document["files"][0]["amplicons"][0]
    assert amplicon["pair"] == "p"
    assert amplicon["size"] == 140
    assert document["summary"] == {"pairs_tested": 1, "pairs_positive": 1}


def test_result_document_records_pair_edit_override(tmp_path: Path) -> None:
    genome = _genome(tmp_path, FWD + "A" * 100 + _rc(REV))
    pair = PrimerPair("p", FWD, REV, min_size=100, max_size=300, max_edits=1)
    document = ispcr(genome, [pair]).to_document()
    assert document["params"]["max_edits"] == 0
    assert document["primers"][0]["max_edits"] == 1


def test_result_document_records_run_size_overrides(tmp_path: Path) -> None:
    genome = _genome(tmp_path, FWD + "A" * 100 + _rc(REV))
    pair = PrimerPair("p", FWD, REV, min_size=100, max_size=300)
    document = ispcr(genome, [pair], min_size=120, max_size=200).to_document()
    assert document["params"]["min_size_override"] == 120
    assert document["params"]["max_size_override"] == 200


def test_empty_primer_list_is_a_usage_error(tmp_path: Path) -> None:
    genome = _genome(tmp_path, FWD)
    with pytest.raises(UsageError):
        ispcr(genome, [])


def test_amplicon_type_declares_its_fields() -> None:
    fields = set(Amplicon.__dataclass_fields__)
    assert {"pair", "contig", "start", "end", "size", "forward_mismatches"} <= fields


def test_read_primers_rejects_an_overlong_primer(tmp_path: Path) -> None:
    """A primer longer than MAX_PRIMER_LENGTH would make every scan genome x primer."""
    path = _write(tmp_path / "long.tsv", f"name\tforward\treverse\np\t{'ACGT' * 250}\t{REV}\n")
    with pytest.raises(UsageError, match="longer than"):
        read_primers(path)
    assert PrimerPair("p", "ACGT" * 25, REV).forward == "ACGT" * 25


def test_read_primers_rejects_an_all_degenerate_primer(tmp_path: Path) -> None:
    """No exact seed exists in an all-N primer, which forces a full-genome scan."""
    document = {
        "schema": PRIMERS_SCHEMA,
        "primers": [{"name": "p", "forward": "N" * 20, "reverse": REV}],
    }
    path = _write(tmp_path / "degenerate.json", json.dumps(document))
    with pytest.raises(UsageError, match="non-degenerate"):
        read_primers(path)
    with pytest.raises(UsageError, match="non-degenerate"):
        PrimerPair("p", FWD, "NNNNNNNNNNNACGTACGT")
    assert PrimerPair("p", "NNNNNNNNNNACGTACGTAC", REV).forward.startswith("N")


def test_mismatch_and_edit_budgets_are_capped_by_primer_length(tmp_path: Path) -> None:
    with pytest.raises(UsageError, match="max_mismatches"):
        PrimerPair("p", FWD, REV, max_mismatches=6)
    with pytest.raises(UsageError, match="max_edits"):
        PrimerPair("p", FWD, REV, max_edits=6)
    with pytest.raises(UsageError, match="max_edits"):
        PrimerPair("p", "ACGT" * 25, "ACGT" * 25, max_edits=6)
    # 20 nt gives three disjoint 6 nt seeds: two edits can still leave one
    # seed exact, three can hide every seed and must be rejected.
    with pytest.raises(UsageError, match="max_edits"):
        PrimerPair("p", FWD, REV, max_edits=3)
    assert PrimerPair("p", FWD, REV, max_mismatches=5, max_edits=2).max_edits == 2
    # 30 nt gives five seeds, so four edits remain verifiable.
    assert PrimerPair("p", FWD30, REV30, max_edits=4).max_edits == 4
    path = _write(
        tmp_path / "budget.tsv", f"name\tforward\treverse\tmax_mismatches\np\t{FWD}\t{REV}\t20\n"
    )
    with pytest.raises(UsageError, match="max_mismatches"):
        read_primers(path)


def test_run_budgets_are_capped_before_scanning(tmp_path: Path) -> None:
    pair = PrimerPair("p", FWD, REV, min_size=100, max_size=300)
    with pytest.raises(UsageError, match="max_mismatches"):
        ispcr(tmp_path / "missing.fna", [pair], max_mismatches=50)
    with pytest.raises(UsageError, match="max_edits"):
        ispcr(tmp_path / "missing.fna", [pair], max_edits=50)


def test_size_excluded_pairs_do_not_cap_the_run_budget(tmp_path: Path) -> None:
    genome = _genome(tmp_path, "C" * 50 + FWD + "A" * 200 + _rc(REV) + "G" * 50)
    short = PrimerPair("short", "ACGTACGT", "TTGGCCAA", min_size=10, max_size=20)
    pair = PrimerPair("p", FWD, REV, min_size=100, max_size=400)
    result = ispcr(genome, [short, pair], max_mismatches=4, min_size=100)
    assert {amplicon.pair for amplicon in result.amplicons} == {"p"}


def test_read_primers_rejects_malformed_json_and_non_object_entries(tmp_path: Path) -> None:
    bad_json = _write(tmp_path / "bad.json", "{not json")
    with pytest.raises(UsageError, match="JSON"):
        read_primers(bad_json)
    wrong_entry = _write(
        tmp_path / "wrong.json",
        json.dumps({"schema": PRIMERS_SCHEMA, "primers": ["p"]}),
    )
    with pytest.raises(UsageError, match="entry"):
        read_primers(wrong_entry)


def test_scanner_covers_uses_the_rust_eight_nt_seed_width() -> None:
    from gseek.ispcr.accelerator import _scanner_covers

    primer = "ACGT" * 5  # 20 nt: two 8 nt seeds, not three 6 nt seeds
    assert not _scanner_covers(primer, 2, 0)
    assert _scanner_covers(primer, 1, 0)
    longer = "ACGT" * 8  # 32 nt: four 8 nt seeds
    assert _scanner_covers(longer, 2, 2)
    assert _scanner_covers(longer, 3, 0)
    assert not _scanner_covers(longer, 4, 0)


def test_ispcr_many_document_records_batch_params_and_distinct_positive_pairs(
    tmp_path: Path,
) -> None:
    from gseek.ispcr import ispcr_many

    genome1 = _write(tmp_path / "g1.fna", f">a\n{FWD}{'A' * 100}{_rc(REV)}\n")
    genome2 = _write(tmp_path / "g2.fna", f">b\n{FWD}{'C' * 100}{_rc(REV)}\n")
    pair = PrimerPair("p", FWD, REV, min_size=20, max_size=20_000)
    batch = ispcr_many(
        [genome1, genome2],
        [pair],
        max_mismatches=3,
        max_edits=1,
        min_size=100,
        max_size=500,
    )
    document = batch.to_document()
    assert document["params"] == {
        "max_mismatches": 3,
        "max_edits": 1,
        "min_size": 20,
        "max_size": 20_000,
        "min_size_override": 100,
        "max_size_override": 500,
    }
    assert document["primers"] == [
        {
            "name": "p",
            "forward": FWD,
            "reverse": REV,
            "min_size": 20,
            "max_size": 20_000,
            "max_mismatches": 3,
            "max_edits": 1,
        }
    ]
    assert document["summary"] == {"pairs_tested": 1, "pairs_positive": 1}


def test_read_primers_rejects_oversized_files(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import importlib

    primer_module = importlib.import_module("gseek.ispcr.primers")
    path = _write(tmp_path / "big.tsv", f"name\tforward\treverse\np\t{FWD}\t{REV}\n")
    monkeypatch.setattr(primer_module, "_MAX_PRIMER_FILE_BYTES", 16, raising=False)
    with pytest.raises(UsageError, match="exceeds"):
        read_primers(path)


def test_read_primers_rejects_too_many_pairs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import importlib

    primer_module = importlib.import_module("gseek.ispcr.primers")
    rows = "\n".join(f"p{i}\t{FWD}\t{REV}" for i in range(3))
    path = _write(tmp_path / "many.tsv", f"name\tforward\treverse\n{rows}\n")
    monkeypatch.setattr(primer_module, "_MAX_PRIMER_PAIRS", 2, raising=False)
    with pytest.raises(UsageError, match="too many"):
        read_primers(path)


def test_read_primers_rejects_non_utf8_files(tmp_path: Path) -> None:
    path = tmp_path / "bad.tsv"
    path.write_bytes(b"name\tforward\treverse\np\t\xff\xfe\tACGT\n")
    with pytest.raises(UsageError, match="UTF-8"):
        read_primers(path)


def test_read_primers_rejects_invalid_json_shapes_and_fields(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import importlib

    primer_module = importlib.import_module("gseek.ispcr.primers")
    with pytest.raises(UsageError, match="JSON object"):
        read_primers(_write(tmp_path / "array.json", "[]"))
    with pytest.raises(UsageError, match="schema"):
        read_primers(_write(tmp_path / "schema.json", json.dumps({"schema": "bad", "primers": []})))
    with pytest.raises(UsageError, match="no primers"):
        read_primers(_write(tmp_path / "empty.json", json.dumps({"primers": []})))
    with pytest.raises(UsageError, match="lacks"):
        read_primers(
            _write(
                tmp_path / "missing.json",
                json.dumps({"primers": [{"name": "p", "forward": FWD}]}),
            )
        )
    with pytest.raises(UsageError, match="boolean"):
        read_primers(
            _write(
                tmp_path / "bool.json",
                json.dumps(
                    {
                        "primers": [
                            {
                                "name": "p",
                                "forward": FWD,
                                "reverse": REV,
                                "max_mismatches": True,
                            }
                        ]
                    }
                ),
            )
        )
    with pytest.raises(UsageError, match="non-integer"):
        read_primers(
            _write(
                tmp_path / "text.json",
                json.dumps(
                    {
                        "primers": [
                            {
                                "name": "p",
                                "forward": FWD,
                                "reverse": REV,
                                "max_edits": "many",
                            }
                        ]
                    }
                ),
            )
        )
    monkeypatch.setattr(primer_module, "_MAX_PRIMER_PAIRS", 1)
    with pytest.raises(UsageError, match="too many"):
        read_primers(
            _write(
                tmp_path / "too-many.json",
                json.dumps(
                    {
                        "primers": [
                            {"name": "p1", "forward": FWD, "reverse": REV},
                            {"name": "p2", "forward": FWD, "reverse": REV},
                        ]
                    }
                ),
            )
        )


def test_read_primers_rejects_malformed_tsv_headers_and_blank_files(tmp_path: Path) -> None:
    with pytest.raises(UsageError, match="no data rows"):
        read_primers(_write(tmp_path / "blank.tsv", "\n\n"))
    with pytest.raises(UsageError, match="lacks column"):
        read_primers(_write(tmp_path / "bad-header.tsv", "name\tforward\np\tACGT\n"))


def test_result_document_records_the_engine_used(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _require_rust_backend()
    import importlib

    accelerator = importlib.import_module("gseek.ispcr.accelerator")
    forward = "ACGT" * 8
    reverse = "TTTTGGGGCCCCAAAATTTTGGGGCCCCAAAA"
    genome = _write(tmp_path / "g.fna", f">ctg\n{forward}{'A' * 100}{_rc(reverse)}\n")
    pair = PrimerPair("p", forward, reverse, min_size=100, max_size=300)
    assert ispcr(genome, [pair]).to_document()["tool"]["engine"] == "rust"
    monkeypatch.setattr(accelerator, "_FAST_MODULE", False)
    assert ispcr(genome, [pair]).to_document()["tool"]["engine"] == "python"
