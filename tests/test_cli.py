from __future__ import annotations

import json
from pathlib import Path

import pytest

from conftest import FakeAdapter
from gseek.adapter import AlignRequest
from gseek.cli import main
from gseek.index import IndexStore
from gseek.registry import _reset_for_tests
from gseek.runner import run_alignment


@pytest.fixture(autouse=True)
def clean_registry():
    _reset_for_tests()
    yield
    _reset_for_tests()


def test_version(capsys) -> None:
    import pytest

    with pytest.raises(SystemExit) as exc_info:
        main(["--version"])
    assert exc_info.value.code == 0
    assert "gseek" in capsys.readouterr().out


def test_backends_empty(capsys) -> None:
    assert main(["backends", "--json"]) == 0
    assert json.loads(capsys.readouterr().out) == []


def test_doctor_empty(capsys) -> None:
    assert main(["doctor", "--json"]) == 0
    assert json.loads(capsys.readouterr().out) == []


def test_index_list_empty(tmp_path: Path, monkeypatch, capsys) -> None:
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "cache"))
    assert main(["index", "list", "--json"]) == 0
    assert json.loads(capsys.readouterr().out) == []


def test_manifest_verify(fasta_pair, tmp_path: Path, capsys) -> None:
    query, target = fasta_pair
    manifest_path = tmp_path / "run.json"
    run_alignment(
        AlignRequest(query=(query,), target=(target,)),
        adapter=FakeAdapter(),
        store=IndexStore(tmp_path / "cache"),
        manifest_path=manifest_path,
    )
    assert main(["manifest", "verify", str(manifest_path)]) == 0
    assert "all recorded file hashes match" in capsys.readouterr().out

    query.write_text(">q1\nTTTT\n", encoding="utf-8")
    assert main(["manifest", "verify", str(manifest_path)]) == 4
    assert "HASH_MISMATCH" in capsys.readouterr().out


def _bad_param_argv() -> list[str]:
    return [
        "align",
        "--backend",
        "blast",
        "--query",
        "q.fa",
        "--target",
        "t.fa",
        "--param",
        "bad",
    ]


def test_cli_error_defaults_to_json(capsys) -> None:
    assert main(_bad_param_argv()) == 2
    payload = json.loads(capsys.readouterr().err)
    assert payload["schema"] == "gseek.error/1"
    assert payload["code"] == "USAGE_ERROR"


def test_cli_error_format_text(capsys) -> None:
    assert main(["--error-format", "text", *_bad_param_argv()]) == 2
    err = capsys.readouterr().err
    assert "KEY=VALUE" in err
    assert "hint:" in err or "gseek:" in err


def test_cli_error_format_json_is_explicit(capsys) -> None:
    assert main(["--error-format", "json", *_bad_param_argv()]) == 2
    payload = json.loads(capsys.readouterr().err)
    assert payload["code"] == "USAGE_ERROR"


def test_distance_external_reference_flag(monkeypatch, capsys) -> None:
    from types import SimpleNamespace

    import gseek.cli as cli
    import gseek.cli.commands_core as cli_commands

    captured = {}

    def fake_distance(**kwargs):
        captured.update(kwargs)
        return SimpleNamespace(to_dict=lambda **_: {"schema": "gseek.distance/1"})

    monkeypatch.setattr(cli_commands, "distance", fake_distance)
    rc = cli.main(
        [
            "distance",
            "--backend",
            "mash",
            "--query",
            "q.fna",
            "--reference",
            "refs.msh",
            "--external-reference",
        ]
    )
    assert rc == 0
    assert captured["external_reference"] is True
    assert json.loads(capsys.readouterr().out)["schema"] == "gseek.distance/1"


def test_ispcr_json_keeps_all_params_for_multiple_queries(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    forward = "ACGT" * 5
    reverse = "TTTTGGGGCCCCAAAATTTT"
    complement = str.maketrans("ACGT", "TGCA")
    genome = forward + "A" * 100 + reverse.translate(complement)[::-1]
    primer_table = tmp_path / "primers.tsv"
    primer_table.write_text(f"name\tforward\treverse\np\t{forward}\t{reverse}\n", encoding="utf-8")
    queries = []
    for name in ("one.fna", "two.fna"):
        path = tmp_path / name
        path.write_text(f">ctg\n{genome}\n", encoding="utf-8")
        queries.append(path)

    argv = ["ispcr", "--primers", str(primer_table), "--format", "json"]
    for query in queries:
        argv.extend(["--query", str(query)])
    argv.extend(["--max-mismatches", "0", "--max-edits", "1", "--min-size", "100"])
    assert main(argv) == 0

    document = json.loads(capsys.readouterr().out)
    assert document["params"]["max_mismatches"] == 0
    assert document["params"]["max_edits"] == 1
    assert document["params"]["min_size_override"] == 100
    assert len(document["files"]) == 2
    # One pair amplified in both files: the merged summary counts pairs once.
    assert document["summary"] == {"pairs_tested": 1, "pairs_positive": 1}
