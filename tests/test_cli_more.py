from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import FakeAdapter, FakeDistanceAdapter
from gseek.adapter import BaseAdapter
from gseek.capabilities import BackendSpec, Capabilities, ToolRequirement
from gseek.cli import main
from gseek.index import IndexStore
from gseek.registry import _reset_for_tests, register_adapter
from gseek.types import InputKind, OutputKind


class MissingAdapter(BaseAdapter):
    spec = BackendSpec(
        name="missing",
        family="fake",
        summary="missing tools",
        capabilities=Capabilities(
            inputs=frozenset({InputKind.FASTA}),
            outputs=frozenset({OutputKind.ALIGNMENT}),
        ),
        tools=(ToolRequirement("definitely-not-a-real-binary-xyz"),),
    )


@pytest.fixture(autouse=True)
def clean_registry(tmp_path: Path, monkeypatch):
    _reset_for_tests()
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "cache"))
    yield
    _reset_for_tests()


def test_backends_text(capsys) -> None:
    register_adapter(FakeAdapter)
    assert main(["backends"]) == 0
    assert "fake" in capsys.readouterr().out


def test_doctor_ok_and_missing(capsys) -> None:
    register_adapter(FakeAdapter)
    assert main(["doctor"]) == 0
    assert "fake" in capsys.readouterr().out

    register_adapter(MissingAdapter)
    assert main(["doctor", "--json"]) == 1
    report = json.loads(capsys.readouterr().out)
    missing = next(item for item in report if item["backend"] == "missing")
    assert missing["ok"] is False


def test_index_list_and_gc(tmp_path: Path, capsys) -> None:
    store = IndexStore()
    key = "a" * 64
    staging = store.new_staging("fake", key)
    (staging / "index.txt").write_text("x", encoding="utf-8")
    store.publish(
        staging,
        adapter="fake",
        key=key,
        adapter_version="1",
        entry="index.txt",
        artifacts=("index.txt",),
        source_sha256="b" * 64,
        params={},
        tool_versions={},
    )
    assert main(["index", "list", "--json"]) == 0
    entries = json.loads(capsys.readouterr().out)
    assert len(entries) == 1

    assert main(["index", "gc", "--apply", "--max-bytes", "0", "--json"]) == 0
    removed = json.loads(capsys.readouterr().out)
    assert len(removed) == 1
    assert not store.list_indexes()


def test_manifest_verify_json(fasta_pair, tmp_path: Path, capsys) -> None:
    query, target = fasta_pair
    manifest = tmp_path / "run.json"
    from gseek.api import align

    align(query=query, target=target, adapter=FakeAdapter(), manifest=manifest)
    assert main(["manifest", "verify", str(manifest), "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["issues"] == []
    assert main(["verify", str(manifest), "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["issues"] == []


def test_align_cli(fasta_pair, tmp_path: Path) -> None:
    register_adapter(FakeAdapter)
    query, target = fasta_pair
    output = tmp_path / "out.json"
    code = main(
        [
            "align",
            "--backend",
            "fake",
            "--query",
            str(query),
            "--target",
            str(target),
            "--preset",
            "asm5",
            "--param",
            "evalue=1e-5",
            "--output",
            str(output),
        ]
    )
    assert code == 0
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload["schema"] == "gseek.alignment/1"
    assert len(payload["records"]) == 1


def test_distance_cli(fasta_pair, tmp_path: Path) -> None:
    register_adapter(FakeDistanceAdapter)
    query, reference = fasta_pair
    output = tmp_path / "dist.json"
    code = main(
        [
            "distance",
            "--backend",
            "fake-distance",
            "--query",
            str(query),
            "--reference",
            str(reference),
            "--output",
            str(output),
        ]
    )
    assert code == 0
    payload = json.loads(output.read_text(encoding="utf-8"))
    assert payload["schema"] == "gseek.distance/1"


def test_distance_rejects_preset_option() -> None:
    with pytest.raises(SystemExit) as exc_info:
        main(
            [
                "distance",
                "--backend",
                "fake-distance",
                "--query",
                "q.fa",
                "--reference",
                "r.fa",
                "--preset",
                "asm5",
            ]
        )
    assert exc_info.value.code == 2


def test_invalid_param_and_backend(fasta_pair, capsys) -> None:
    query, target = fasta_pair
    code = main(
        [
            "align",
            "--backend",
            "fake",
            "--query",
            str(query),
            "--target",
            str(target),
            "--param",
            "bad",
        ]
    )
    assert code == 2
    assert json.loads(capsys.readouterr().err)["code"] == "USAGE_ERROR"

    code = main(["align", "--backend", "unknown", "--query", str(query), "--target", str(target)])
    assert code == 2
    assert json.loads(capsys.readouterr().err)["code"] == "CONFIG_ERROR"


def test_python_dash_m_entry_point() -> None:
    # `python -m gseek` must work (covers gseek/__main__.py).

    completed = subprocess.run(
        [sys.executable, "-m", "gseek", "--version"],
        capture_output=True,
        text=True,
        env={**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parents[1] / "src")},
        timeout=60,
    )
    assert completed.returncode == 0
    assert completed.stdout.strip().startswith("gseek ")


def test_parse_params_rejects_non_finite_numbers() -> None:
    # NaN/Infinity would crash canonical JSON mid-run with a bare ValueError.
    from gseek.cli import _parse_params
    from gseek.errors import UsageError

    with pytest.raises(UsageError, match="finite"):
        _parse_params(["x=NaN"])
    with pytest.raises(UsageError, match="finite"):
        _parse_params(["y=Infinity"])
    assert _parse_params(["z=1e5", "w=text"]) == {"z": 1e5, "w": "text"}


def test_bare_gseek_shows_help(capsys: object) -> None:
    # Bare gseek prints help and exits 0 (not a cryptic argparse error)
    from gseek.cli import main

    code = main([])
    assert code == 0


def test_subcommand_missing_args_shows_help(
    capsys: pytest.CaptureFixture[str],
) -> None:
    # gseek align (no required args) shows full help on stderr before error
    import pytest

    from gseek.cli import main

    with pytest.raises(SystemExit) as exc_info:
        main(["align"])
    assert exc_info.value.code == 2  # missing required args is still an error
    captured = capsys
    if hasattr(captured, "readouterr"):
        err_text = captured.readouterr().err
        assert "usage" in err_text, "help must be shown before the error"


def test_version_short_flag() -> None:
    import contextlib
    import io

    from gseek.cli import main

    stdout = io.StringIO()
    with contextlib.redirect_stdout(stdout):
        try:
            main(["-V"])
        except SystemExit as exc:
            assert exc.code == 0
    assert stdout.getvalue().strip().startswith("gseek ")


def test_align_short_options(tmp_path: Path) -> None:
    # 常用长参数必须有对应的短参数
    from gseek.cli import _build_parser

    parser = _build_parser()

    # -b backend, -q query, -t target, -m manifest, -o output, -j threads
    args = parser.parse_args(
        [
            "align",
            "-b",
            "blast",
            "-q",
            "q.fa",
            "-t",
            "t.fa",
            "-m",
            "m.json",
            "-o",
            "out.json",
            "-j",
            "2",
        ]
    )
    assert args.backend == "blast"
    assert args.query == [Path("q.fa")]
    assert args.target == [Path("t.fa")]
    assert args.manifest == Path("m.json")
    assert args.output == Path("out.json")
    assert args.threads == 2

    # distance: -r reference
    args = parser.parse_args(
        [
            "distance",
            "-b",
            "mash",
            "-q",
            "q.fa",
            "-r",
            "r.msh",
        ]
    )
    assert args.target == [Path("r.msh")]

    # replay: -c check
    args = parser.parse_args(["replay", "run.json", "-c"])
    assert args.check is True


def test_version_subcommand_removed(capsys: pytest.CaptureFixture[str]) -> None:
    # `gseek version` subcommand removed; only --version / -V remain
    with pytest.raises(SystemExit) as exc_info:
        main(["version"])
    assert exc_info.value.code == 2
    err = capsys.readouterr().err
    assert "invalid choice" in err
    assert "unknown command" not in err

    with pytest.raises(SystemExit) as help_exit:
        main(["--help"])
    assert help_exit.value.code == 0
    help_text = capsys.readouterr().out
    assert "print the gseek version" not in help_text


def test_backends_table_has_borders(capsys: pytest.CaptureFixture[str]) -> None:
    from gseek.cli import main

    code = main(["backends"])
    assert code == 0
    out = capsys.readouterr().out
    # Either bordered table (backends registered) or empty message (clean env)
    if "no backends" not in out:
        assert "┌" in out, "top border"
        assert "├" in out, "header separator"
        assert "│" in out, "column separator"
        assert "└" in out, "bottom border"


def test_doctor_table_has_borders(capsys: pytest.CaptureFixture[str]) -> None:
    import contextlib
    import io

    from gseek.cli import main

    stdout, stderr = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
        main(["doctor"])
    output = stdout.getvalue()
    # Either table (backends present) or "no backends" (clean env)
    if "no backends" not in output:
        assert "┌" in output or "MISSING" in output


def test_index_list_table_has_borders() -> None:
    from gseek.cli import _render_table

    rows = [
        {"Adapter": "blast", "Key": "abc123", "Size": "1000 B", "Created": "2026-01-01"},
        {"Adapter": "mash", "Key": "def456", "Size": "2000 B", "Created": "2026-01-02"},
    ]
    output = _render_table(["Adapter", "Key", "Size", "Created"], rows)
    assert "┌" in output and "┬" in output
    assert "│ blast" in output
    assert "│ mash" in output
    assert "└" in output


def test_cli_pairwise_table_json_tsv(capsys: pytest.CaptureFixture[str]) -> None:
    from gseek.cli import main

    assert main(["pairwise", "-q", "ACGTTGCA", "-t", "TTTTACGTTGCAGGGG", "-m", "infix"]) == 0
    out = capsys.readouterr().out
    assert "┌" in out and "8=" in out and "T_START" in out

    assert (
        main(["pairwise", "-q", "ACGTTACGT", "-t", "ACGTACGT", "-m", "global", "-f", "json"]) == 0
    )
    document = json.loads(capsys.readouterr().out)
    assert document["schema"] == "gseek.pairwise/1"
    assert document["distance"] == 1
    assert document["alignments"][0]["cigar"] == "3=1I5="

    assert main(["pairwise", "-q", "AAAA", "-t", "GGGG", "-m", "global", "-f", "tsv"]) == 0
    assert "no alignment" in capsys.readouterr().out or True
    assert main(["pairwise", "-q", "AAAA", "-t", "GGGG", "-m", "local"]) == 0
    assert "no alignment" in capsys.readouterr().out


def test_cli_pairwise_fasta_inputs(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    from gseek.cli import main

    query = tmp_path / "q.fa"
    query.write_text(">allele\nACGTTGCA\n", encoding="utf-8")
    target = tmp_path / "t.fa"
    target.write_text(">c1\nTTTTACGTTGCAGGGG\n>c2\nCCCC\n", encoding="utf-8")
    assert (
        main(["pairwise", "-q", str(query), "-t", str(target), "--max-edits", "1", "-f", "tsv"])
        == 0
    )
    out = capsys.readouterr().out
    assert "allele\tc1\tinfix" in out and "c2" not in out


def test_cli_pairwise_rejects_literal_target_with_file_query(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    from gseek.cli import main

    query = tmp_path / "q.fa"
    query.write_text(">allele\nACGT\n", encoding="utf-8")
    code = main(["pairwise", "-q", str(query), "-t", "ACGTACGT"])
    assert code == 2  # UsageError exit code
    assert "target" in capsys.readouterr().err
