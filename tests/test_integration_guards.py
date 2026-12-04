"""Guards that let real-tool tests skip when a tool is missing *or too old*.

gseek refuses a tool older than the backend's ``min_version``
(``ToolVersionError``); a machine with such a tool on PATH must make the
integration tests skip, not fail. ``backend_ready`` answers that by running
gseek's own probe, so every tool is asked for its version the way its spec
declares.
"""

from __future__ import annotations

import os
import shlex
from pathlib import Path

import pytest

import gseek
from conftest import backend_ready
from gseek.registry import _reset_for_tests


@pytest.fixture
def builtins():
    """Another module may have emptied the registry: load the real built-ins."""
    _reset_for_tests(load_builtins=True)
    yield
    _reset_for_tests()


def _spec(backend: str):
    return next(tool for tool in gseek.get_backend(backend).spec.tools)


def _fake_tool(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    name: str,
    version_args: tuple[str, ...],
    output: str,
) -> None:
    """A tool that answers exactly the version call its spec declares."""
    tool = tmp_path / name
    tool.write_text(
        "#!/bin/sh\n"
        f'if [ "$*" = "{" ".join(version_args)}" ]; then\n'
        f"  printf '%s\\n' {shlex.quote(output)}\n"
        "  exit 0\n"
        "fi\n"
        "exit 1\n",
        encoding="utf-8",
    )
    tool.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}{os.pathsep}{os.environ['PATH']}")


def test_backend_ready_accepts_each_tools_own_version_call(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, builtins: None
) -> None:
    """minimap2 prints ``2.30``, mash ``2.3``, and bwa prints its version only
    when called without arguments. A generic "--version must print x.y.z"
    check called all three too old and silently skipped their replay tests."""
    for backend, args, output in (
        ("minimap2", ("--version",), "2.30"),
        ("mash", ("--version",), "2.3"),
        ("bwa", (), "Program: bwa\nVersion: 0.7.18-r1243"),
    ):
        spec = _spec(backend)
        assert spec.version_args == args
        _fake_tool(tmp_path, monkeypatch, spec.binary, args, output)
        assert backend_ready(backend) is True, backend


def test_backend_ready_is_false_below_the_spec_minimum(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, builtins: None
) -> None:
    spec = _spec("minimap2")
    assert spec.min_version is not None
    older = list(spec.min_version)
    older[-1] -= 1
    _fake_tool(tmp_path, monkeypatch, "minimap2", spec.version_args, ".".join(map(str, older)))
    assert backend_ready("minimap2") is False
    _fake_tool(
        tmp_path, monkeypatch, "minimap2", spec.version_args, ".".join(map(str, spec.min_version))
    )
    assert backend_ready("minimap2") is True


def test_backend_ready_is_false_without_the_tool(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, builtins: None
) -> None:
    monkeypatch.setenv("PATH", str(tmp_path))
    assert backend_ready("skani") is False


def test_backend_ready_is_false_for_unknown_backend(builtins: None) -> None:
    assert backend_ready("not-a-backend") is False
