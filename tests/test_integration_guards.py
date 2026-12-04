"""Guards that let real-tool tests skip when a tool is missing *or too old*.

gseek refuses a tool older than the backend's ``min_version``
(``ToolVersionError``); a machine with such a tool on PATH must make the
integration tests skip, not fail.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import gseek
from conftest import backend_ready, tool_meets_minimum
from gseek.registry import _reset_for_tests


def _fake_tool(tmp_path: Path, name: str, output: str) -> None:
    tool = tmp_path / name
    tool.write_text(
        f"#!/bin/sh\ncat <<'VERSION'\n{output}\nVERSION\n",
        encoding="utf-8",
    )
    tool.chmod(0o755)
    os.environ["PATH"] = f"{tmp_path}{os.pathsep}{os.environ['PATH']}"


def test_tool_meets_minimum_reads_the_version_line(tmp_path: Path) -> None:
    _fake_tool(tmp_path, "fakani", "fakani 0.1.4\n")
    assert tool_meets_minimum("fakani", (0, 1, 0)) is True
    assert tool_meets_minimum("fakani", (0, 2, 0)) is False
    assert tool_meets_minimum("fakani", (0, 1, 4)) is True


def test_tool_meets_minimum_is_false_when_missing_or_unparsable(tmp_path: Path) -> None:
    assert tool_meets_minimum("definitely-not-a-tool-xyz", (0, 0, 0)) is False
    _fake_tool(tmp_path, "noversion", "no version here\n")
    assert tool_meets_minimum("noversion", (0, 0, 0)) is False


def test_backend_ready_uses_the_spec_minimum(tmp_path: Path) -> None:
    # Another module may have emptied the registry: load the real built-ins.
    _reset_for_tests(load_builtins=True)
    try:
        requirement = next(tool for tool in gseek.get_backend("skani").spec.tools)
        assert requirement.min_version is not None
        version = ".".join(map(str, requirement.min_version))
        _fake_tool(tmp_path, "skani", f"skani {version}\n")
        assert backend_ready("skani") is True

        older = list(requirement.min_version)
        older[-1] -= 1
        (tmp_path / "skani").write_text(
            f"#!/bin/sh\necho skani {'.'.join(map(str, older))}\n", encoding="utf-8"
        )
        assert backend_ready("skani") is False
    finally:
        _reset_for_tests()


def test_backend_ready_is_false_for_unknown_backend() -> None:
    assert backend_ready("not-a-backend") is False


def test_python_itself_has_a_version() -> None:
    assert sys.version_info >= (3, 12)
