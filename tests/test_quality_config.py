"""Quality-gate configuration contracts."""

from __future__ import annotations

import re
import tomllib
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]


def test_coverage_exclusions_only_skip_standalone_stub_lines() -> None:
    data = tomllib.loads((_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    patterns = data["tool"]["coverage"]["report"]["exclude_lines"]

    annotation = "    records: tuple[Any, ...],"
    matched = [pattern for pattern in patterns if re.search(pattern, annotation)]
    assert not matched, (
        f"coverage exclude_lines patterns match type annotations containing '...': {matched}"
    )
    stub = "    ..."
    assert any(re.search(pattern, stub) for pattern in patterns)


def test_declared_versions_match() -> None:
    import gseek

    pyproject = tomllib.loads((_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    pixi = tomllib.loads((_ROOT / "pixi.toml").read_text(encoding="utf-8"))
    assert gseek.__version__ == pyproject["project"]["version"]
    assert gseek.__version__ == pixi["workspace"]["version"]


def test_rust_ispcr_extension_is_part_of_the_default_build() -> None:
    data = tomllib.loads((_ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert data["build-system"]["build-backend"] == "maturin"
    maturin = data["tool"]["maturin"]
    assert maturin["module-name"] == "gseek._ispcr_fast"
    assert maturin["python-source"] == "src"
    manifest = _ROOT / maturin["manifest-path"]
    assert manifest.is_file()
    assert manifest == _ROOT / "rust" / "ispcr" / "Cargo.toml"


def test_current_docs_reference_the_current_version() -> None:
    import gseek

    current = gseek.__version__
    version_token = re.compile(r"\b0\.\d+\.\d+\b")
    paths = [
        _ROOT / "README.md",
        _ROOT / "README.zh.md",
        *_ROOT.joinpath("docs").glob("*.md"),
    ]
    stale = [
        f"{path.relative_to(_ROOT)}: {match.group(0)}"
        for path in paths
        for match in version_token.finditer(path.read_text(encoding="utf-8"))
        if match.group(0) != current
    ]
    assert not stale, "outdated gseek version references:\n" + "\n".join(stale)
