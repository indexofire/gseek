"""Parity and golden-fixture tooling for consumers (gside/gspec/gmlst) and adapter authors.

gseek's own parity tests used to hand-code each consumer's identity and
coverage formula; this module makes those formulas declarative so a parity
check is a one-liner and the shadow mode (:mod:`gseek.compat`) can report
*which field* drifted instead of just "differs".

Three pieces:

* **Golden fixtures with provenance** — :func:`write_fixture` records the
  tool, version and command that produced a fixture in a leading
  ``# gseek-fixture: {...}`` line; :func:`read_fixture` strips it.
* **Declarative field parity** — a :class:`FieldSpec` names a field and how to
  read it off a record; :func:`compare_records` lines records up with expected
  rows by key and reports matched / missing / unexpected / per-field diffs
  (:class:`ParityReport`). :func:`to_golden` turns records into expected rows
  so fixtures can be regenerated; :func:`shadow` runs a legacy callable and a
  gseek callable and compares them.
* **Consumer formula libraries** — ``gside_blast_fields`` and friends encode
  the documented consumer formulas (dev/compatibility.md §5.1) so parity tests
  cite the formula by name instead of re-deriving it.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any

FIXTURE_HEADER_PREFIX: str = "# gseek-fixture:"

#: Columns parity rows are lined up by: query, target, both start coordinates.
DEFAULT_KEY_FIELDS: tuple[str, ...] = ("query_id", "target_id", "query_start", "target_start")


# ---------------------------------------------------------------------------
# Golden fixtures
# ---------------------------------------------------------------------------


def write_fixture(
    path: Path | str,
    lines: Sequence[str],
    *,
    tool: str,
    version: str = "",
    command: str = "",
) -> Path:
    """Write *lines* to *path* behind a provenance header (JSON, one line)."""
    target = Path(path)
    header = {"tool": tool, "version": version, "command": command}
    target.parent.mkdir(parents=True, exist_ok=True)
    body = "".join(line if line.endswith("\n") else line + "\n" for line in lines)
    target.write_text(
        FIXTURE_HEADER_PREFIX + " " + json.dumps(header) + "\n" + body, encoding="utf-8"
    )
    return target


def fixture_provenance(path: Path | str) -> dict[str, Any] | None:
    """The provenance header as a dict, or ``None`` when the fixture has none."""
    target = Path(path)
    with target.open(encoding="utf-8") as handle:
        first = handle.readline()
    if not first.startswith(FIXTURE_HEADER_PREFIX):
        return None
    try:
        data = json.loads(first[len(FIXTURE_HEADER_PREFIX) :])
    except json.JSONDecodeError:
        return None
    return data if isinstance(data, dict) else None


def read_fixture(path: Path | str) -> list[str]:
    """A fixture's data lines: the provenance header is stripped, nothing else."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if lines and lines[0].startswith(FIXTURE_HEADER_PREFIX):
        lines = lines[1:]
    return lines


# ---------------------------------------------------------------------------
# Declarative field parity
# ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class FieldSpec:
    """One comparable field: how to read it off a record and how loosely to compare.

    ``tol`` applies when both values are real numbers; anything else compares
    exactly after :func:`_plain` normalisation (enums to their value).
    """

    name: str
    get: Callable[[Any], Any]
    tol: float | None = None


@dataclass(frozen=True, slots=True)
class FieldDiff:
    """One field that drifted for one keyed record."""

    key: tuple[Any, ...]
    field: str
    expected: Any
    actual: Any

    def __str__(self) -> str:
        return f"{self.key!r}: {self.field} expected={self.expected!r} actual={self.actual!r}"


@dataclass(slots=True)
class ParityReport:
    """Outcome of comparing records with expected rows."""

    matched: int = 0
    missing: list[tuple[Any, ...]] = field(default_factory=list)
    unexpected: list[tuple[Any, ...]] = field(default_factory=list)
    diffs: list[FieldDiff] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not (self.missing or self.unexpected or self.diffs)

    def summary(self) -> str:
        parts = [f"matched={self.matched}"]
        if self.missing:
            parts.append(f"missing={len(self.missing)} {self.missing[:3]!r}")
        if self.unexpected:
            parts.append(f"unexpected={len(self.unexpected)} {self.unexpected[:3]!r}")
        if self.diffs:
            parts.append(f"field_diffs={len(self.diffs)} first={self.diffs[0]}")
        return "parity: " + " ".join(parts)

    def assert_ok(self, message: str = "") -> None:
        """Raise ``AssertionError`` naming the first drift, if any."""
        if self.ok:
            return
        detail = self.summary()
        raise AssertionError(f"{message}: {detail}" if message else detail)


def _plain(value: Any) -> Any:
    if isinstance(value, Enum):
        return value.value
    return value


def _same(spec: FieldSpec, expected: Any, actual: Any) -> bool:
    expected, actual = _plain(expected), _plain(actual)
    if (
        spec.tol is not None
        and isinstance(expected, (int, float))
        and isinstance(actual, (int, float))
        and not isinstance(expected, bool)
        and not isinstance(actual, bool)
    ):
        return abs(float(expected) - float(actual)) <= spec.tol
    return expected == actual


def _record_key(record: Any, key_fields: Sequence[str]) -> tuple[Any, ...]:
    return tuple(_plain(getattr(record, name)) for name in key_fields)


def _row_key(row: Mapping[str, Any], key_fields: Sequence[str]) -> tuple[Any, ...]:
    missing = [name for name in key_fields if name not in row]
    if missing:
        raise ValueError(
            f"expected rows lack the key column(s) {missing}; add them or pass key_fields"
        )
    return tuple(_plain(row[name]) for name in key_fields)


def compare_records(
    records: Sequence[Any],
    expected: Sequence[Mapping[str, Any]],
    *,
    fields: Sequence[FieldSpec],
    key_fields: Sequence[str] = DEFAULT_KEY_FIELDS,
) -> ParityReport:
    """Compare gseek *records* with *expected* rows (golden or legacy output).

    Both sides are keyed by ``key_fields`` — attribute names on a record,
    column names on a row — so the lineup cannot disagree. Pass e.g.
    ``key_fields=("query_id", "reference_id")`` for distance records. Order
    never matters; only fields present in a row are checked.
    """
    specs = tuple(fields)
    expected_by_key: dict[tuple[Any, ...], Mapping[str, Any]] = {
        _row_key(row, key_fields): row for row in expected
    }
    report = ParityReport()
    seen: set[tuple[Any, ...]] = set()
    for record in records:
        record_key = _record_key(record, key_fields)
        if record_key in seen:
            continue
        seen.add(record_key)
        row = expected_by_key.get(record_key)
        if row is None:
            report.unexpected.append(record_key)
            continue
        drifted = False
        for spec in specs:
            if spec.name not in row:
                continue
            actual = spec.get(record)
            if not _same(spec, row[spec.name], actual):
                report.diffs.append(FieldDiff(record_key, spec.name, row[spec.name], actual))
                drifted = True
        if not drifted:
            report.matched += 1
    report.missing = [k for k in expected_by_key if k not in seen]
    return report


def to_golden(
    records: Sequence[Any],
    *,
    fields: Sequence[FieldSpec],
) -> list[dict[str, Any]]:
    """Expected rows for *records*: the capture side of a golden fixture."""
    return [{spec.name: _plain(spec.get(record)) for spec in fields} for record in records]


def shadow(
    legacy: Callable[[], Sequence[Mapping[str, Any]]],
    gseek: Callable[[], Sequence[Any]],
    *,
    fields: Sequence[FieldSpec],
    key_fields: Sequence[str] = DEFAULT_KEY_FIELDS,
) -> ParityReport:
    """Run a legacy implementation and gseek, then compare (shadow-mode parity)."""
    return compare_records(gseek(), legacy(), fields=fields, key_fields=key_fields)


# ---------------------------------------------------------------------------
# Consumer formula libraries (dev/compatibility.md §5.1)
# ---------------------------------------------------------------------------


def _identity(record: Any) -> Any:
    return record.identity


def _strand(record: Any) -> Any:
    return getattr(record, "strand", None)


def _coords() -> tuple[FieldSpec, ...]:
    return (
        FieldSpec("query_start", lambda r: r.query_start),
        FieldSpec("query_end", lambda r: r.query_end),
        FieldSpec("target_start", lambda r: r.target_start),
        FieldSpec("target_end", lambda r: r.target_end),
    )


def gside_blast_fields() -> tuple[FieldSpec, ...]:
    """gside BLAST: ``identity = pident``, ``coverage = 100 * aligned / length``."""
    return (
        FieldSpec("query_id", lambda r: r.query_id),
        FieldSpec("target_id", lambda r: r.target_id),
        FieldSpec("strand", _strand),
        FieldSpec("identity", _identity, tol=1e-6),
        FieldSpec(
            "query_coverage",
            lambda r: 100.0 * (r.aligned_length or 0) / r.query_length if r.query_length else None,
            tol=1e-9,
        ),
        FieldSpec(
            "target_coverage",
            lambda r: (
                100.0 * (r.aligned_length or 0) / r.target_length if r.target_length else None
            ),
            tol=1e-9,
        ),
        *_coords(),
    )


def gside_paf_fields() -> tuple[FieldSpec, ...]:
    """gside PAF: ``identity = 100 * nmatch / alen``; breadth from target spans."""
    return (
        FieldSpec("query_id", lambda r: r.query_id),
        FieldSpec("target_id", lambda r: r.target_id),
        FieldSpec("strand", _strand),
        FieldSpec(
            "identity",
            lambda r: 100.0 * (r.matches or 0) / r.aligned_length if r.aligned_length else None,
            tol=1e-6,
        ),
        FieldSpec("target_coverage", lambda r: r.target_coverage, tol=1e-9),
        *_coords(),
    )


def gspec_blast_fields() -> tuple[FieldSpec, ...]:
    """gspec BLAST: 15-column outfmt; gseek already holds 0-based half-open coordinates."""
    return (
        FieldSpec("query_id", lambda r: r.query_id),
        FieldSpec("target_id", lambda r: r.target_id),
        FieldSpec("strand", _strand),
        FieldSpec("identity", _identity, tol=1e-6),
        FieldSpec("identity_method", lambda r: r.identity_method),
        *_coords(),
    )


def gspec_paf_fields() -> tuple[FieldSpec, ...]:
    """gspec PAF: NM-first identity ``100 * (alen - NM) / alen``."""
    return (
        FieldSpec("query_id", lambda r: r.query_id),
        FieldSpec("target_id", lambda r: r.target_id),
        FieldSpec("strand", _strand),
        FieldSpec("identity", lambda r: r.identity_from_nm, tol=1e-6),
        *_coords(),
    )


def gmlst_blast_fields() -> tuple[FieldSpec, ...]:
    """gmlst BLAST: ``query = allele, subject = contig``, ``coverage = alen / qlen``."""
    return (
        FieldSpec("query_id", lambda r: r.query_id),
        FieldSpec("target_id", lambda r: r.target_id),
        FieldSpec("strand", _strand),
        FieldSpec("identity", _identity, tol=1e-6),
        FieldSpec(
            "coverage",
            lambda r: (r.aligned_length or 0) / r.query_length if r.query_length else None,
            tol=1e-9,
        ),
        *_coords(),
    )


def gmlst_paf_fields() -> tuple[FieldSpec, ...]:
    """gmlst PAF: ``identity = 100 * nmatch / (nmatch + NM)``."""
    return (
        FieldSpec("query_id", lambda r: r.query_id),
        FieldSpec("target_id", lambda r: r.target_id),
        FieldSpec("strand", _strand),
        FieldSpec("identity", lambda r: r.identity_nmatch_nm, tol=1e-6),
        *_coords(),
    )


def gmlst_kma_fields() -> tuple[FieldSpec, ...]:
    """gmlst KMA: ``identity = Template_Identity``, ``coverage = Template_Coverage / 100``."""
    return (
        FieldSpec("query_id", lambda r: r.query_id),
        FieldSpec("target_id", lambda r: r.target_id),
        FieldSpec("identity", _identity, tol=1e-6),
        FieldSpec("coverage", lambda r: r.target_coverage, tol=1e-9),
    )


def gmlst_mummer_fields() -> tuple[FieldSpec, ...]:
    """gmlst MUMmer: ``identity = [% IDY]``; strand comes from gseek's S2 > E2 fix."""
    return (
        FieldSpec("query_id", lambda r: r.query_id),
        FieldSpec("target_id", lambda r: r.target_id),
        FieldSpec("strand", _strand),
        FieldSpec("identity", _identity, tol=1e-6),
    )


CONSUMER_LIBRARIES: dict[str, Callable[[], tuple[FieldSpec, ...]]] = {
    "gside_blast": gside_blast_fields,
    "gside_paf": gside_paf_fields,
    "gspec_blast": gspec_blast_fields,
    "gspec_paf": gspec_paf_fields,
    "gmlst_blast": gmlst_blast_fields,
    "gmlst_paf": gmlst_paf_fields,
    "gmlst_kma": gmlst_kma_fields,
    "gmlst_mummer": gmlst_mummer_fields,
}


__all__ = [
    "CONSUMER_LIBRARIES",
    "DEFAULT_KEY_FIELDS",
    "FIXTURE_HEADER_PREFIX",
    "FieldDiff",
    "FieldSpec",
    "ParityReport",
    "compare_records",
    "fixture_provenance",
    "gmlst_blast_fields",
    "gmlst_kma_fields",
    "gmlst_mummer_fields",
    "gmlst_paf_fields",
    "gside_blast_fields",
    "gside_paf_fields",
    "gspec_blast_fields",
    "gspec_paf_fields",
    "read_fixture",
    "shadow",
    "to_golden",
    "write_fixture",
]
