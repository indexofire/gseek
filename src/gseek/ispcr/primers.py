"""Primer table loading (TSV and ``gseek.primers/1`` JSON)."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Final

from gseek.errors import InputError, UsageError

from .models import (
    DEFAULT_MAX_SIZE,
    DEFAULT_MIN_SIZE,
    PRIMERS_SCHEMA,
    PrimerPair,
)

_MAX_PRIMER_FILE_BYTES: Final = 16 * 1024 * 1024
_MAX_PRIMER_PAIRS: Final = 10_000


def _optional_int(value: Any, *, field: str, source: str) -> int | None:
    """Parse an optional integer, keeping an explicit ``0`` (unlike ``or``)."""
    if value is None or value == "":
        return None
    if isinstance(value, bool):
        raise UsageError(
            f"primer entry in {source} has a boolean {field}: {value!r}",
            context={"file": source, "field": field},
        )
    try:
        return int(value)
    except (TypeError, ValueError) as exc:
        raise UsageError(
            f"primer entry in {source} has a non-integer {field}: {value!r}",
            context={"file": source, "field": field},
        ) from exc


def _primer_from_mapping(row: dict[str, Any], *, source: str) -> PrimerPair:
    missing = [key for key in ("name", "forward", "reverse") if not row.get(key)]
    if missing:
        raise UsageError(
            f"primer entry in {source} lacks {', '.join(missing)}",
            context={"file": source, "missing": ", ".join(missing)},
        )
    min_size = _optional_int(row.get("min_size"), field="min_size", source=source)
    max_size = _optional_int(row.get("max_size"), field="max_size", source=source)
    return PrimerPair(
        name=str(row["name"]),
        forward=str(row["forward"]),
        reverse=str(row["reverse"]),
        min_size=DEFAULT_MIN_SIZE if min_size is None else min_size,
        max_size=DEFAULT_MAX_SIZE if max_size is None else max_size,
        max_mismatches=_optional_int(
            row.get("max_mismatches"), field="max_mismatches", source=source
        ),
        max_edits=_optional_int(row.get("max_edits"), field="max_edits", source=source),
    )


def _read_json_primers(path: Path) -> tuple[PrimerPair, ...]:
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError as exc:
        raise UsageError(
            f"primer file {path} is not valid UTF-8: {exc}",
            context={"file": str(path)},
        ) from exc
    except OSError as exc:
        raise InputError(
            f"primer file not found or unreadable: {path}",
            code="INPUT_NOT_FOUND",
            context={"file": str(path)},
        ) from exc
    try:
        payload: Any = json.loads(text)
    except json.JSONDecodeError as exc:
        raise UsageError(
            f"primer file {path} is not valid JSON: {exc}",
            context={"file": str(path)},
        ) from exc
    if not isinstance(payload, dict):
        raise UsageError(f"primer file {path} must be a JSON object")
    schema = payload.get("schema", PRIMERS_SCHEMA)
    if schema != PRIMERS_SCHEMA:
        raise UsageError(
            f"primer file {path} declares schema {schema!r}, expected {PRIMERS_SCHEMA!r}",
            context={"file": str(path), "schema": str(schema)},
        )
    entries = payload.get("primers")
    if not isinstance(entries, list) or not entries:
        raise UsageError(f"primer file {path} carries no primers")
    if len(entries) > _MAX_PRIMER_PAIRS:
        raise UsageError(
            f"primer file {path} has too many primer pairs: {len(entries)} > {_MAX_PRIMER_PAIRS}",
            context={"file": str(path), "limit": str(_MAX_PRIMER_PAIRS)},
        )
    converted: list[PrimerPair] = []
    for entry in entries:
        if not isinstance(entry, dict):
            raise UsageError(
                f"primer file {path} has a non-object primer entry: {entry!r}",
                context={"file": str(path)},
            )
        converted.append(_primer_from_mapping(entry, source=str(path)))
    return tuple(converted)


def _read_tsv_primers(path: Path) -> tuple[PrimerPair, ...]:
    try:
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fieldnames = reader.fieldnames
            if not fieldnames:
                raise UsageError(f"primer file {path} carries no data rows")
            header = {name.strip().lower() for name in fieldnames if name is not None}
            missing = [column for column in ("name", "forward", "reverse") if column not in header]
            if missing:
                raise UsageError(
                    f"primer table {path} lacks column(s): {', '.join(missing)}",
                    context={"file": str(path), "missing": ", ".join(missing)},
                )
            converted: list[PrimerPair] = []
            for row in reader:
                if all(not (value or "").strip() for value in row.values() if value is not None):
                    continue
                if len(converted) >= _MAX_PRIMER_PAIRS:
                    raise UsageError(
                        f"primer file {path} has too many primer pairs (> {_MAX_PRIMER_PAIRS})",
                        context={"file": str(path), "limit": str(_MAX_PRIMER_PAIRS)},
                    )
                mapping = {
                    str(key).strip().lower(): value
                    for key, value in row.items()
                    if key is not None and str(key).strip()
                }
                converted.append(_primer_from_mapping(mapping, source=str(path)))
    except UnicodeDecodeError as exc:
        raise UsageError(
            f"primer file {path} is not valid UTF-8: {exc}",
            context={"file": str(path)},
        ) from exc
    except csv.Error as exc:
        raise UsageError(
            f"primer table {path} is malformed: {exc}",
            context={"file": str(path)},
        ) from exc
    except OSError as exc:
        raise InputError(
            f"primer file not found or unreadable: {path}",
            code="INPUT_NOT_FOUND",
            context={"file": str(path)},
        ) from exc
    if not converted:
        raise UsageError(f"primer file {path} carries no data rows")
    return tuple(converted)


def read_primers(path: Path) -> tuple[PrimerPair, ...]:
    """Read primer pairs from a TSV table or a ``gseek.primers/1`` JSON file.

    The TSV header must carry ``name``, ``forward`` and ``reverse``; optional
    columns are ``min_size``, ``max_size``, ``max_mismatches`` and
    ``max_edits``. The JSON form is
    ``{"schema": "gseek.primers/1", "primers": [...]}``. Files are capped at
    16 MiB / 10,000 pairs and decoded as UTF-8.
    """
    source = Path(path)
    if not source.is_file():
        raise InputError(
            f"primer file not found or unreadable: {path}",
            code="INPUT_NOT_FOUND",
            context={"file": str(path)},
        )
    try:
        size = source.stat().st_size
    except OSError as exc:
        raise InputError(
            f"primer file not found or unreadable: {path}",
            code="INPUT_NOT_FOUND",
            context={"file": str(path)},
        ) from exc
    if size > _MAX_PRIMER_FILE_BYTES:
        raise UsageError(
            f"primer file {path} exceeds {_MAX_PRIMER_FILE_BYTES} bytes",
            context={"file": str(path), "size": str(size)},
        )
    try:
        with source.open(encoding="utf-8") as handle:
            first_line = next((line for line in handle if line.strip()), "")
    except UnicodeDecodeError as exc:
        raise UsageError(
            f"primer file {path} is not valid UTF-8: {exc}",
            context={"file": str(path)},
        ) from exc
    except OSError as exc:
        raise InputError(
            f"primer file not found or unreadable: {path}",
            code="INPUT_NOT_FOUND",
            context={"file": str(path)},
        ) from exc
    pairs = (
        _read_json_primers(source)
        if first_line.lstrip().startswith(("{", "["))
        else _read_tsv_primers(source)
    )
    names = [pair.name for pair in pairs]
    duplicates = sorted({name for name in names if names.count(name) > 1})
    if duplicates:
        raise UsageError(
            f"primer file {path} repeats pair name(s): {', '.join(duplicates)}",
            context={"file": str(path), "pairs": ", ".join(duplicates)},
        )
    return pairs
