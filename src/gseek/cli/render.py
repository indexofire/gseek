"""CLI text/JSON rendering and error formatting."""

from __future__ import annotations

import json
import sys
from typing import Any

from gseek.errors import GseekError, render_error
from gseek.provenance import to_jsonable


def _print_json(value: Any) -> None:
    print(json.dumps(to_jsonable(value), indent=2, ensure_ascii=False, sort_keys=False))


def _render_table(columns: list[str], rows: list[dict[str, Any]]) -> str:
    """Render a Unicode box-drawing table (zero-dependency).

    ``rows`` maps column header → cell value; missing keys render as blanks.
    """
    widths = {column: len(column) for column in columns}
    for row in rows:
        for column in columns:
            cell = str(row.get(column, ""))
            widths[column] = max(widths[column], len(cell))

    def border(left: str, middle: str, right: str) -> str:
        segments = ["─" * (widths[column] + 2) for column in columns]
        return left + middle.join(segments) + right

    def cells(row: dict[str, object] | None) -> str:
        values = [str(row.get(column, "")) for column in columns] if row is not None else columns
        padded = [
            f" {value:<{widths[column]}} " for value, column in zip(values, columns, strict=False)
        ]
        return "│" + "│".join(padded) + "│"

    lines = [
        border("┌", "┬", "┐"),
        cells(None),
        border("├", "┼", "┤"),
        *(cells(row) for row in rows),
        border("└", "┴", "┘"),
    ]
    return "\n".join(lines)


def _print_error(exc: BaseException, error_format: str) -> None:
    if error_format != "text":
        print(render_error(exc), file=sys.stderr)
        return
    if isinstance(exc, GseekError):
        print(f"gseek: {exc.message}", file=sys.stderr)
        if exc.hint:
            print(f"hint: {exc.hint}", file=sys.stderr)
        return
    print(f"gseek: {type(exc).__name__}: {exc}", file=sys.stderr)
