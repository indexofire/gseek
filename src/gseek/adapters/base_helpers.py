"""Pure parsing, parameter, and numeric helpers shared by adapters."""

from __future__ import annotations

import math
import re
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass
from typing import TYPE_CHECKING

from gseek.errors import ParseError, UnsupportedFeatureError
from gseek.types import JsonValue

if TYPE_CHECKING:
    from gseek.adapter import ParseContext


def iter_data_lines(
    stream: Iterable[str],
    *,
    skip_prefixes: tuple[str, ...] = ("#",),
    start_line: int = 1,
) -> Iterator[tuple[int, str]]:
    """Yield ``(line_number, stripped_line)`` for non-empty data lines.

    Line numbers accumulate across every file yielded by *stream*: adapters
    are single-result-file by contract, so per-file resets are not attempted.
    """
    if len(skip_prefixes) == 1:
        # Fast path: a direct startswith beats the any-generator (~5x) and
        # this iterator underpins every adapter's parse loop.
        prefix = skip_prefixes[0]
        for offset, raw in enumerate(stream):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            if line.startswith(prefix):
                continue
            yield start_line + offset, line
        return
    for offset, raw in enumerate(stream):
        line = raw.rstrip("\r\n")
        if not line.strip():
            continue
        if any(line.startswith(prefix) for prefix in skip_prefixes):
            continue
        yield start_line + offset, line


def split_tab(
    line: str,
    *,
    path: str | None = None,
    line_number: int | None = None,
    min_fields: int = 1,
) -> list[str]:
    """Split a tab-delimited line and enforce a minimum field count."""
    fields = line.split("\t")
    if len(fields) < min_fields:
        raise ParseError(
            f"expected at least {min_fields} tab-delimited fields, got {len(fields)}",
            path=path,
            line_number=line_number,
            raw_line=line,
        )
    return fields


def parse_tag_fields(fields: Iterable[str]) -> dict[str, str]:
    """Parse ``KEY:TYPE:VALUE`` tags (PAF/SAM) into a plain mapping.

    The type character is dropped; the value is preserved verbatim. Malformed
    tags without at least two colons are skipped rather than failing the whole
    record, matching the tolerant behaviour of the consumers.
    """
    tags: dict[str, str] = {}
    for raw in fields:
        key, separator, rest = raw.partition(":")
        if not separator:
            continue
        _type, separator, value = rest.partition(":")
        if not separator:
            continue
        tags[key] = value
    return tags


def parse_sam_tags(fields: Iterable[str]) -> dict[str, str]:
    """Parse SAM optional fields (``NM:i:3`` → ``{"NM": "3"}``)."""
    return parse_tag_fields(fields)


def result_lines(
    ctx: ParseContext,
    stream: Iterable[str] | None,
) -> Iterator[str]:
    """Yield tool output lines from *stream* when streaming, else result files."""
    if stream is not None:
        yield from stream
        return
    for path in ctx.plan.result_files:
        with path.open(encoding="utf-8", errors="replace") as handle:
            yield from handle


def finite_float(value: str) -> float:
    """Parse a float and reject non-finite values (``inf``/``nan``).

    Raising ``ValueError`` keeps the callers' existing
    ``except (TypeError, ValueError)`` mapping to a contextful
    :class:`~gseek.errors.ParseError` instead of an unlocalized model error.
    """
    parsed = float(value)
    if not math.isfinite(parsed):
        raise ValueError(f"non-finite value: {value!r}")
    return parsed


def float_or_none(value: str | None) -> float | None:
    """Parse an optional tool-provided float; absent/unparseable becomes None.

    Non-finite values (``nan``/``inf``) also become ``None``: the normalized
    record model rejects them, and a pathological tool field must not crash an
    otherwise complete parse.
    """
    if value is None:
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    return parsed if math.isfinite(parsed) else None


@dataclass(frozen=True, slots=True)
class NumericParam:
    """Type/range contract for one numeric adapter parameter.

    Values are passed to tools as their own argv element; requiring a real
    ``int``/``float`` keeps option-like strings (``"--flag"``) off the
    command line, where some tools would parse them as extra options.
    """

    integer: bool = False
    minimum: float | None = None
    maximum: float | None = None
    exclusive_minimum: bool = False
    nullable: bool = False

    def describe(self) -> str:
        kind = "an integer" if self.integer else "a finite number"
        bounds: list[str] = []
        if self.minimum is not None:
            bounds.append(f"{'>' if self.exclusive_minimum else '>='} {self.minimum:g}")
        if self.maximum is not None:
            bounds.append(f"<= {self.maximum:g}")
        return f"{kind} {' and '.join(bounds)}".rstrip()

    def accepts(self, value: JsonValue) -> bool:
        if isinstance(value, bool):
            return False
        if self.integer:
            if not isinstance(value, int):
                return False
        elif not isinstance(value, (int, float)) or not math.isfinite(value):
            return False
        number = float(value)
        if self.minimum is not None and (
            number < self.minimum or (self.exclusive_minimum and number == self.minimum)
        ):
            return False
        return self.maximum is None or number <= self.maximum


def check_numeric_params(
    params: Mapping[str, JsonValue],
    specs: Mapping[str, NumericParam],
    *,
    backend: str,
) -> None:
    """Raise :class:`UnsupportedFeatureError` for a present param that breaks its spec."""
    for name, spec in specs.items():
        if name not in params:
            continue
        value = params[name]
        if value is None and spec.nullable:
            continue
        if not spec.accepts(value):
            raise UnsupportedFeatureError(
                f"{backend} {name} must be {spec.describe()}, got {value!r}",
                context={"backend": backend, name: repr(value)},
            )


def check_pattern_param(
    params: Mapping[str, JsonValue],
    name: str,
    pattern: re.Pattern[str],
    *,
    backend: str,
    expected: str,
) -> None:
    """Raise :class:`UnsupportedFeatureError` unless a present string param fully matches."""
    if name not in params or params[name] is None:
        return
    value = params[name]
    if not isinstance(value, str) or pattern.fullmatch(value) is None:
        raise UnsupportedFeatureError(
            f"{backend} {name} must be {expected}, got {value!r}",
            context={"backend": backend, name: repr(value)},
        )
