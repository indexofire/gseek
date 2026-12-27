"""CLI argparse parser and parameter parsing helpers."""

from __future__ import annotations

import argparse
import json
import math
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any, NoReturn

from gseek import __version__
from gseek.errors import UsageError
from gseek.index import IndexPolicy
from gseek.types import InputKind, JsonValue


class _HelpOnErrorHandler(argparse.ArgumentParser):
    """Print the full help on missing/invalid arguments instead of a bare error.

    Subcommands with missing required arguments land the user in the help
    text, not in an argparse usage error. Bare ``gseek`` is handled in
    :func:`main` (exit 0 with help).
    """

    def error(self, message: str) -> NoReturn:
        self.print_help(sys.stderr)
        sys.stderr.write(f"\ngseek: error: {message}\n")
        raise SystemExit(2)


def _build_parser() -> argparse.ArgumentParser:
    parser = _HelpOnErrorHandler(prog="gseek", description="Unified DNA alignment infrastructure")
    parser.add_argument("--version", "-V", action="version", version=f"gseek {__version__}")
    parser.add_argument(
        "--error-format",
        choices=("json", "text"),
        default="json",
        help="error output format (default: json)",
    )
    subparsers = parser.add_subparsers(
        dest="command", required=True, parser_class=_HelpOnErrorHandler
    )

    backends_parser = subparsers.add_parser("backends", help="list registered backends")
    backends_parser.add_argument("--json", action="store_true", help="machine-readable output")

    doctor_parser = subparsers.add_parser("doctor", help="probe registered tools")
    doctor_parser.add_argument("--json", action="store_true", help="machine-readable output")

    index_parser = subparsers.add_parser("index", help="inspect or clean the index cache")
    index_sub = index_parser.add_subparsers(dest="index_command", required=True)
    index_list = index_sub.add_parser("list", help="list cached indexes")
    index_list.add_argument("--json", action="store_true")
    index_gc = index_sub.add_parser("gc", help="garbage-collect cached indexes")
    index_gc.add_argument("--apply", action="store_true", help="actually delete (default: dry run)")
    index_gc.add_argument("--max-bytes", type=int, default=None)
    index_gc.add_argument("--max-age-days", type=float, default=None)
    index_gc.add_argument("--json", action="store_true")

    manifest_parser = subparsers.add_parser("manifest", help="inspect a run manifest")
    manifest_sub = manifest_parser.add_subparsers(dest="manifest_command", required=True)
    manifest_verify = manifest_sub.add_parser("verify", help="verify recorded file hashes")
    manifest_verify.add_argument("path", type=Path)
    manifest_verify.add_argument("--base-dir", "-d", type=Path, default=None)
    manifest_verify.add_argument(
        "--strict-paths",
        action="store_true",
        help=("require every resolved path to stay inside --base-dir (for untrusted manifests)"),
    )
    manifest_verify.add_argument("--json", action="store_true")

    # Convenience alias matching the plan's `gseek verify run.json`.
    verify_parser = subparsers.add_parser("verify", help="verify a run manifest")
    verify_parser.add_argument("path", type=Path)
    verify_parser.add_argument("--base-dir", type=Path, default=None)
    verify_parser.add_argument(
        "--strict-paths",
        action="store_true",
        help=("require every resolved path to stay inside --base-dir (for untrusted manifests)"),
    )
    verify_parser.add_argument("--json", action="store_true")

    replay_parser = subparsers.add_parser("replay", help="re-run a manifest recipe")
    replay_parser.add_argument("path", type=Path)
    replay_parser.add_argument("--base-dir", type=Path, default=None)
    replay_parser.add_argument(
        "--strict-paths",
        action="store_true",
        help=("require every resolved path to stay inside --base-dir (for untrusted manifests)"),
    )
    replay_parser.add_argument(
        "--check",
        "-c",
        action="store_true",
        help="fail if the canonical result hash differs",
    )
    replay_parser.add_argument("--json", action="store_true")

    ispcr_parser = subparsers.add_parser(
        "ispcr", help="in-silico PCR: amplify primer pairs in assemblies"
    )
    ispcr_parser.add_argument(
        "--primers",
        "-p",
        type=Path,
        required=True,
        action="append",
        help="primer table (TSV: name/forward/reverse) or gseek.primers/1 JSON",
    )
    ispcr_parser.add_argument(
        "--query",
        "-q",
        type=Path,
        required=True,
        action="append",
        help="assembly FASTA to amplify in",
    )
    ispcr_parser.add_argument("--max-mismatches", type=int, default=None)
    ispcr_parser.add_argument(
        "--max-edits",
        type=int,
        default=None,
        help="indel-tolerant pass: edits (substitutions + indels) per primer site",
    )
    ispcr_parser.add_argument("--min-size", type=int, default=None)
    ispcr_parser.add_argument("--max-size", type=int, default=None)
    ispcr_parser.add_argument("--output", "-o", type=Path, default=None)
    ispcr_parser.add_argument("--format", "-f", choices=("table", "json", "tsv"), default="table")

    pairwise_parser = subparsers.add_parser(
        "pairwise", help="pairwise alignment (global / infix / local), no tool needed"
    )
    pairwise_parser.add_argument(
        "--query",
        "-q",
        required=True,
        help="query sequence, or a single-record FASTA path",
    )
    pairwise_parser.add_argument(
        "--target",
        "-t",
        required=True,
        help="target sequence, or a (multi-record) FASTA path",
    )
    pairwise_parser.add_argument(
        "--mode", "-m", choices=("global", "infix", "local"), default="infix"
    )
    pairwise_parser.add_argument(
        "--max-edits", type=int, default=None, help="edit budget (global / infix)"
    )
    pairwise_parser.add_argument("--match", type=int, default=None, help="local match score")
    pairwise_parser.add_argument("--mismatch", type=int, default=None, help="local mismatch score")
    pairwise_parser.add_argument("--gap", type=int, default=None, help="local gap score")
    pairwise_parser.add_argument("--output", "-o", type=Path, default=None)
    pairwise_parser.add_argument(
        "--format", "-f", choices=("table", "json", "tsv"), default="table"
    )

    for name, help_text, needs_ref in (
        ("align", "align a query against targets", False),
        ("distance", "compare queries against references", True),
    ):
        command = subparsers.add_parser(name, help=help_text)
        command.add_argument("--backend", "-b", required=True)
        command.add_argument("--query", "-q", type=Path, action="append", required=True)
        command.add_argument(
            "--target" if not needs_ref else "--reference",
            "-t" if not needs_ref else "-r",
            dest="target",
            type=Path,
            action="append",
            required=True,
        )
        command.add_argument("--threads", "-j", type=int, default=1)
        if not needs_ref:
            command.add_argument("--preset", "-p", default=None)
        command.add_argument("--param", "-P", action="append", default=[], metavar="KEY=VALUE")
        command.add_argument(
            "--index", "-i", choices=[policy.value for policy in IndexPolicy], default="auto"
        )
        command.add_argument("--manifest", "-m", type=Path, default=None)
        command.add_argument("--output", "-o", type=Path, default=None)
        if not needs_ref:
            command.add_argument("--paired", action="store_true")
        else:
            command.add_argument(
                "--external-reference",
                "-e",
                action="store_true",
                help="treat --reference as a pre-built .msh/.sig/.zip artifact",
            )
        command.add_argument(
            "--query-kind", "-k", choices=[kind.value for kind in InputKind], default=None
        )
        command.add_argument("--keep-work", "-K", action="store_true")

    return parser


def _parse_params(items: Sequence[str]) -> dict[str, JsonValue]:
    params: dict[str, JsonValue] = {}
    for item in items:
        if "=" not in item:
            raise UsageError(f"--param must be KEY=VALUE, got {item!r}")
        key, raw = item.split("=", 1)
        key = key.strip()
        if not key:
            raise UsageError(f"--param has an empty key: {item!r}")
        try:
            value: Any = json.loads(raw)
        except json.JSONDecodeError:
            value = raw
        if isinstance(value, float) and not math.isfinite(value):
            # NaN/Infinity parse fine but crash canonical JSON mid-run with
            # a bare ValueError far from the user's --param.
            raise UsageError(
                f"--param {key} must be a finite number, got {raw}",
                context={"param": key},
            )
        params[key] = value
    return params
