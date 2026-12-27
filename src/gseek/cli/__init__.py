"""Minimal stdlib CLI: backends, doctor, index cache, manifest verify, align."""

from __future__ import annotations

import sys
from collections.abc import Sequence

from gseek.errors import GseekError, UsageError

from .commands_core import (
    _cmd_backends,
    _cmd_doctor,
    _cmd_index,
    _cmd_manifest,
    _cmd_replay,
    _cmd_run,
)
from .commands_tools import _cmd_ispcr, _cmd_pairwise
from .parser import _build_parser
from .parser import _parse_params as _parse_params
from .render import _print_error
from .render import _print_json as _print_json
from .render import _render_table as _render_table


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    resolved = list(sys.argv[1:] if argv is None else argv)
    if not resolved:
        # Bare invocation: print help instead of a "required" error.
        parser.print_help()
        return 0
    args = parser.parse_args(resolved)
    try:
        if args.command == "backends":
            return _cmd_backends(args)
        if args.command == "doctor":
            return _cmd_doctor(args)
        if args.command == "index":
            return _cmd_index(args)
        if args.command in ("manifest", "verify"):
            return _cmd_manifest(args)
        if args.command == "replay":
            return _cmd_replay(args)
        if args.command == "ispcr":
            return _cmd_ispcr(args)
        if args.command == "pairwise":
            return _cmd_pairwise(args)
        if args.command == "align":
            return _cmd_run(args, distance_mode=False)
        if args.command == "distance":
            return _cmd_run(args, distance_mode=True)
        raise UsageError(f"unknown command: {args.command}")
    except GseekError as exc:
        _print_error(exc, args.error_format)
        return exc.exit_code
    except KeyboardInterrupt:  # pragma: no cover - interactive
        print("interrupted", file=sys.stderr)
        return 130
    except Exception as exc:
        _print_error(exc, args.error_format)
        return 1
