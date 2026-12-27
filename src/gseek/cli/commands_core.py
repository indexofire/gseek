"""Core CLI commands: backends, doctor, index, manifest, replay, align."""

from __future__ import annotations

import argparse
import json
import sys
from typing import Any

from gseek.api import align, backends, distance, replay, verify
from gseek.execution import ToolResolver
from gseek.index import IndexPolicy, IndexStore
from gseek.provenance import read_manifest, to_jsonable
from gseek.registry import get_backend
from gseek.types import InputKind

from .parser import _parse_params
from .render import _print_json, _render_table


def _cmd_backends(args: argparse.Namespace) -> int:
    specs = backends()
    if args.json:
        _print_json(
            [
                {
                    "name": spec.name,
                    "family": spec.family,
                    "summary": spec.summary,
                    "aliases": list(spec.aliases),
                    "capabilities": to_jsonable(spec.capabilities),
                    "tools": to_jsonable(spec.tools),
                }
                for spec in specs
            ]
        )
        return 0
    if not specs:
        print("no backends registered (see dev/development-plan.md)")
        return 0
    rows = []
    for spec in specs:
        caps = spec.capabilities
        inputs = "/".join(sorted(kind.value for kind in caps.inputs))
        outputs = "/".join(sorted(kind.value for kind in caps.outputs))
        rows.append(
            {
                "Backend": spec.name,
                "Family": spec.family,
                "Input": inputs,
                "Output": outputs,
                "Summary": spec.summary,
            }
        )
    print(_render_table(["Backend", "Family", "Input", "Output", "Summary"], rows))
    return 0


def _cmd_doctor(args: argparse.Namespace) -> int:
    specs = backends()
    resolver = ToolResolver()
    report: list[dict[str, Any]] = []
    failed = False
    for spec in specs:
        adapter = get_backend(spec.name)
        probe = adapter.probe(resolver, strict=False)
        record = {
            "backend": spec.name,
            "ok": probe.ok,
            "error": probe.error,
            "tools": [
                {
                    "name": tool.name,
                    "path": str(tool.path) if tool.path is not None else None,
                    "version": tool.version,
                    "ok": tool.ok,
                    "error": tool.error,
                }
                for tool in probe.tools
            ],
        }
        report.append(record)
        failed = failed or not probe.ok
    if args.json:
        _print_json(report)
    elif not report:
        print("no backends registered (nothing to probe)")
    else:
        rows = []
        for record in report:
            status = "ok" if record["ok"] else "MISSING"
            rows.append(
                {
                    "Backend": record["backend"],
                    "Status": status,
                    "Tool": "",
                    "Version": "",
                    "Path": "",
                }
            )
            for tool in record["tools"]:
                rows.append(
                    {
                        "Backend": "",
                        "Status": "",
                        "Tool": tool["name"],
                        "Version": tool["version"] or "-",
                        "Path": tool["path"] or "-",
                    }
                )
        print(_render_table(["Backend", "Status", "Tool", "Version", "Path"], rows))
    return 1 if failed else 0


def _cmd_index(args: argparse.Namespace) -> int:
    store = IndexStore()
    if args.index_command == "list":
        entries = store.list_indexes()
        if args.json:
            _print_json(entries)
        elif not entries:
            print(f"no cached indexes under {store.index_root}")
        else:
            rows = [
                {
                    "Adapter": entry.adapter,
                    "Key": entry.key[:16] + "…",
                    "Size": f"{entry.size_bytes:,} B",
                    "Created": entry.created_at or "-",
                }
                for entry in entries
            ]
            print(_render_table(["Adapter", "Key", "Size", "Created"], rows))
        return 0

    removed = store.gc(
        max_bytes=args.max_bytes,
        max_age_days=args.max_age_days,
        dry_run=not args.apply,
    )
    if args.json:
        _print_json(removed)
    elif not removed:
        print("nothing to collect")
    else:
        verb = "removed" if args.apply else "would remove"
        for entry in removed:
            print(f"{verb}: {entry.adapter}/{entry.key} ({entry.size_bytes} B)")
    return 0


def _cmd_manifest(args: argparse.Namespace) -> int:
    manifest = read_manifest(args.path)
    base_dir = args.base_dir if args.base_dir is not None else args.path.resolve().parent
    # Pass the parsed document: verify() must not read and parse the file again.
    issues = verify(manifest, base_dir=base_dir, strict_paths=args.strict_paths)
    if args.json:
        _print_json({"manifest": manifest.to_dict(), "issues": issues})
    else:
        print(f"manifest: {manifest.run_id}")
        print(f"backend:  {manifest.backend}")
        print(f"recipe:   {manifest.recipe_hash}")
        if issues:
            for issue in issues:
                print(f"{issue.severity.upper()}: {issue.code}: {issue.message}")
        else:
            print("all recorded file hashes match")
    return 4 if issues else 0


def _cmd_replay(args: argparse.Namespace) -> int:
    outcome = replay(
        args.path,
        check=args.check,
        base_dir=args.base_dir,
        strict_paths=args.strict_paths,
    )
    if args.json:
        print(json.dumps(outcome.to_dict(), ensure_ascii=False, sort_keys=True))
        return 0
    print(
        f"{outcome.manifest.backend} replay records={len(outcome.result.records)} "
        f"matches={outcome.matches}"
    )
    return 0


def _cmd_run(args: argparse.Namespace, *, distance_mode: bool) -> int:
    params = _parse_params(args.param)
    preset = getattr(args, "preset", None)
    if preset:
        params["preset"] = preset
    common = {
        "backend": args.backend,
        "query": tuple(args.query),
        "params": params,
        "threads": args.threads,
        "index": IndexPolicy(args.index),
        "keep_work": args.keep_work,
        "manifest": args.manifest,
        "query_kind": InputKind(args.query_kind) if args.query_kind else None,
    }
    if distance_mode:
        result = distance(
            reference=tuple(args.target),
            external_reference=args.external_reference,
            **common,
        )
    else:
        result = align(target=tuple(args.target), paired=args.paired, **common)
    document = result.to_dict(include_manifest=False)
    if args.output is not None:
        # Stream to the file instead of building the whole indented document
        # in memory (million-record results would triple peak RSS).
        with args.output.open("w", encoding="utf-8") as handle:
            json.dump(document, handle, indent=2, ensure_ascii=False)
            handle.write("\n")
        return 0
    json.dump(document, sys.stdout, indent=2, ensure_ascii=False)
    sys.stdout.write("\n")
    return 0
