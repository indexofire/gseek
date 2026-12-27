"""Tool-backed CLI commands: pairwise and ispcr."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from gseek.errors import UsageError
from gseek.provenance import to_jsonable

from .render import _render_table


def _cmd_pairwise(args: argparse.Namespace) -> int:
    from gseek.pairwise import pairwise_align, pairwise_fasta

    scores = {
        key: value
        for key, value in (("match", args.match), ("mismatch", args.mismatch), ("gap", args.gap))
        if value is not None
    }
    if args.mode == "local":
        scores.setdefault("match", 1)
    query_is_file, target_is_file = Path(args.query).is_file(), Path(args.target).is_file()
    if query_is_file or target_is_file:
        if not target_is_file:
            raise UsageError("--target must be a FASTA path when --query is a path")
        query: str | Path = Path(args.query) if query_is_file else args.query
        results = pairwise_fasta(
            query, Path(args.target), mode=args.mode, max_edits=args.max_edits, **scores
        )
    else:
        results = (
            pairwise_align(
                args.query, args.target, mode=args.mode, max_edits=args.max_edits, **scores
            ),
        )
    documents = [result.to_document() for result in results]
    rows: list[dict[str, Any]] = []
    for result in results:
        for record in result.alignments:
            rows.append(
                {
                    "QUERY": result.query_id,
                    "TARGET": result.target_id,
                    "MODE": result.mode,
                    "Q_START": int(record.query_start or 0) + 1,
                    "Q_END": int(record.query_end or 0),
                    "T_START": int(record.target_start or 0) + 1,
                    "T_END": int(record.target_end or 0),
                    "EDITS": record.tags.get("edit_distance", "-"),
                    "IDENTITY": f"{record.identity:.2f}",
                    "CIGAR": record.tags["cigar"],
                }
            )
    if args.format == "json":
        payload: Any = (
            documents[0]
            if len(documents) == 1
            else {
                "schema": documents[0]["schema"],
                "tool": documents[0]["tool"],
                "mode": args.mode,
                "params": documents[0]["params"],
                "targets": list(documents),
            }
        )
        text = json.dumps(to_jsonable(payload), indent=2, ensure_ascii=False)
    elif args.format == "tsv":
        header = [
            "QUERY",
            "TARGET",
            "MODE",
            "Q_START",
            "Q_END",
            "T_START",
            "T_END",
            "EDITS",
            "IDENTITY",
            "CIGAR",
        ]
        lines = ["\t".join(header)]
        lines.extend("\t".join(str(row[column]) for column in header) for row in rows)
        text = "\n".join(lines)
    elif not rows:
        text = "no alignment"
    else:
        text = _render_table(
            [
                "QUERY",
                "TARGET",
                "MODE",
                "Q_START",
                "Q_END",
                "T_START",
                "T_END",
                "EDITS",
                "IDENTITY",
                "CIGAR",
            ],
            rows,
        )
    if args.output is not None:
        args.output.write_text(text + "\n", encoding="utf-8")
    else:
        print(text)
    return 0


def _cmd_ispcr(args: argparse.Namespace) -> int:
    from gseek.ispcr import ispcr, read_primers

    pairs: list[object] = []
    for primer_path in args.primers:
        pairs.extend(read_primers(primer_path))
    kwargs: dict[str, Any] = {}
    if args.max_mismatches is not None:
        kwargs["max_mismatches"] = args.max_mismatches
    if args.max_edits is not None:
        kwargs["max_edits"] = args.max_edits
    if args.min_size is not None:
        kwargs["min_size"] = args.min_size
    if args.max_size is not None:
        kwargs["max_size"] = args.max_size

    documents = []
    rows: list[dict[str, Any]] = []
    positive: set[str] = set()
    for query in args.query:
        result = ispcr(query, pairs, **kwargs)  # type: ignore[arg-type]
        documents.append(result.to_document())
        positive.update(result.pairs)
        for amplicon in result.amplicons:
            rows.append(
                {
                    "FILE": query.name,
                    "PAIR": amplicon.pair,
                    "CONTIG": amplicon.contig,
                    "START": amplicon.start + 1,
                    "END": amplicon.end,
                    "SIZE": amplicon.size,
                    "FWD_MM": amplicon.forward_mismatches,
                    "REV_MM": amplicon.reverse_mismatches,
                }
            )
    text: str
    if args.format == "json":
        payload: Any = (
            documents[0]
            if len(documents) == 1
            else {
                "schema": documents[0]["schema"],
                "tool": documents[0]["tool"],
                # All queries share one call, so the first document carries the
                # complete parameter set (including max_edits and the size
                # overrides); copying it keeps e.g. --max-mismatches 0.
                "params": dict(documents[0]["params"]),
                "primers": documents[0]["primers"],
                "files": [entry for document in documents for entry in document["files"]],
                "summary": {
                    "pairs_tested": documents[0]["summary"]["pairs_tested"],
                    "pairs_positive": len(positive),
                },
            }
        )
        text = json.dumps(to_jsonable(payload), indent=2, ensure_ascii=False)
    elif args.format == "tsv":
        header = ["FILE", "PAIR", "CONTIG", "START", "END", "SIZE", "FWD_MM", "REV_MM"]
        lines = ["\t".join(header)]
        lines.extend("\t".join(str(row[column]) for column in header) for row in rows)
        text = "\n".join(lines)
    elif not rows:
        text = f"no amplicons ({len(pairs)} primer pair(s) x {len(args.query)} query file(s))"
    else:
        text = _render_table(
            ["FILE", "PAIR", "CONTIG", "START", "END", "SIZE", "FWD_MM", "REV_MM"], rows
        )
    if args.output is not None:
        args.output.write_text(text + "\n", encoding="utf-8")
    else:
        print(text)
    return 0
