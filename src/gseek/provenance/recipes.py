"""Recipe and canonical result hashes."""

from __future__ import annotations

import hashlib
from collections.abc import Mapping, Sequence

from gseek.model import AlignmentRecord, DistanceRecord, InputRef, ToolRef
from gseek.types import RECIPE_SCHEMA, JsonValue

from .json import sha256_json
from .refs import gseek_version, semantic_params


def recipe_hash(
    *,
    backend: str,
    adapter_version: str,
    inputs: Sequence[InputRef],
    targets: Sequence[InputRef],
    params: Mapping[str, JsonValue],
    tools: Sequence[ToolRef],
    index_key: str | None = None,
    gseek_version_value: str | None = None,
) -> str:
    """Hash the semantic identity of a run (no timestamps/host/paths)."""
    payload = {
        "schema": RECIPE_SCHEMA,
        "gseek_version": gseek_version_value or gseek_version(),
        "backend": backend,
        "adapter_version": adapter_version,
        "params": semantic_params(params),
        "inputs": [
            {"sha256": item.sha256, "kind": item.kind.value, "records": item.records}
            for item in inputs
        ],
        "targets": [
            {"sha256": item.sha256, "kind": item.kind.value, "records": item.records}
            for item in targets
        ],
        "index_key": index_key,
        "tools": [
            {
                "name": tool.name,
                "version": tool.version,
                **({"sha256": tool.sha256} if tool.sha256 is not None else {}),
            }
            for tool in sorted(tools, key=lambda item: item.name)
        ],
    }
    return sha256_json(payload)


def result_hash(records: Sequence[AlignmentRecord]) -> str:
    """Canonical hash of normalized alignment records (order-independent).

    Streams one cached canonical payload per record instead of materializing
    the full JSON document: byte-identical to hashing the serialized list in
    one shot (``json.dumps`` of a list is ``"[" + ",".join(items) + "]"``),
    with O(1) extra memory.
    """
    digest = hashlib.sha256()
    digest.update(b"[")
    for position, record in enumerate(sorted(records, key=AlignmentRecord.stable_key)):
        if position:
            digest.update(b",")
        digest.update(record.canonical_payload().encode("utf-8"))
    digest.update(b"]")
    return digest.hexdigest()


def distance_result_hash(records: Sequence[DistanceRecord]) -> str:
    """Canonical hash of normalized distance records (order-independent)."""
    digest = hashlib.sha256()
    digest.update(b"[")
    for position, record in enumerate(sorted(records, key=DistanceRecord.stable_key)):
        if position:
            digest.update(b",")
        digest.update(record.canonical_payload().encode("utf-8"))
    digest.update(b"]")
    return digest.hexdigest()


def alignment_result_hash(records: Sequence[AlignmentRecord]) -> str:
    """Canonical hash of normalized alignment records."""
    return result_hash(records)
