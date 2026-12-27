"""Hashing, canonical JSON, recipes, and run-manifest persistence."""

from __future__ import annotations

from .hashing import (
    _tree_digest_and_size as _tree_digest_and_size,
)
from .hashing import (
    directory_size,
    sha256_bytes,
    sha256_file,
    sha256_text,
    sha256_tree,
    validate_path_text,
)
from .hashing import (
    hash_and_count as hash_and_count,
)
from .json import canonical_json, sha256_json, to_jsonable
from .manifest import read_manifest, verify_manifest, write_manifest
from .recipes import alignment_result_hash, distance_result_hash, recipe_hash, result_hash
from .refs import (
    VOLATILE_PARAM_KEYS,
    file_ref,
    gseek_version,
    hostname,
    input_ref,
    input_refs,
    new_run_id,
    platform_label,
    semantic_params,
    tool_refs,
    utc_now_iso,
)

__all__ = [
    "VOLATILE_PARAM_KEYS",
    "alignment_result_hash",
    "canonical_json",
    "directory_size",
    "distance_result_hash",
    "file_ref",
    "gseek_version",
    "hostname",
    "input_ref",
    "input_refs",
    "new_run_id",
    "platform_label",
    "read_manifest",
    "recipe_hash",
    "result_hash",
    "semantic_params",
    "sha256_bytes",
    "sha256_file",
    "sha256_json",
    "sha256_text",
    "sha256_tree",
    "to_jsonable",
    "tool_refs",
    "utc_now_iso",
    "validate_path_text",
    "verify_manifest",
    "write_manifest",
]
