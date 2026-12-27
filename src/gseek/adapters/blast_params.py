"""BLAST parameter validation, task mapping, and outfmt helpers."""

from __future__ import annotations

import re
from collections.abc import Mapping
from pathlib import Path

from gseek.errors import UnsupportedFeatureError
from gseek.types import JsonValue

from .base_helpers import NumericParam, check_numeric_params, check_pattern_param

_OUTFMT_FIELDS = (
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "gaps",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
    "stitle",
)
_OUTFMT = "6 " + " ".join(_OUTFMT_FIELDS)


def _outfmt(include_sseq: bool) -> str:
    return _OUTFMT + (" sseq" if include_sseq else "")


_SUPPORTED_TASKS = frozenset(
    {
        "blastn",
        "megablast",
        "dc-megablast",
        "blastp",
        "blastx",
        "blastx-fast",
        "tblastn",
        "tblastx",
    }
)
_TASK_TO_BINARY = {
    "blastn": "blastn",
    "megablast": "blastn",
    "dc-megablast": "blastn",
    "blastp": "blastp",
    "blastx": "blastx",
    "blastx-fast": "blastx",
    "tblastn": "tblastn",
    "tblastx": "tblastx",
}
_TASK_TO_DBTYPE = {
    "blastn": "nucl",
    "megablast": "nucl",
    "dc-megablast": "nucl",
    "blastp": "prot",
    "blastx": "prot",
    "blastx-fast": "prot",
    "tblastn": "nucl",
    "tblastx": "nucl",
}
_PROTEIN_TASKS = frozenset({"blastp", "blastx", "blastx-fast", "tblastn", "tblastx"})
_INDEX_ARTIFACTS = {
    "nucl": ("targets.nhr", "targets.nin", "targets.nsq"),
    "prot": ("targets.phr", "targets.pin", "targets.psq"),
}
_ALLOWED_PARAMS = frozenset(
    {
        "task",
        "dbtype",
        "db",
        "evalue",
        "max_targets",
        "max_target_seqs",
        "min_identity",
        "perc_identity",
        "dust",
        "seg",
        "culling_limit",
        "max_hsps",
        "qcov_hsp_perc",
        "strand",
        "word_size",
        "threads",
        "sseq",
    }
)
_DEFAULT_EVALUE = 1e-5
_DEFAULT_MAX_TARGETS = 500
_NUMERIC_PARAMS = {
    "evalue": NumericParam(minimum=0, exclusive_minimum=True),
    "max_targets": NumericParam(integer=True, minimum=1),
    "max_target_seqs": NumericParam(integer=True, minimum=1),
    "min_identity": NumericParam(minimum=0, maximum=100),
    "perc_identity": NumericParam(minimum=0, maximum=100),
    "culling_limit": NumericParam(integer=True, minimum=0, nullable=True),
    "max_hsps": NumericParam(integer=True, minimum=1, nullable=True),
    "qcov_hsp_perc": NumericParam(minimum=0, maximum=100, nullable=True),
    "word_size": NumericParam(integer=True, minimum=1, nullable=True),
}
_STRAND_RE = re.compile(r"plus|minus|both")
#: ``-dust`` / ``-seg`` take ``yes``/``no`` or their numeric triples.
_FILTER_RES = {
    "dust": (re.compile(r"yes|no|\d+ \d+ \d+"), "'yes', 'no' or 'LEVEL WINDOW LINKER'"),
    "seg": (
        re.compile(r"yes|no|\d+ \d+(?:\.\d+)? \d+(?:\.\d+)?"),
        "'yes', 'no' or 'WINDOW LOCUT HICUT'",
    ),
}


def _validated_params(params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
    unknown = set(params) - _ALLOWED_PARAMS
    if unknown:
        raise UnsupportedFeatureError(
            f"unsupported blast parameters: {sorted(unknown)}",
            context={"params": ", ".join(sorted(unknown))},
        )
    _task_from(params)
    _dbtype_for(params)
    _external_db(params)
    check_numeric_params(params, _NUMERIC_PARAMS, backend="blast")
    check_pattern_param(
        params, "strand", _STRAND_RE, backend="blast", expected="'plus', 'minus' or 'both'"
    )
    for name, (pattern, expected) in _FILTER_RES.items():
        if not isinstance(params.get(name), bool):
            check_pattern_param(params, name, pattern, backend="blast", expected=expected)
    return {str(key): value for key, value in params.items()}


def _external_db(params: Mapping[str, JsonValue]) -> Path | None:
    """Resolve a caller-owned BLAST database prefix (``params['db']``)."""
    raw = params.get("db")
    if raw is None:
        return None
    if not isinstance(raw, (str, Path)):
        raise UnsupportedFeatureError(
            f"db must be a path, got {type(raw).__name__}",
            context={"db": repr(raw)},
        )
    prefix = Path(raw).resolve()
    if not any(
        prefix.parent.joinpath(f"{prefix.name}{suffix}").exists()
        for suffix in (".nhr", ".nin", ".nsq", ".phr", ".pin", ".psq")
    ):
        raise UnsupportedFeatureError(
            f"BLAST database not found at {prefix}",
            context={"db": str(prefix)},
        )
    return prefix


def _task_from(params: Mapping[str, JsonValue]) -> str:
    task = str(params.get("task", "blastn")).lower()
    if task not in _SUPPORTED_TASKS:
        raise UnsupportedFeatureError(
            f"unsupported BLAST task {task!r}; expected one of {sorted(_SUPPORTED_TASKS)}",
            context={"task": task},
        )
    return task


def _dbtype_for(params: Mapping[str, JsonValue]) -> str:
    task = _task_from(params)
    expected = _TASK_TO_DBTYPE[task]
    explicit = params.get("dbtype")
    if explicit is not None and str(explicit).lower() != expected:
        raise UnsupportedFeatureError(
            f"BLAST task {task!r} requires dbtype={expected!r}, got {str(explicit)!r}",
            context={"task": task, "dbtype": str(explicit)},
        )
    return expected
