"""Input reference preparation and resolver reuse."""

from __future__ import annotations

from pathlib import Path

from gseek.adapter import (
    AlignRequest,
    DistanceRequest,
)
from gseek.capabilities import BackendSpec
from gseek.errors import (
    InputError,
)
from gseek.execution import (
    ToolResolver,
)
from gseek.index import IndexPolicy, IndexStore
from gseek.io import expand_fasta_paths
from gseek.model import (
    InputRef,
)
from gseek.provenance import (
    directory_size,
    input_refs,
)
from gseek.types import InputKind

_SHARED_RESOLVER: ToolResolver | None = None


def _default_resolver() -> ToolResolver:
    """Process-level default resolver.

    Probing spawns one subprocess per tool (~40ms each): creating a fresh
    resolver per API call re-paid that cost on every invocation (~240ms for
    the BLAST suite). Tool versions do not change within a process, so the
    instance cache is safe to share.
    """
    global _SHARED_RESOLVER
    if _SHARED_RESOLVER is None:
        _SHARED_RESOLVER = ToolResolver()
    return _SHARED_RESOLVER


def _prepare_targets(
    request: AlignRequest | DistanceRequest,
    *,
    compute_records: bool = True,
) -> tuple[tuple[Path, ...], tuple[InputRef, ...]]:
    raw = request.target if isinstance(request, AlignRequest) else request.reference
    if isinstance(request, DistanceRequest) and request.external_reference:
        files = tuple(path.resolve() for path in raw)
        if request.external_sha256 is not None and request.external_size is not None:
            refs = tuple(
                _external_ref(path, request.external_sha256, request.external_size)
                for path in files
            )
            return files, refs
        return files, input_refs(files, kind=InputKind.SKETCH, compute_records=False)
    files = expand_fasta_paths(raw)
    return files, input_refs(files, compute_records=compute_records)


def _external_ref(path: Path, sha256: str, size: int) -> InputRef:
    if path.is_dir():
        actual_size = directory_size(path)
    elif path.is_file():
        actual_size = path.stat().st_size
    else:
        raise InputError(f"external reference not found: {path}", context={"path": str(path)})
    if actual_size != size:
        raise InputError(
            f"external reference size mismatch: expected {size}, got {actual_size}",
            context={"path": str(path), "expected": str(size), "actual": str(actual_size)},
        )
    return InputRef(
        path=str(path),
        size=size,
        sha256=sha256,
        kind=InputKind.SKETCH,
        records=None,
        compressed=False,
    )


def _prepare_queries(
    request: AlignRequest | DistanceRequest, *, compute_records: bool = True
) -> tuple[InputRef, ...]:
    kind = request.query_kind
    return input_refs(request.query, kind=kind, compute_records=compute_records)


def _prepare_manifest_path(path: Path | None) -> Path | None:
    if path is None:
        return None
    if path.suffix.lower() != ".json":
        raise InputError(f"manifest path must end with .json: {path}", context={"path": str(path)})
    return path


def _index_will_run(spec: BackendSpec, request: AlignRequest, store: IndexStore) -> bool:
    """Whether the request needs a content-addressed target index key."""
    return (
        store.enabled
        and spec.capabilities.index_scope.value != "none"
        and request.index_policy is not IndexPolicy.NONE
    )
