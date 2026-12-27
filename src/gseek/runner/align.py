"""Alignment runner orchestration."""

from __future__ import annotations

import time
from pathlib import Path

from gseek.adapter import (
    AlignmentAdapter,
    AlignRequest,
    ParseContext,
    PlanContext,
)
from gseek.errors import (
    ConfigError,
    GseekError,
    UnsupportedFeatureError,
)
from gseek.execution import (
    Executor,
    ToolResolver,
)
from gseek.index import IndexStore
from gseek.model import (
    AlignmentRecord,
    AlignmentResult,
    CommandRecord,
    InputRef,
    Issue,
    build_alignment_stats,
)
from gseek.provenance import (
    alignment_result_hash,
    write_manifest,
)
from gseek.types import OutputKind, RunStatus

from .common import (
    _bind_request_tools,
    _checked_records,
    _execute_plan,
    _open_workspace,
    _probe_and_bind,
    _with_resolved_targets,
    resolve_adapter,
    validate_ref_paths,
    verify_refs_unchanged,
)
from .data import (
    _default_resolver,
    _prepare_manifest_path,
    _prepare_queries,
    _prepare_targets,
)
from .indexing import _build_manifest, _effective_params, _ensure_index


def run_alignment(
    request: AlignRequest,
    *,
    backend: str | None = None,
    adapter: AlignmentAdapter | None = None,
    resolver: ToolResolver | None = None,
    executor: Executor | None = None,
    store: IndexStore | None = None,
    manifest_path: Path | None = None,
    record_manifest: bool = True,
    query_refs: tuple[InputRef, ...] | None = None,
    target_refs: tuple[InputRef, ...] | None = None,
    sort_records: bool = True,
    validate_query_refs: bool = True,
    verify_inputs: bool = False,
) -> AlignmentResult:
    """Run one alignment request and return normalized records plus provenance.

    ``query_refs``/``target_refs`` accept precomputed input references (from
    :func:`gseek.provenance.input_refs`) so callers that already hashed the
    files — replay, verify flows — do not pay the full-file scan again.
    ``sort_records=False`` keeps parser order for consumers that immediately
    re-sort or aggregate the rows. ``validate_query_refs=False`` is reserved for
    batched runs whose request query is an internal merged file while the refs
    describe the original per-file inputs. ``verify_inputs=True`` re-hashes the
    refs after the tool finishes and raises if an input changed mid-run; it is
    off by default because it doubles input I/O.
    """
    started = time.monotonic()
    # Config errors fail fast: before any probe, index build, or command runs.
    destination = _prepare_manifest_path(manifest_path)
    if destination is not None and not record_manifest:
        raise ConfigError("manifest_path requires record_manifest=True")
    selected = resolve_adapter(
        backend=backend,
        adapter=adapter,
        request=request,
        output_kind=OutputKind.ALIGNMENT,
    )
    if not isinstance(selected, AlignmentAdapter):
        raise UnsupportedFeatureError("selected adapter does not implement alignment")
    align_adapter: AlignmentAdapter = selected
    spec = align_adapter.spec

    resolver = resolver or _default_resolver()
    executor = executor or Executor()
    store = store or IndexStore()
    probe, tools, executor = _probe_and_bind(align_adapter, resolver=resolver, executor=executor)

    if query_refs is not None and validate_query_refs:
        validate_ref_paths(query_refs, request.query, role="query")
    if target_refs is not None:
        validate_ref_paths(target_refs, request.target, role="target")
    if query_refs is None:
        query_refs = _prepare_queries(request, compute_records=record_manifest)
    if target_refs is None:
        target_files, target_refs = _prepare_targets(request, compute_records=record_manifest)
    else:
        target_files = tuple(Path(ref.path) for ref in target_refs)
    # Adapters plan indices from the concrete target files, not the user's
    # original directory arguments.
    effective_request = _with_resolved_targets(request, target_files)
    executor = _bind_request_tools(align_adapter, effective_request, probe, resolver, executor)
    params = _effective_params(align_adapter, effective_request)

    index, index_commands, lease = _ensure_index(
        adapter=align_adapter,
        request=effective_request,
        target_refs=target_refs,
        tools=tools,
        executor=executor,
        store=store,
        policy=request.index_policy,
    )
    align_commands: tuple[CommandRecord, ...] = ()
    workspace = _open_workspace(spec, request, lease)
    try:
        index_dir = store.path_for(spec.name, index.key) if index is not None else None
        ctx = PlanContext(
            workspace=workspace.root,
            index_dir=index_dir,
            threads=request.threads,
            query_refs=query_refs,
            target_refs=target_refs,
        )
        plan = align_adapter.plan_align(effective_request, index, ctx)
        parse_ctx = ParseContext(
            request=effective_request,
            plan=plan,
            workspace=workspace.root,
            index=index,
            tools=tuple(tool.to_tool_ref() for tool in tools),
        )

        align_started = time.monotonic()
        align_commands, records = _execute_plan(
            plan,
            executor=executor,
            phase="align",
            plan_kind="alignment",
            parse_ctx=parse_ctx,
            parse=align_adapter.parse_align,
        )
        normalized = _checked_records(records, AlignmentRecord, spec.name)
        if verify_inputs:
            verify_refs_unchanged(query_refs, role="query")
            verify_refs_unchanged(target_refs, role="target")
        runtime_s = time.monotonic() - align_started
        stats = build_alignment_stats(
            normalized,
            query_count=len(query_refs),
            target_count=len(target_refs),
            runtime_s=runtime_s,
        )
        commands = (*index_commands, *align_commands)
        manifest = None
        if record_manifest:
            manifest = _build_manifest(
                spec=spec,
                request=effective_request,
                query_refs=query_refs,
                target_refs=target_refs,
                params=params,
                tools=tools,
                index=index,
                commands=commands,
                started=started,
                env=executor.base_env,
                result_hash_value=alignment_result_hash(normalized),
            )
        result = AlignmentResult(
            backend=spec.name,
            records=normalized,
            inputs=query_refs,
            targets=target_refs,
            params=params,
            stats=stats,
            index=index,
            manifest=manifest,
            sort_records=sort_records,
        )
        if destination is not None:
            assert manifest is not None
            write_manifest(destination, manifest)
        return result
    except GseekError as exc:
        # A failed run still leaves an audit trail: the commands that already
        # ran, the failure itself, and a FAILED status for verify/replay.
        if record_manifest:
            failed_manifest = _build_manifest(
                spec=spec,
                request=effective_request,
                query_refs=query_refs,
                target_refs=target_refs,
                params=params,
                tools=tools,
                index=index,
                commands=(
                    *index_commands,
                    *align_commands,
                    *getattr(exc, "command_records", ()),
                ),
                started=started,
                env=executor.base_env,
                status=RunStatus.FAILED,
                errors=(
                    Issue(
                        code="RUN_FAILED",
                        message=str(exc),
                        severity="error",
                        context={"error": exc.code, "backend": spec.name},
                    ),
                ),
            )
            if destination is not None:
                write_manifest(destination, failed_manifest)
        raise
    finally:
        if lease is not None:
            lease.close()
        workspace.cleanup()
