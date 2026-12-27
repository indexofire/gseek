"""Distance runner orchestration."""

from __future__ import annotations

import time
from pathlib import Path

from gseek.adapter import (
    DistanceAdapter,
    DistanceRequest,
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
    CommandRecord,
    DistanceRecord,
    DistanceResult,
    DistanceStats,
    InputRef,
    Issue,
)
from gseek.provenance import (
    distance_result_hash,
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


def run_distance(
    request: DistanceRequest,
    *,
    backend: str | None = None,
    adapter: DistanceAdapter | None = None,
    resolver: ToolResolver | None = None,
    executor: Executor | None = None,
    store: IndexStore | None = None,
    manifest_path: Path | None = None,
    record_manifest: bool = True,
    query_refs: tuple[InputRef, ...] | None = None,
    target_refs: tuple[InputRef, ...] | None = None,
    verify_inputs: bool = False,
) -> DistanceResult:
    """Run one MinHash/distance request.

    ``query_refs``/``target_refs`` accept precomputed input references so
    callers that already hashed the files do not pay the scan again.
    ``verify_inputs=True`` re-hashes them after the command and rejects a run
    whose input changed mid-flight.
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
        output_kind=OutputKind.DISTANCE,
    )
    if not isinstance(selected, DistanceAdapter):
        raise UnsupportedFeatureError("selected adapter does not implement distance")
    distance_adapter: DistanceAdapter = selected
    spec = distance_adapter.spec

    resolver = resolver or _default_resolver()
    executor = executor or Executor()
    store = store or IndexStore()
    probe, tools, executor = _probe_and_bind(distance_adapter, resolver=resolver, executor=executor)

    if query_refs is not None:
        validate_ref_paths(query_refs, request.query, role="query")
    if target_refs is not None:
        validate_ref_paths(target_refs, request.reference, role="target")
    if query_refs is None:
        query_refs = _prepare_queries(request, compute_records=record_manifest)
    if target_refs is None:
        target_files, target_refs = _prepare_targets(request, compute_records=record_manifest)
    else:
        target_files = tuple(Path(ref.path) for ref in target_refs)
    effective_request = _with_resolved_targets(request, target_files)
    executor = _bind_request_tools(distance_adapter, effective_request, probe, resolver, executor)
    params = _effective_params(distance_adapter, effective_request)

    index, index_commands, lease = _ensure_index(
        adapter=distance_adapter,
        request=effective_request,
        target_refs=target_refs,
        tools=tools,
        executor=executor,
        store=store,
        policy=request.index_policy,
    )
    distance_commands: tuple[CommandRecord, ...] = ()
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
        plan = distance_adapter.plan_distance(effective_request, index, ctx)
        parse_ctx = ParseContext(
            request=effective_request,
            plan=plan,
            workspace=workspace.root,
            index=index,
            tools=tuple(tool.to_tool_ref() for tool in tools),
        )

        align_started = time.monotonic()
        distance_commands, records = _execute_plan(
            plan,
            executor=executor,
            phase="distance",
            plan_kind="distance",
            parse_ctx=parse_ctx,
            parse=distance_adapter.parse_distance,
        )
        normalized = _checked_records(records, DistanceRecord, spec.name)
        if verify_inputs:
            verify_refs_unchanged(query_refs, role="query")
            verify_refs_unchanged(target_refs, role="target")
        runtime_s = time.monotonic() - align_started
        stats = DistanceStats(
            record_count=len(normalized),
            query_count=len({record.query_id for record in normalized}),
            reference_count=len({record.reference_id for record in normalized}),
            runtime_s=runtime_s,
        )
        commands = (*index_commands, *distance_commands)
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
                result_hash_value=distance_result_hash(normalized),
            )
        result = DistanceResult(
            backend=spec.name,
            records=normalized,
            inputs=query_refs,
            references=target_refs,
            params=params,
            stats=stats,
            index=index,
            manifest=manifest,
        )
        if destination is not None:
            assert manifest is not None
            write_manifest(destination, manifest)
        return result
    except GseekError as exc:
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
                    *distance_commands,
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
