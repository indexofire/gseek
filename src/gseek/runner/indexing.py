"""Command auditing, index preparation, and manifest construction."""

from __future__ import annotations

import platform
import shutil
import time
from collections.abc import Mapping, Sequence
from typing import cast

from gseek.adapter import (
    AlignmentAdapter,
    AlignRequest,
    DistanceAdapter,
    DistanceRequest,
    IndexRequest,
    PlanContext,
)
from gseek.capabilities import BackendSpec
from gseek.errors import (
    ExecutionError,
    GseekError,
    IndexBuildError,
)
from gseek.execution import (
    CommandPlan,
    Executor,
    ProcessResult,
    StreamedProcess,
    ToolProbe,
    env_for_manifest,
)
from gseek.index import IndexLease, IndexPolicy, IndexStore, compute_index_key
from gseek.model import (
    CommandPhase,
    CommandRecord,
    IndexRef,
    InputRef,
    Issue,
    RunManifest,
)
from gseek.provenance import (
    hostname,
    new_run_id,
    platform_label,
    recipe_hash,
    sha256_json,
    utc_now_iso,
)
from gseek.types import JsonValue, RunStatus


def _current_gseek_version() -> str:
    from gseek.runner import gseek_version

    return gseek_version()


def _command_record(
    result: ProcessResult,
    *,
    phase: CommandPhase,
) -> CommandRecord:
    return CommandRecord(
        phase=phase,
        label=result.plan.label or result.plan.argv[0],
        argv=result.plan.argv,
        cwd=str(result.plan.cwd) if result.plan.cwd is not None else None,
        exit_code=result.returncode,
        duration_s=result.duration_s,
        timed_out=result.timed_out,
        stderr_tail=result.stderr_tail,
        stdout_path=str(result.stdout_path) if result.stdout_path is not None else None,
    )


def _run_commands(
    commands: Sequence[CommandPlan],
    executor: Executor,
    *,
    phase: CommandPhase,
) -> tuple[CommandRecord, ...]:
    records: list[CommandRecord] = []
    for command in commands:
        try:
            result = executor.run(command)
        except ExecutionError as exc:
            # Audit the failing command itself and surface every record run so
            # far: the run-level failure manifest must show what executed.
            exc.command_records = (  # type: ignore[attr-defined]
                *records,
                _command_record_from_error(command, exc, phase=phase),
            )
            raise
        records.append(_command_record(result, phase=phase))
    return tuple(records)


def _execution_like(
    exc: GseekError,
    process: StreamedProcess | None,
) -> ExecutionError:
    """Wrap a non-execution failure with the streamed process's outcome."""
    wrapper = ExecutionError(
        f"{exc.code}: {exc.message}",
        context={"cause": exc.code},
    )
    wrapper.argv = ()
    wrapper.returncode = process.returncode if process is not None else None
    wrapper.stderr = (process.stderr if process is not None else "")[-64_000:]
    wrapper.timed_out = False
    return wrapper


def _command_record_from_error(
    command: CommandPlan,
    exc: ExecutionError,
    *,
    phase: CommandPhase,
) -> CommandRecord:
    return CommandRecord(
        phase=phase,
        label=command.label or command.argv[0],
        argv=command.argv,
        cwd=str(command.cwd) if command.cwd is not None else None,
        exit_code=exc.returncode if exc.returncode is not None else -1,
        duration_s=0.0,
        timed_out=exc.timed_out,
        stderr_tail=exc.stderr,
        stdout_path=str(command.stdout) if command.stdout is not None else None,
    )


def _effective_params(
    adapter: AlignmentAdapter | DistanceAdapter,
    request: AlignRequest | DistanceRequest,
) -> dict[str, JsonValue]:
    params = dict(adapter.semantic_params(request.params))
    if isinstance(request, AlignRequest) and request.target_filter:
        target_filter: list[JsonValue] = []
        target_filter.extend(sorted(request.target_filter))
        params["target_filter"] = target_filter
    return params


def _adapter_identity(spec: BackendSpec) -> str:
    """Adapter implementation identity used in index keys and manifests.

    ``api_version`` alone is static, so a gseek release that changes index
    planning would otherwise reuse stale caches. The package version is part of
    the implementation identity; upgrades invalidate indexes.
    """
    return f"{spec.api_version}+gseek.{_current_gseek_version()}"


def _index_key(
    spec: BackendSpec,
    adapter: AlignmentAdapter | DistanceAdapter,
    request: AlignRequest | DistanceRequest,
    target_refs: tuple[InputRef, ...],
    tools: tuple[ToolProbe, ...],
) -> tuple[str, dict[str, JsonValue], dict[str, str]]:
    """Return the cache key *and* the exact identity inputs it was built from.

    ``publish`` must record the same params/tool versions the key hashed;
    otherwise the archived provenance misdescribes the cache entry.
    """
    tool_versions = {tool.name: tool.version for tool in tools}
    tool_hashes = {tool.name: tool.sha256 for tool in tools if tool.sha256 is not None}
    index_params_fn = getattr(adapter, "index_params", None)
    if callable(index_params_fn):
        index_params = dict(cast(Mapping[str, JsonValue], index_params_fn(request.params)))
    else:
        index_params = dict(adapter.semantic_params(request.params))
    key = compute_index_key(
        adapter=spec.name,
        adapter_version=_adapter_identity(spec),
        targets=target_refs,
        params=index_params,
        tool_versions=tool_versions,
        tool_hashes=tool_hashes or None,
    )
    return key, index_params, tool_versions


def _ensure_index(
    *,
    adapter: AlignmentAdapter | DistanceAdapter,
    request: AlignRequest | DistanceRequest,
    target_refs: tuple[InputRef, ...],
    tools: tuple[ToolProbe, ...],
    executor: Executor,
    store: IndexStore,
    policy: IndexPolicy,
) -> tuple[IndexRef | None, tuple[CommandRecord, ...], IndexLease | None]:
    spec = adapter.spec
    if (
        not store.enabled
        or spec.capabilities.index_scope.value == "none"
        or policy is IndexPolicy.NONE
        or (isinstance(request, DistanceRequest) and request.external_reference)
    ):
        return None, (), None

    key, index_params, tool_versions = _index_key(spec, adapter, request, target_refs, tools)
    with store.lock(spec.name, key):
        existing = store.lookup(spec.name, key)
        if existing is not None and policy is not IndexPolicy.REBUILD:
            lease = store.lease(spec.name, existing.key)
            lease.start()
            return existing, (), lease
        if policy is IndexPolicy.REUSE and existing is None:
            raise IndexBuildError(
                f"index {key} is not cached and index_policy=reuse",
                context={"backend": spec.name, "key": key},
            )

        staging = store.new_staging(spec.name, key)
        try:
            ctx = PlanContext(
                workspace=staging,
                index_dir=staging,
                threads=request.threads,
                target_refs=target_refs,
            )
            target_paths = (
                request.target if isinstance(request, AlignRequest) else request.reference
            )
            index_request = IndexRequest(
                target=tuple(target_paths),
                params=request.params,
                threads=request.threads,
                force=policy is IndexPolicy.REBUILD,
            )
            plan = adapter.plan_index(index_request, ctx)
            if plan is None:
                shutil.rmtree(staging, ignore_errors=True)
                return None, (), None
            records = _run_commands(plan.commands, executor, phase="index")
            source_sha256 = sha256_json(
                [
                    {"sha256": ref.sha256, "kind": ref.kind.value, "size": ref.size}
                    for ref in target_refs
                ]
            )
            published = store.publish(
                staging,
                adapter=spec.name,
                key=key,
                adapter_version=_adapter_identity(spec),
                entry=plan.entry,
                artifacts=plan.artifacts,
                source_sha256=source_sha256,
                params=plan.params or index_params,
                tool_versions=tool_versions,
                replace=policy is IndexPolicy.REBUILD,
            )
            lease = store.lease(spec.name, published.key)
            lease.start()
            return published, records, lease
        except BaseException:
            shutil.rmtree(staging, ignore_errors=True)
            raise


def _build_manifest(
    *,
    spec: BackendSpec,
    request: AlignRequest | DistanceRequest,
    query_refs: tuple[InputRef, ...],
    target_refs: tuple[InputRef, ...],
    params: dict[str, JsonValue],
    tools: tuple[ToolProbe, ...],
    index: IndexRef | None,
    commands: tuple[CommandRecord, ...],
    started: float,
    env: Mapping[str, str] | None = None,
    result_hash_value: str | None = None,
    warnings: tuple[Issue, ...] = (),
    status: RunStatus = RunStatus.OK,
    errors: tuple[Issue, ...] = (),
) -> RunManifest:
    tool_refs = tuple(tool.to_tool_ref() for tool in tools)
    digest = recipe_hash(
        backend=spec.name,
        adapter_version=spec.api_version,
        inputs=query_refs,
        targets=target_refs,
        params=params,
        tools=tool_refs,
        index_key=index.key if index is not None else None,
    )
    return RunManifest(
        run_id=new_run_id(),
        recipe_hash=digest,
        created_at=utc_now_iso(),
        gseek_version=_current_gseek_version(),
        python_version=platform.python_version(),
        platform=platform_label(),
        hostname=hostname(),
        backend=spec.name,
        backend_version=spec.api_version,
        tools=tool_refs,
        inputs=query_refs,
        targets=target_refs,
        index=index,
        params=params,
        commands=commands,
        result_hash=result_hash_value,
        env=env_for_manifest(env),
        status=status,
        errors=errors,
        duration_s=time.monotonic() - started,
        warnings=warnings,
        extra={
            "kind": "alignment" if isinstance(request, AlignRequest) else "distance",
            "threads": request.threads,
            "paired": isinstance(request, AlignRequest) and request.paired,
            "index_policy": request.index_policy.value,
            "external_reference": (
                isinstance(request, DistanceRequest) and request.external_reference
            ),
        },
    )
