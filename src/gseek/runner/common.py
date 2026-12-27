"""Shared adapter/session/execution helpers for runner orchestration."""

from __future__ import annotations

from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import replace
from pathlib import Path
from typing import Any, cast, overload

from gseek.adapter import (
    AlignmentAdapter,
    AlignPlan,
    AlignRequest,
    DistanceAdapter,
    DistanceRequest,
    ParseContext,
)
from gseek.capabilities import BackendSpec, ToolchainProbe
from gseek.errors import (
    ConfigError,
    ExecutionError,
    GseekError,
    InputError,
    ParseError,
    UnsupportedFeatureError,
)
from gseek.execution import (
    Executor,
    RunWorkspace,
    StreamedProcess,
    ToolProbe,
    ToolResolver,
    create_workspace,
)
from gseek.index import IndexLease
from gseek.model import (
    AlignmentRecord,
    CommandPhase,
    CommandRecord,
    DistanceRecord,
    InputRef,
)
from gseek.provenance import (
    input_refs,
    validate_path_text,
)
from gseek.registry import find_backends, get_backend
from gseek.types import OutputKind

from .indexing import (
    _command_record,
    _command_record_from_error,
    _execution_like,
    _run_commands,
)


def _validate_tools_hook(
    adapter: AlignmentAdapter | DistanceAdapter,
    request: AlignRequest | DistanceRequest,
    probe: ToolchainProbe,
    resolver: ToolResolver,
) -> Mapping[str, Path] | None:
    """Call the optional per-request tool gate (see BaseAdapter.validate_tools).

    Adapters running under lazy probing may return ``{binary: path}``
    bindings for binaries they resolved on demand; the caller merges them
    into the executor so ``GSEEK_<BINARY>``-style resolution still applies.
    """
    validate = getattr(adapter, "validate_tools", None)
    if not callable(validate):
        return None
    bindings = validate(request, probe, resolver)
    return bindings if isinstance(bindings, Mapping) else None


def _probe_and_bind(
    adapter: AlignmentAdapter | DistanceAdapter,
    *,
    resolver: ToolResolver,
    executor: Executor,
) -> tuple[ToolchainProbe, tuple[ToolProbe, ...], Executor]:
    probe = adapter.probe(resolver, strict=True, include_optional=False)
    tools = probe.tools
    executor = executor.with_tool_paths(
        {tool.name: tool.path for tool in tools if tool.path is not None}
    )
    return probe, tools, executor


def _bind_request_tools(
    adapter: AlignmentAdapter | DistanceAdapter,
    request: AlignRequest | DistanceRequest,
    probe: ToolchainProbe,
    resolver: ToolResolver,
    executor: Executor,
) -> Executor:
    bindings = _validate_tools_hook(adapter, request, probe, resolver)
    return executor.with_tool_paths(bindings) if bindings else executor


@overload
def _with_resolved_targets(
    request: AlignRequest, target_files: tuple[Path, ...]
) -> AlignRequest: ...


@overload
def _with_resolved_targets(
    request: DistanceRequest, target_files: tuple[Path, ...]
) -> DistanceRequest: ...


def _with_resolved_targets(
    request: AlignRequest | DistanceRequest, target_files: tuple[Path, ...]
) -> AlignRequest | DistanceRequest:
    if isinstance(request, AlignRequest):
        return replace(request, target=target_files)
    return replace(request, reference=target_files)


def _open_workspace(
    spec: BackendSpec,
    request: AlignRequest | DistanceRequest,
    lease: IndexLease | None,
) -> RunWorkspace:
    try:
        return create_workspace(
            prefix=f"gseek-{spec.name}-",
            parent=request.work_dir,
            keep=request.keep_work,
        )
    except BaseException:
        if lease is not None:
            lease.close()
        raise


def _execute_plan(
    plan: AlignPlan,
    *,
    executor: Executor,
    phase: CommandPhase,
    plan_kind: str,
    parse_ctx: ParseContext,
    parse: Callable[[ParseContext, Iterable[str] | None], Iterator[Any]],
) -> tuple[tuple[CommandRecord, ...], tuple[Any, ...]]:
    """Execute a planned command sequence and parse its records.

    On failure the exception carries the complete command audit trail so the
    failed-run manifest records every command exactly once.
    """
    if plan.stream:
        if not plan.commands:
            raise ConfigError(f"streaming {plan_kind} plan has no commands")
        leading = _run_commands(plan.commands[:-1], executor, phase=phase)
        last = plan.commands[-1]
        streamed: StreamedProcess | None = None
        try:
            with executor.stream(last) as process:
                streamed = process
                parsed = tuple(parse(parse_ctx, process.iter_lines()))
                result = process.wait()
        except GseekError as exc:
            if not getattr(exc, "command_records", None):
                exc.command_records = (  # type: ignore[attr-defined]
                    *leading,
                    _command_record_from_error(
                        last,
                        (
                            exc
                            if isinstance(exc, ExecutionError)
                            else _execution_like(exc, streamed)
                        ),
                        phase=phase,
                    ),
                )
            raise
        return (*leading, _command_record(result, phase=phase)), parsed

    commands = _run_commands(plan.commands, executor, phase=phase)
    try:
        parsed = tuple(parse(parse_ctx, None))
    except GseekError as exc:
        if not getattr(exc, "command_records", None):
            exc.command_records = commands  # type: ignore[attr-defined]
        raise
    return commands, parsed


def _checked_records[RecordT: (AlignmentRecord, DistanceRecord)](
    records: tuple[Any, ...],
    record_cls: type[RecordT],
    backend: str,
) -> tuple[RecordT, ...]:
    """Filter to *record_cls* and fail loudly on any foreign value.

    Adapters are trusted planners but their parsers are the least typed edge:
    silently dropping a non-record value would lose data without a trace.
    """
    normalized = tuple(record for record in records if isinstance(record, record_cls))
    if len(normalized) != len(records):
        kind = "alignment" if record_cls is AlignmentRecord else "distance"
        raise ParseError(
            f"{kind} adapter {backend!r} returned non-{record_cls.__name__} values",
            context={"backend": backend},
        )
    return cast(tuple[RecordT, ...], normalized)


def verify_refs_unchanged(refs: Sequence[InputRef], *, role: str) -> None:
    """Re-hash refs after a run and fail if an input changed underneath it."""
    if not refs:
        return
    current = input_refs(
        tuple(Path(ref.path) for ref in refs),
        kind=refs[0].kind,
        compute_records=False,
    )
    for before, after in zip(refs, current, strict=True):
        if before.path != after.path or before.size != after.size or before.sha256 != after.sha256:
            raise InputError(
                f"{role} input changed during the run: {before.path}",
                context={
                    "role": role,
                    "path": before.path,
                    "expected": before.sha256,
                    "actual": after.sha256,
                },
            )


def validate_ref_paths(
    refs: Sequence[InputRef],
    paths: Sequence[Path],
    *,
    role: str,
    allow_empty: bool = False,
) -> None:
    """Require precomputed refs to describe exactly the requested paths.

    ``target_refs`` are used as the concrete target list, so accepting a ref
    for a different file would silently redirect the run (and poison its index
    key/provenance). The check is a resolve comparison only; it never re-hashes.
    """
    if allow_empty and not refs:
        return
    if len(refs) != len(paths):
        raise ConfigError(
            f"{role}_refs has {len(refs)} ref(s), but {role} has {len(paths)} path(s)",
            context={"role": role, "refs": str(len(refs)), "paths": str(len(paths))},
        )
    for ref, path in zip(refs, paths, strict=True):
        try:
            validate_path_text(Path(ref.path))
            validate_path_text(Path(path))
            ref_path = Path(ref.path).resolve()
            requested = Path(path).resolve()
        except (InputError, OSError, RuntimeError, ValueError) as exc:
            raise ConfigError(
                f"{role}_refs contains an invalid path: {ref.path!r}",
                context={"role": role, "ref": ref.path},
            ) from exc
        if ref_path != requested:
            raise ConfigError(
                f"{role}_refs path {ref_path} does not match {role} path {requested}",
                context={"role": role, "ref": str(ref_path), "path": str(requested)},
            )


def resolve_adapter(
    *,
    backend: str | None,
    adapter: AlignmentAdapter | DistanceAdapter | None,
    request: AlignRequest | DistanceRequest,
    output_kind: OutputKind,
) -> AlignmentAdapter | DistanceAdapter:
    """Select an adapter explicitly, or require an unambiguous capability match."""
    if backend is not None and adapter is not None:
        raise ConfigError("pass either backend= or adapter=, not both")
    if adapter is not None:
        return adapter
    if backend is not None:
        return cast(AlignmentAdapter | DistanceAdapter, get_backend(backend))

    query_kind = request.query[0]
    from gseek.io import detect_input_kind

    kind = detect_input_kind(query_kind)
    paired = isinstance(request, AlignRequest) and request.paired
    candidates = find_backends(input=kind, output=output_kind, paired=paired)
    if not candidates:
        raise UnsupportedFeatureError(
            f"no registered backend supports input={kind.value}, "
            f"output={output_kind.value}, paired={paired}",
            context={"input": kind.value, "output": output_kind.value},
        )
    if len(candidates) > 1:
        names = ", ".join(spec.name for spec in candidates)
        raise ConfigError(
            f"multiple backends match ({names}); pass backend= explicitly",
            context={"candidates": names},
        )
    candidate = next(iter(candidates))
    return cast(AlignmentAdapter | DistanceAdapter, get_backend(candidate.name))
