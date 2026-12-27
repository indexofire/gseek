"""Streaming alignment runner orchestration."""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path

from gseek.adapter import (
    AlignmentAdapter,
    AlignRequest,
    ParseContext,
    PlanContext,
)
from gseek.errors import (
    ConfigError,
    ParseError,
    UnsupportedFeatureError,
)
from gseek.execution import (
    Executor,
    ToolResolver,
)
from gseek.index import IndexStore
from gseek.io import expand_fasta_paths
from gseek.model import (
    AlignmentRecord,
    InputRef,
)
from gseek.types import OutputKind

from .common import (
    _bind_request_tools,
    _open_workspace,
    _probe_and_bind,
    _with_resolved_targets,
    resolve_adapter,
    validate_ref_paths,
    verify_refs_unchanged,
)
from .data import (
    _default_resolver,
    _index_will_run,
    _prepare_queries,
    _prepare_targets,
)
from .indexing import _ensure_index, _run_commands


def iter_alignment(
    request: AlignRequest,
    *,
    backend: str | None = None,
    adapter: AlignmentAdapter | None = None,
    resolver: ToolResolver | None = None,
    executor: Executor | None = None,
    store: IndexStore | None = None,
    query_refs: tuple[InputRef, ...] | None = None,
    target_refs: tuple[InputRef, ...] | None = None,
    prepare_refs: bool = False,
    verify_inputs: bool = False,
) -> Iterator[AlignmentRecord]:
    """Yield normalized alignment records as they are parsed.

    This is the low-memory sibling of :func:`run_alignment`: no
    ``AlignmentResult``, stats, or manifest is built, and records are
    validated one at a time. The workspace and any streamed child are closed
    when the iterator is exhausted or closed early. Callers that need
    provenance should use :func:`run_alignment` instead.

    ``prepare_refs=False`` (the default) avoids hashing the query entirely and
    hashes the target only when a content-addressed index needs its key. An
    adapter that consumes ``PlanContext.query_refs``/``target_refs`` should
    opt in with ``prepare_refs=True`` or pass explicit refs.
    """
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

    if query_refs:
        validate_ref_paths(query_refs, request.query, role="query", allow_empty=True)
    if target_refs:
        validate_ref_paths(target_refs, request.target, role="target", allow_empty=True)
    if query_refs is None:
        query_refs = (
            _prepare_queries(request, compute_records=False)
            if prepare_refs or verify_inputs
            else ()
        )
    if target_refs is None:
        if prepare_refs or verify_inputs or _index_will_run(spec, request, store):
            target_files, target_refs = _prepare_targets(request, compute_records=False)
        else:
            target_files = expand_fasta_paths(request.target)
            target_refs = ()
    else:
        target_files = tuple(Path(ref.path) for ref in target_refs)
    effective_request = _with_resolved_targets(request, target_files)
    executor = _bind_request_tools(align_adapter, effective_request, probe, resolver, executor)

    index, _index_commands, lease = _ensure_index(
        adapter=align_adapter,
        request=effective_request,
        target_refs=target_refs,
        tools=tools,
        executor=executor,
        store=store,
        policy=request.index_policy,
    )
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

        def checked(records: Iterator[object]) -> Iterator[AlignmentRecord]:
            for record in records:
                if not isinstance(record, AlignmentRecord):
                    raise ParseError(
                        f"alignment adapter {spec.name!r} returned a non-AlignmentRecord value",
                        context={"backend": spec.name},
                    )
                yield record

        if plan.stream:
            if not plan.commands:
                raise ConfigError("streaming alignment plan has no commands")
            _run_commands(plan.commands[:-1], executor, phase="align")
            last = plan.commands[-1]
            with executor.stream(last) as process:
                yield from checked(align_adapter.parse_align(parse_ctx, process.iter_lines()))
                process.wait()
        else:
            _run_commands(plan.commands, executor, phase="align")
            yield from checked(align_adapter.parse_align(parse_ctx))
        if verify_inputs:
            if not query_refs or not target_refs:
                raise ConfigError(
                    "iter_align(verify_inputs=True) requires prepared query and target refs",
                    context={"backend": spec.name},
                )
            verify_refs_unchanged(query_refs, role="query")
            verify_refs_unchanged(target_refs, role="target")
    finally:
        if lease is not None:
            lease.close()
        workspace.cleanup()
