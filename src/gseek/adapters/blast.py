"""NCBI BLAST+ adapter for nucleotide and protein search tasks."""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping
from pathlib import Path

from gseek.adapter import (
    _LAZY_ERROR,
    AlignPlan,
    AlignRequest,
    BaseAdapter,
    DistanceRequest,
    IndexPlan,
    IndexRequest,
    ParseContext,
    PlanContext,
)
from gseek.capabilities import ToolchainProbe
from gseek.errors import (
    ConfigError,
    ToolNotFoundError,
    ToolVersionError,
    UnsupportedFeatureError,
)
from gseek.execution import CommandPlan, ToolResolver, version_at_least
from gseek.io import merge_fasta
from gseek.model import AlignmentRecord, IndexRef
from gseek.types import JsonValue

from .blast_params import (
    _DEFAULT_EVALUE,
    _DEFAULT_MAX_TARGETS,
    _INDEX_ARTIFACTS,
    _PROTEIN_TASKS,
    _TASK_TO_BINARY,
    _TASK_TO_DBTYPE,
    _dbtype_for,
    _external_db,
    _outfmt,
    _task_from,
    _validated_params,
)
from .blast_parse import parse_align
from .blast_spec import SPEC


class BlastAdapter(BaseAdapter):
    """blastn against a reusable makeblastdb nucleotide index."""

    spec = SPEC

    # ------------------------------------------------------------------
    # Index
    # ------------------------------------------------------------------

    def index_params(self, params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
        return {"dbtype": _dbtype_for(params)}

    def validate_tools(
        self,
        request: AlignRequest | DistanceRequest,
        probe: ToolchainProbe,
        resolver: ToolResolver | None = None,
    ) -> Mapping[str, Path] | None:
        """Gate the task binary: optional spec tools bypass the strict probe.

        Under lazy probing the task binary may be a placeholder entry; it is
        resolved on demand through *resolver* (one ``--version`` subprocess,
        only for the binary this request actually runs) and its path is
        returned as an executor binding.
        """
        assert isinstance(request, AlignRequest)
        task = _task_from(_validated_params(request.params))
        binary = _TASK_TO_BINARY[task]
        tool = next((entry for entry in probe.tools if entry.name == binary), None)
        bindings: Mapping[str, Path] | None = None
        if tool is not None and tool.error == _LAZY_ERROR:
            if resolver is None:  # pragma: no cover - runner always passes one
                raise ConfigError(
                    "lazy tool gating requires a resolver",
                    context={"backend": "blast", "binary": binary},
                )
            requirement = next((item for item in self.spec.tools if item.binary == binary), None)
            if requirement is None:  # pragma: no cover - spec declares all tasks
                raise ConfigError(
                    f"no tool requirement declared for {binary!r}",
                    context={"backend": "blast", "binary": binary},
                )
            tool = resolver.probe(requirement, strict=False)
            bindings = {binary: tool.path} if tool.path is not None else None
        if tool is None or tool.path is None:
            raise ToolNotFoundError(
                f"BLAST task {task!r} requires the {binary!r} binary",
                hint="install BLAST+ (conda-forge/bioconda package `blast`)",
                context={"backend": "blast", "task": task, "binary": binary},
            )
        if not tool.ok:
            raise ToolVersionError(
                f"BLAST task {task!r} requires a working {binary!r}: {tool.error}",
                hint="install BLAST+ (conda-forge/bioconda package `blast`)",
                context={"backend": "blast", "task": task, "binary": binary},
            )
        minimum = (2, 11, 0) if task.endswith("-fast") else (2, 2, 30)
        if not version_at_least(tool.version, minimum):
            raise ToolVersionError(
                f"BLAST task {task!r} needs {binary} >= {'.'.join(map(str, minimum))}, "
                f"found {tool.version or 'unknown'}",
                hint="upgrade BLAST+ to 2.11+ for -fast tasks",
                context={"backend": "blast", "task": task, "binary": binary},
            )
        return bindings

    def plan_index(self, request: IndexRequest, ctx: PlanContext) -> IndexPlan:
        params = _validated_params(request.params)
        if _external_db(params) is not None:
            raise UnsupportedFeatureError(
                "params['db'] selects a consumer-owned BLAST database;"
                " pass index='none' instead of building a gseek index",
                context={"db": str(params["db"])},
            )
        dbtype = _dbtype_for(params)
        index_dir = (ctx.index_dir or ctx.workspace).resolve()
        index_dir.mkdir(parents=True, exist_ok=True)
        merged = merge_fasta(request.target, index_dir / "targets.fasta", on_duplicate="allow")
        prefix = index_dir / "targets"
        command = CommandPlan(
            argv=(
                "makeblastdb",
                "-in",
                str(merged),
                "-dbtype",
                dbtype,
                "-out",
                str(prefix),
                "-title",
                "gseek_targets",
            ),
            label="makeblastdb",
            timeout_s=None,
        )
        return IndexPlan(
            commands=(command,),
            entry="targets",
            artifacts=_INDEX_ARTIFACTS[dbtype],
            params={"dbtype": dbtype},
        )

    # ------------------------------------------------------------------
    # Alignment
    # ------------------------------------------------------------------

    def plan_align(
        self,
        request: AlignRequest,
        index: IndexRef | None,
        ctx: PlanContext,
    ) -> AlignPlan:
        self.check_align_request(request)
        params = _validated_params(request.params)
        task = _task_from(params)
        binary = _TASK_TO_BINARY[task]
        expected_dbtype = _TASK_TO_DBTYPE[task]
        external_db = _external_db(params)
        if external_db is not None and index is not None:
            raise UnsupportedFeatureError(
                "params['db'] and a gseek index are mutually exclusive"
                " (pass index='none' when using a consumer-owned BLAST database)",
                context={"db": str(external_db)},
            )
        if external_db is not None:
            subject_args = ("-db", str(external_db))
        elif index is not None:
            index_dbtype = str(index.params.get("dbtype", expected_dbtype)).lower()
            if index_dbtype != expected_dbtype:
                raise UnsupportedFeatureError(
                    f"BLAST task {task!r} needs a {expected_dbtype} index, got {index_dbtype}",
                    context={"task": task, "dbtype": index_dbtype},
                )
            index_dir = (ctx.index_dir or ctx.workspace).resolve()
            db_path = index_dir / index.entry
            subject_args = ("-db", str(db_path))
        else:
            merged = merge_fasta(request.target, ctx.path("targets.fasta"), on_duplicate="allow")
            subject_args = ("-subject", str(merged.resolve()))

        argv: list[str] = [
            binary,
            "-query",
            str(request.query[0].resolve()),
            *subject_args,
            "-outfmt",
            _outfmt(bool(params.get("sseq"))),
            "-evalue",
            str(params.get("evalue", _DEFAULT_EVALUE)),
            "-max_target_seqs",
            str(params.get("max_targets", params.get("max_target_seqs", _DEFAULT_MAX_TARGETS))),
            "-num_threads",
            str(max(1, request.threads)),
        ]

        # Pass -task explicitly where supported: blastn defaults to megablast,
        # so omitting it makes task="blastn" and task="megablast"
        # indistinguishable. tblastx has no -task option.
        if task != "tblastx":
            argv.extend(["-task", task])

        if task in _PROTEIN_TASKS:
            seg = params.get("seg", False)
            if seg is None:  # explicit null means "use the default"
                seg = False
            if isinstance(seg, bool):
                if not seg:
                    argv.extend(["-seg", "no"])
            else:
                argv.extend(["-seg", str(seg)])
        else:
            dust = params.get("dust", False)
            if dust is None:  # explicit null means "use the default"
                dust = False
            if isinstance(dust, bool):
                if not dust:
                    argv.extend(["-dust", "no"])
            else:
                argv.extend(["-dust", str(dust)])

        min_identity_raw = params.get("min_identity", params.get("perc_identity", 0))
        try:
            min_identity = float(str(min_identity_raw))
        except (TypeError, ValueError) as exc:
            raise UnsupportedFeatureError(
                f"min_identity must be numeric, got {min_identity_raw!r}",
                context={"min_identity": str(min_identity_raw)},
            ) from exc
        if min_identity > 0:
            if task in _PROTEIN_TASKS:
                raise UnsupportedFeatureError(
                    f"min_identity is only supported for nucleotide BLAST tasks, not {task!r}",
                    context={"task": task, "min_identity": str(min_identity_raw)},
                )
            argv.extend(["-perc_identity", str(min_identity_raw)])
        for key, flag in (
            ("culling_limit", "-culling_limit"),
            ("max_hsps", "-max_hsps"),
            ("qcov_hsp_perc", "-qcov_hsp_perc"),
            ("strand", "-strand"),
            ("word_size", "-word_size"),
        ):
            if key in params and params[key] is not None:
                argv.extend([flag, str(params[key])])

        return AlignPlan(
            commands=(
                CommandPlan(
                    argv=tuple(argv),
                    label=f"{binary} align",
                    timeout_s=request.timeout_s,
                ),
            ),
            stream=True,
        )

    def parse_align(
        self,
        ctx: ParseContext,
        stream: Iterable[str] | None = None,
    ) -> Iterator[AlignmentRecord]:
        return parse_align(ctx, stream)


ADAPTER = BlastAdapter

__all__ = ["ADAPTER", "BlastAdapter"]
