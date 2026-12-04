"""BWA-MEM adapter: bwa index + bwa mem, SAM output."""

from __future__ import annotations

import re
from collections.abc import Iterable, Iterator, Mapping

from gseek.adapter import (
    AlignPlan,
    AlignRequest,
    BaseAdapter,
    IndexPlan,
    IndexRequest,
    ParseContext,
    PlanContext,
)
from gseek.adapters.base import (
    NumericParam,
    check_numeric_params,
    check_pattern_param,
    parse_sam_alignments,
)
from gseek.capabilities import BackendSpec, Capabilities, ToolRequirement
from gseek.errors import UnsupportedFeatureError
from gseek.execution import CommandPlan
from gseek.io import merge_fasta
from gseek.model import AlignmentRecord, IndexRef
from gseek.types import IndexScope, InputKind, JsonValue, OutputKind

_ALLOWED_INDEX_PARAMS = frozenset({"algorithm", "block_size", "threads", "timeout_s"})
_ALLOWED_ALIGN_PARAMS = frozenset(
    {
        "algorithm",
        "block_size",
        "threads",
        "timeout_s",
        "secondary",
        "mark_shorter",
        "soft_clip_supp",
        "all",
        "read_group",
        "min_score",
        "k",
        "w",
        "A",
        "B",
        "O",
        "E",
        "L",
        "c",
        "D",
        "W",
        "m",
        "S",
        "P",
        "x",
        "H",
        "j",
        "five",
        "quiet",
        "batch_bases",
        "verbosity",
    }
)
_FLAG_PARAMS = {
    "mark_shorter": "-M",
    "soft_clip_supp": "-Y",
    "all": "-a",
    "S": "-S",
    "P": "-P",
    "j": "-j",
    "five": "-5",
    "quiet": "-q",
}
_VALUE_PARAMS = {
    "min_score": "-T",
    "k": "-k",
    "w": "-w",
    "A": "-A",
    "B": "-B",
    "O": "-O",
    "E": "-E",
    "L": "-L",
    "c": "-c",
    "D": "-D",
    "W": "-W",
    "m": "-m",
    "x": "-x",
    "H": "-H",
    "batch_bases": "-K",
    "verbosity": "-v",
}
_INDEX_ALGORITHM_RE = re.compile(r"is|rb2|bwtsw")
_BLOCK_SIZE = {"block_size": NumericParam(integer=True, minimum=1, nullable=True)}
#: ``bwa index -b`` also takes a ``K``/``M``/``G`` unit suffix.
_BLOCK_SIZE_RE = re.compile(r"0*[1-9]\d*[KkMmGg]?")
_NUMERIC_PARAMS = {
    "min_score": NumericParam(integer=True, minimum=0, nullable=True),
    "k": NumericParam(integer=True, minimum=1, nullable=True),
    "w": NumericParam(integer=True, minimum=0, nullable=True),
    "A": NumericParam(integer=True, minimum=0, nullable=True),
    "B": NumericParam(integer=True, minimum=0, nullable=True),
    "c": NumericParam(integer=True, minimum=0, nullable=True),
    "D": NumericParam(minimum=0, nullable=True),
    "W": NumericParam(integer=True, minimum=0, nullable=True),
    "m": NumericParam(integer=True, minimum=0, nullable=True),
    "batch_bases": NumericParam(integer=True, minimum=1, nullable=True),
    "verbosity": NumericParam(integer=True, minimum=0, nullable=True),
}
#: ``-O``/``-E``/``-L`` take ``INT`` or ``INT,INT`` (deletion,insertion / 5',3').
_PAIR_PARAMS = ("O", "E", "L")
_PAIR_RE = re.compile(r"\d+(?:,\d+)?")
_PAIR_INT = NumericParam(integer=True, minimum=0)
_PRESET_RE = re.compile(r"pacbio|pbref|ont2d|intractg")
#: ``-H`` inserts a literal header line; without the ``@`` it reads a file.
_HEADER_RE = re.compile(r"@[^\x00-\x08\x0a-\x1f\x7f]+")


class BwaAdapter(BaseAdapter):
    """BWA-MEM alignment with target indexes and SAM streaming."""

    #: Executable and index layout; BWA-MEM2 (a drop-in with its own index
    #: format) overrides these instead of duplicating the planner.
    binary: str = "bwa"
    index_artifacts: tuple[str, ...] = (
        "targets.amb",
        "targets.ann",
        "targets.bwt",
        "targets.pac",
        "targets.sa",
    )

    spec = BackendSpec(
        name="bwa",
        family="bwa",
        summary="BWA-MEM alignment (SAM output)",
        capabilities=Capabilities(
            inputs=frozenset({InputKind.FASTA, InputKind.FASTQ}),
            outputs=frozenset({OutputKind.ALIGNMENT}),
            paired=True,
            index_scope=IndexScope.TARGET,
            streaming=True,
            threads=True,
        ),
        tools=(
            ToolRequirement(
                binary="bwa",
                role="aligner",
                version_args=(),
                version_pattern=r"Version:\s*(\d+\.\d+\.\d+(?:-r\d+)?)",
                min_version=(0, 7, 17),
                hint="install BWA (conda-forge/bioconda package `bwa`)",
            ),
        ),
    )

    # ------------------------------------------------------------------
    # Index
    # ------------------------------------------------------------------

    def index_params(self, params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
        return {
            key: params[key]
            for key in ("algorithm", "block_size")
            if key in params and params[key] is not None
        }

    def plan_index(self, request: IndexRequest, ctx: PlanContext) -> IndexPlan:
        _validate_index_params(request.params)
        index_dir = (ctx.index_dir or ctx.workspace).resolve()
        index_dir.mkdir(parents=True, exist_ok=True)
        merged = merge_fasta(request.target, index_dir / "targets.fasta")
        prefix = index_dir / "targets"
        argv: list[str] = [self.binary, "index"]
        if "algorithm" in request.params:
            argv.extend(["-a", str(request.params["algorithm"])])
        if "block_size" in request.params:
            argv.extend(["-b", str(request.params["block_size"])])
        argv.extend(["-p", str(prefix), str(merged)])
        return IndexPlan(
            commands=(CommandPlan(argv=tuple(argv), label="bwa index"),),
            entry="targets",
            artifacts=self.index_artifacts,
            params=self.index_params(request.params),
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
        algorithm = str(request.params.get("algorithm", "")).lower()
        if algorithm in {"aln", "bwasw", "mem"}:
            raise UnsupportedFeatureError(
                f"algorithm={algorithm!r} selects a bwa *index* construction "
                "method (bwa index -a); gseek only performs 'bwa mem' "
                "alignments",
                context={"algorithm": algorithm},
                hint="remove params['algorithm'] or pass an index algorithm like 'is'",
            )
        params = _validate_align_params(request.params)
        secondary = str(params.get("secondary", "no")).lower()
        if secondary not in {"no", "all"}:
            raise UnsupportedFeatureError(
                f"BWA secondary must be 'no' or 'all', got {secondary!r}",
                context={"secondary": secondary},
            )
        if index is None:
            raise UnsupportedFeatureError(
                "BWA requires a target index (index_policy='none' is not supported)",
                hint="use index='auto' or build the bwa index first",
            )

        index_dir = (ctx.index_dir or ctx.workspace).resolve()
        argv: list[str] = [
            self.binary,
            "mem",
            "-t",
            str(max(1, request.threads)),
        ]
        for key, flag in _FLAG_PARAMS.items():
            if params.get(key):
                argv.append(flag)
        if "read_group" in params:
            read_group = str(params["read_group"])
            if any(ord(char) < 32 or ord(char) == 127 for char in read_group):
                raise UnsupportedFeatureError(
                    "BWA read_group must not contain control characters",
                    context={"read_group": repr(read_group)},
                )
            argv.extend(["-R", read_group])
        for key, flag in _VALUE_PARAMS.items():
            if key in params and params[key] is not None:
                argv.extend([flag, str(params[key])])
        argv.append(str(index_dir / index.entry))
        argv.extend(str(path.resolve()) for path in request.query)
        return AlignPlan(
            commands=(
                CommandPlan(
                    argv=tuple(argv),
                    label="bwa mem",
                    timeout_s=request.timeout_s,
                ),
            ),
            stream=True,
        )

    # ------------------------------------------------------------------
    # Parsing
    # ------------------------------------------------------------------

    def parse_align(
        self,
        ctx: ParseContext,
        stream: Iterable[str] | None = None,
    ) -> Iterator[AlignmentRecord]:
        secondary_mode = str(ctx.request.params.get("secondary", "no")).lower()
        yield from parse_sam_alignments(ctx, stream, secondary_mode=secondary_mode)


def _validate_index_params(params: Mapping[str, JsonValue]) -> None:
    """``plan_index`` receives every parameter; reject only unknown keys.

    Align-only keys (``secondary``, ``read_group``, …) are legal here: the
    runner hands ``plan_index`` the whole mapping so adapters can derive index
    settings from it, and one request must behave the same whether this call
    builds the index (cold cache) or only ``plan_align`` runs (warm cache).
    """
    unknown = set(params) - (_ALLOWED_INDEX_PARAMS | _ALLOWED_ALIGN_PARAMS)
    if unknown:
        raise UnsupportedFeatureError(
            f"unsupported BWA parameters: {sorted(unknown)}",
            context={"params": ", ".join(sorted(unknown))},
        )
    _check_index_values(params)


def _check_index_values(params: Mapping[str, JsonValue]) -> None:
    if isinstance(params.get("block_size"), str):
        check_pattern_param(
            params,
            "block_size",
            _BLOCK_SIZE_RE,
            backend="BWA",
            expected="a positive integer with an optional K/M/G suffix",
        )
    else:
        check_numeric_params(params, _BLOCK_SIZE, backend="BWA")
    check_pattern_param(
        params,
        "algorithm",
        _INDEX_ALGORITHM_RE,
        backend="BWA",
        expected="an index algorithm ('is', 'rb2' or 'bwtsw')",
    )


def _validate_align_params(params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
    unknown = set(params) - _ALLOWED_ALIGN_PARAMS
    if unknown:
        raise UnsupportedFeatureError(
            f"unsupported BWA parameters: {sorted(unknown)}",
            context={"params": ", ".join(sorted(unknown))},
        )
    _check_index_values(params)
    for name in _FLAG_PARAMS:
        if name in params and not isinstance(params[name], bool):
            raise UnsupportedFeatureError(
                f"BWA {name} must be a boolean, got {params[name]!r}",
                context={"backend": "BWA", name: repr(params[name])},
            )
    check_numeric_params(params, _NUMERIC_PARAMS, backend="BWA")
    for name in _PAIR_PARAMS:
        if isinstance(params.get(name), int):
            check_numeric_params(params, {name: _PAIR_INT}, backend="BWA")
        else:
            check_pattern_param(params, name, _PAIR_RE, backend="BWA", expected="INT or 'INT,INT'")
    check_pattern_param(
        params, "x", _PRESET_RE, backend="BWA", expected="'pacbio', 'pbref', 'ont2d' or 'intractg'"
    )
    check_pattern_param(
        params, "H", _HEADER_RE, backend="BWA", expected="a SAM header line starting with '@'"
    )
    return {str(key): value for key, value in params.items()}


ADAPTER = BwaAdapter

__all__ = ["ADAPTER", "BwaAdapter"]
