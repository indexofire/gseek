"""Bowtie2 adapter: ``bowtie2-build`` + ``bowtie2`` (SAM), sharing gseek's SAM parser.

Bowtie 2 is the classic BWA-MEM counterpart for short reads, with two things
BWA lacks: paired-end ``-1/-2`` as a first-class input, and sensitivity presets
that switch between end-to-end and local alignment (the ``*-local`` presets
imply ``--local``). Its SAM differs from BWA only in the optional tags
(``XM``/``XO``/``XG`` edit accounting, ``YS`` mate score, ``YT`` read type) and
in its score scale — ``AS:i:0`` is a *perfect* end-to-end match because Bowtie
2 scores are non-positive — so records normalize through the same
``NM``-based identity as BWA and carry the extra tags through.
"""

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
from gseek.adapters.base import SAM_CARRIED_TAGS, check_pattern_param, parse_sam_alignments
from gseek.capabilities import BackendSpec, Capabilities, ToolRequirement
from gseek.errors import UnsupportedFeatureError
from gseek.execution import CommandPlan
from gseek.io import merge_fasta
from gseek.model import AlignmentRecord, IndexRef
from gseek.types import IndexScope, InputKind, JsonValue, OutputKind

#: ``bowtie2-build`` writes six files per prefix (``.bt2l`` only with --large-index,
#: which gseek does not request).
_INDEX_ARTIFACTS = (
    "targets.1.bt2",
    "targets.2.bt2",
    "targets.3.bt2",
    "targets.4.bt2",
    "targets.rev.1.bt2",
    "targets.rev.2.bt2",
)
#: Sensitivity presets; the ``-local`` ones switch Bowtie 2 to local alignment.
_PRESETS = (
    "very-fast",
    "fast",
    "sensitive",
    "very-sensitive",
    "very-fast-local",
    "fast-local",
    "sensitive-local",
    "very-sensitive-local",
)
_ALLOWED_PARAMS = frozenset(
    {"preset", "secondary", "max_hits", "score_min", "threads", "timeout_s"}
)
#: Bowtie 2 only emits secondary alignments under ``-k``; this is the default
#: report cap when the caller asks for ``secondary="all"``.
_DEFAULT_MAX_HITS = 5
#: ``--score-min`` is a function ``F,B[,A[,min[,max]]]``; Bowtie 2 reads only the
#: first letter of F (constant/linear/sqrt/log) and parses the terms as doubles.
_NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
_SCORE_MIN_RE = re.compile(rf"[CLSG][A-Za-z]*(?:,{_NUMBER}){{1,4}}")
_CARRIED_TAGS: tuple[str, ...] = (*SAM_CARRIED_TAGS, "XM", "XO", "XG", "YS", "YT")
_VERSION_HINT = "install Bowtie 2 (conda-forge/bioconda package `bowtie2`)"
#: Both binaries print "<binary>[-s|-v<bits>] version X.Y.Z" on the first line
#: of ``--version`` ("Bowtie 2 version" is only the --help banner).
_VERSION_PATTERN = r"version (\d+)\.(\d+)\.(\d+)"


class Bowtie2Adapter(BaseAdapter):
    """``bowtie2 -x`` against a reusable ``bowtie2-build`` index."""

    spec = BackendSpec(
        name="bowtie2",
        family="bowtie2",
        summary="Bowtie 2 short-read alignment (end-to-end or local, paired-end native)",
        capabilities=Capabilities(
            inputs=frozenset({InputKind.FASTA, InputKind.FASTQ}),
            outputs=frozenset({OutputKind.ALIGNMENT}),
            paired=True,
            index_scope=IndexScope.TARGET,
            streaming=False,
            threads=True,
            presets=_PRESETS,
        ),
        tools=(
            ToolRequirement(
                binary="bowtie2",
                role="aligner",
                version_args=("--version",),
                version_pattern=_VERSION_PATTERN,
                min_version=(2, 3, 0),
                hint=_VERSION_HINT,
            ),
            ToolRequirement(
                binary="bowtie2-build",
                role="indexer",
                version_args=("--version",),
                version_pattern=_VERSION_PATTERN,
                min_version=(2, 3, 0),
                hint=_VERSION_HINT,
            ),
        ),
        aliases=("bt2", "bowtie"),
    )

    # ------------------------------------------------------------------
    # Index
    # ------------------------------------------------------------------

    def index_params(self, params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
        # bowtie2-build has no semantic knobs in gseek's scope; content is the key.
        del params
        return {}

    def plan_index(self, request: IndexRequest, ctx: PlanContext) -> IndexPlan:
        index_dir = (ctx.index_dir or ctx.workspace).resolve()
        index_dir.mkdir(parents=True, exist_ok=True)
        merged = merge_fasta(request.target, index_dir / "targets.fasta", on_duplicate="error")
        prefix = index_dir / "targets"
        command = CommandPlan(
            argv=("bowtie2-build", "--quiet", str(merged), str(prefix)),
            label="bowtie2-build",
            timeout_s=None,
        )
        return IndexPlan(
            commands=(command,), entry="targets", artifacts=_INDEX_ARTIFACTS, params={}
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
        commands: list[CommandPlan] = []
        if index is not None:
            prefix = (ctx.index_dir or ctx.workspace).resolve() / index.entry
        else:
            prefix = ctx.path("targets")
            merged = merge_fasta(request.target, ctx.path("targets.fasta"), on_duplicate="error")
            commands.append(
                CommandPlan(
                    argv=("bowtie2-build", "--quiet", str(merged), str(prefix)),
                    label="bowtie2-build",
                    timeout_s=request.timeout_s,
                )
            )
        output = ctx.path("bowtie2.sam")
        argv = ["bowtie2", "-p", str(max(1, request.threads)), "-x", str(prefix)]
        if request.paired:
            argv.extend(
                ["-1", str(request.query[0].resolve()), "-2", str(request.query[1].resolve())]
            )
        else:
            argv.extend(["-U", str(request.query[0].resolve())])
        if "preset" in params:
            argv.append(f"--{params['preset']}")
        if params.get("secondary") == "all":
            argv.extend(["-k", str(params.get("max_hits", _DEFAULT_MAX_HITS))])
        if "score_min" in params:
            argv.extend(["--score-min", str(params["score_min"])])
        # Unmapped reads never become records; keep them out of the SAM.
        argv.extend(["--no-unal", "-S", str(output)])
        commands.append(CommandPlan(argv=tuple(argv), label="bowtie2", timeout_s=request.timeout_s))
        return AlignPlan(commands=tuple(commands), stream=False, result_files=(output,))

    def parse_align(
        self,
        ctx: ParseContext,
        stream: Iterable[str] | None = None,
    ) -> Iterator[AlignmentRecord]:
        secondary_mode = str(ctx.request.params.get("secondary", "no")).lower()
        yield from parse_sam_alignments(
            ctx, stream, secondary_mode=secondary_mode, carried_tags=_CARRIED_TAGS
        )


ADAPTER = Bowtie2Adapter

__all__ = ["ADAPTER", "Bowtie2Adapter"]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _validated_params(params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
    unknown = set(params) - _ALLOWED_PARAMS
    if unknown:
        raise UnsupportedFeatureError(
            f"unsupported bowtie2 parameters: {sorted(unknown)}",
            context={"params": ", ".join(sorted(unknown))},
        )
    preset = params.get("preset")
    if preset is not None and str(preset).lower() not in _PRESETS:
        raise UnsupportedFeatureError(
            f"unknown bowtie2 preset {preset!r}; expected one of {list(_PRESETS)}",
            context={"preset": str(preset)},
        )
    secondary = params.get("secondary")
    if secondary is not None and str(secondary).lower() not in ("no", "all"):
        raise UnsupportedFeatureError(
            f"bowtie2 secondary must be 'no' or 'all', got {secondary!r}",
            context={"secondary": str(secondary)},
        )
    max_hits = params.get("max_hits")
    if max_hits is not None and (
        isinstance(max_hits, bool) or not isinstance(max_hits, int) or max_hits < 1
    ):
        raise UnsupportedFeatureError(
            f"max_hits must be a positive integer, got {max_hits!r}",
            context={"max_hits": str(max_hits)},
        )
    check_pattern_param(
        params,
        "score_min",
        _SCORE_MIN_RE,
        backend="bowtie2",
        expected="a function 'F,B[,A]' with F in C/L/S/G (e.g. 'L,0,-0.6')",
    )
    # Optional keys are nullable here; a present-but-null key would bypass the
    # defaults below and emit "None" as an argv value.
    return {str(key): value for key, value in params.items() if value is not None}
