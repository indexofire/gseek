"""DIAMOND adapter: protein search (blastp) and translated search (blastx).

DIAMOND is the BLAST-compatible protein searcher; its ``-f 6`` output is
BLAST's ``outfmt 6`` minus the title/sequence extras, so records normalize
exactly like the BLAST adapter (same columns, same strand rule ``sstart >
send``). The database is always protein (``diamond makedb``); ``blastx``
translates a DNA query on the fly and reports query coordinates in nucleotides
and target coordinates in amino acids, which gseek keeps as-is.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping
from pathlib import Path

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
    alignment_record_context,
    blast_strand,
    check_numeric_params,
    finite_float,
    result_lines,
)
from gseek.capabilities import BackendSpec, Capabilities, ToolRequirement
from gseek.errors import ParseError, UnsupportedFeatureError
from gseek.execution import CommandPlan
from gseek.io import merge_fasta
from gseek.model import AlignmentRecord, IndexRef
from gseek.types import IndexScope, InputKind, JsonValue, Molecule, OutputKind

#: Fixed 16-column layout: BLAST outfmt 6 with ``gaps`` (gap bases) so match
#: counts are exact rather than a lower bound derived from gap openings.
_OUTFMT_FIELDS = (
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
    "gaps",
)
#: DIAMOND takes ``-f 6`` followed by the column names as separate argv tokens
#: (the BLAST-style single "6 a b c" string and the comma form are rejected).
_OUTFMT_ARGV: tuple[str, ...] = ("6", *_OUTFMT_FIELDS)
_TASKS = frozenset({"blastp", "blastx"})
_SENSITIVITY_FLAGS = {
    "fast": "--fast",
    "mid-sensitive": "--mid-sensitive",
    "sensitive": "--sensitive",
    "more-sensitive": "--more-sensitive",
    "very-sensitive": "--very-sensitive",
    "ultra-sensitive": "--ultra-sensitive",
}
_ALLOWED_PARAMS = frozenset(
    {
        "task",
        "evalue",
        "max_targets",
        "min_identity",
        "query_cover",
        "sensitivity",
        "db",
        "threads",
        "timeout_s",
    }
)
_NUMERIC_PARAMS = {
    "evalue": NumericParam(minimum=0, exclusive_minimum=True),
    "max_targets": NumericParam(integer=True, minimum=0),  # 0 = report all targets
    "min_identity": NumericParam(minimum=0, maximum=100, nullable=True),
    "query_cover": NumericParam(minimum=0, maximum=100, nullable=True),
}
_INDEX_ARTIFACTS = ("targets.dmnd",)
_DEFAULT_EVALUE = 1e-5
_DEFAULT_MAX_TARGETS = 500


class DiamondAdapter(BaseAdapter):
    """``diamond blastp`` / ``blastx`` against a reusable protein database."""

    spec = BackendSpec(
        name="diamond",
        family="diamond",
        summary="DIAMOND protein search (BLAST-compatible, much faster than blastp/blastx)",
        capabilities=Capabilities(
            inputs=frozenset({InputKind.FASTA}),
            outputs=frozenset({OutputKind.ALIGNMENT}),
            molecule=frozenset({Molecule.DNA, Molecule.PROTEIN}),
            paired=False,
            index_scope=IndexScope.TARGET,
            streaming=False,
            threads=True,
        ),
        tools=(
            ToolRequirement(
                binary="diamond",
                role="aligner",
                version_args=("version",),
                version_pattern=r"diamond version (\d+)\.(\d+)\.(\d+)",
                min_version=(2, 1, 0),
                hint="install DIAMOND (conda-forge/bioconda package `diamond`)",
            ),
        ),
    )

    # ------------------------------------------------------------------
    # Index
    # ------------------------------------------------------------------

    def index_params(self, params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
        # makedb has no semantic knobs in gseek's scope; the key is the content.
        del params
        return {}

    def plan_index(self, request: IndexRequest, ctx: PlanContext) -> IndexPlan:
        if _external_db(request.params) is not None:
            raise UnsupportedFeatureError(
                "params['db'] selects a consumer-owned DIAMOND database;"
                " pass index='none' instead of building a gseek index",
                context={"db": str(request.params["db"])},
            )
        index_dir = (ctx.index_dir or ctx.workspace).resolve()
        index_dir.mkdir(parents=True, exist_ok=True)
        merged = merge_fasta(request.target, index_dir / "targets.fasta", on_duplicate="allow")
        prefix = index_dir / "targets"
        command = CommandPlan(
            argv=("diamond", "makedb", "--in", str(merged), "-d", str(prefix)),
            label="diamond makedb",
            timeout_s=None,
        )
        return IndexPlan(
            commands=(command,),
            entry="targets",
            artifacts=_INDEX_ARTIFACTS,
            params={},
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
        external = _external_db(params)
        commands: list[CommandPlan] = []
        if external is not None:
            database = external
        elif index is not None:
            index_dir = (ctx.index_dir or ctx.workspace).resolve()
            database = index_dir / index.entry
        else:
            prefix = ctx.path("targets")
            merged = merge_fasta(request.target, ctx.path("targets.fasta"), on_duplicate="allow")
            commands.append(
                CommandPlan(
                    argv=("diamond", "makedb", "--in", str(merged), "-d", str(prefix)),
                    label="diamond makedb",
                    timeout_s=request.timeout_s,
                )
            )
            database = prefix

        output = ctx.path("diamond.tsv")
        argv = [
            "diamond",
            task,
            "-q",
            str(request.query[0].resolve()),
            "-d",
            str(database),
            "-o",
            str(output),
            "-f",
            *_OUTFMT_ARGV,
            "-e",
            str(params.get("evalue", _DEFAULT_EVALUE)),
            "--max-target-seqs",
            str(params.get("max_targets", _DEFAULT_MAX_TARGETS)),
            "-p",
            str(max(1, request.threads)),
        ]
        if "min_identity" in params and params["min_identity"] is not None:
            argv.extend(["--id", str(params["min_identity"])])
        if "query_cover" in params and params["query_cover"] is not None:
            argv.extend(["--query-cover", str(params["query_cover"])])
        sensitivity = params.get("sensitivity")
        if sensitivity is not None:
            argv.append(_SENSITIVITY_FLAGS[str(sensitivity)])
        commands.append(
            CommandPlan(argv=tuple(argv), label=f"diamond {task}", timeout_s=request.timeout_s)
        )
        return AlignPlan(commands=tuple(commands), stream=False, result_files=(output,))

    def parse_align(
        self,
        ctx: ParseContext,
        stream: Iterable[str] | None = None,
    ) -> Iterator[AlignmentRecord]:
        if not isinstance(ctx.request, AlignRequest):  # pragma: no cover - contract
            raise ParseError("alignment parser received a non-alignment request")
        if stream is not None:
            raise UnsupportedFeatureError(
                "DIAMOND parses its result file; streaming input is not supported",
                context={"backend": "diamond"},
            )
        target_filter = ctx.request.target_filter
        task = _task_from(ctx.request.params)
        path = str(ctx.plan.result_files[0]) if ctx.plan.result_files else None
        for line_number, line in enumerate(result_lines(ctx, None), start=1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            fields = line.split("\t")
            if len(fields) < len(_OUTFMT_FIELDS):
                raise ParseError(
                    f"expected {len(_OUTFMT_FIELDS)} DIAMOND fields, got {len(fields)}",
                    path=path,
                    line_number=line_number,
                    raw_line=line,
                )
            try:
                pident = finite_float(fields[2])
                length = int(fields[3])
                mismatch = int(fields[4])
                gapopen = int(fields[5])
                qstart = int(fields[6])
                qend = int(fields[7])
                sstart = int(fields[8])
                send = int(fields[9])
                evalue = finite_float(fields[10])
                bitscore = finite_float(fields[11])
                qlen = int(fields[12])
                slen = int(fields[13])
                gaps = int(fields[14])
            except (TypeError, ValueError) as exc:
                raise ParseError(
                    f"invalid DIAMOND numeric field: {exc}",
                    path=path,
                    line_number=line_number,
                    raw_line=line,
                ) from exc
            sseqid = fields[1]
            if target_filter is not None and sseqid not in target_filter:
                continue
            strand = blast_strand(task, qstart=qstart, qend=qend, sstart=sstart, send=send)
            with alignment_record_context(path=path, line_number=line_number, raw_line=line):
                yield AlignmentRecord(
                    query_id=fields[0],
                    target_id=sseqid,
                    query_length=qlen,
                    target_length=slen,
                    query_start=min(qstart, qend) - 1,
                    query_end=max(qstart, qend),
                    target_start=min(sstart, send) - 1,
                    target_end=max(sstart, send),
                    strand=strand,
                    identity=pident,
                    aligned_length=length,
                    matches=max(0, length - mismatch - gaps),
                    mismatches=mismatch,
                    gap_count=gaps,
                    gap_openings=gapopen,
                    evalue=evalue,
                    bit_score=bitscore,
                    tags={"identity_method": "diamond_pident"},
                )


ADAPTER = DiamondAdapter

__all__ = ["ADAPTER", "DiamondAdapter"]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _validated_params(params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
    unknown = set(params) - _ALLOWED_PARAMS
    if unknown:
        raise UnsupportedFeatureError(
            f"unsupported DIAMOND parameters: {sorted(unknown)}",
            context={"params": ", ".join(sorted(unknown))},
        )
    _task_from(params)
    check_numeric_params(params, _NUMERIC_PARAMS, backend="DIAMOND")
    sensitivity = params.get("sensitivity")
    if sensitivity is not None and str(sensitivity) not in _SENSITIVITY_FLAGS:
        raise UnsupportedFeatureError(
            f"unknown DIAMOND sensitivity {sensitivity!r}; expected one of {sorted(_SENSITIVITY_FLAGS)}",
            context={"sensitivity": str(sensitivity)},
        )
    return {str(key): value for key, value in params.items()}


def _task_from(params: Mapping[str, JsonValue]) -> str:
    task = str(params.get("task", "blastp")).lower()
    if task not in _TASKS:
        raise UnsupportedFeatureError(
            f"unsupported DIAMOND task {task!r}; expected one of {sorted(_TASKS)}",
            context={"task": task},
        )
    return task


def _external_db(params: Mapping[str, JsonValue]) -> Path | None:
    """Resolve a caller-owned ``.dmnd`` database (``params['db']``)."""
    raw = params.get("db")
    if raw is None:
        return None
    if not isinstance(raw, (str, Path)):
        raise UnsupportedFeatureError(
            f"db must be a path, got {type(raw).__name__}",
            context={"db": repr(raw)},
        )
    path = Path(raw).resolve()
    if path.suffix != ".dmnd" or not path.is_file():
        raise UnsupportedFeatureError(
            f"DIAMOND database not found at {path} (expected an existing .dmnd file)",
            context={"db": str(path)},
        )
    return path
