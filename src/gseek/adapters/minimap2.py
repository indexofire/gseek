"""minimap2 adapter (PAF output, FASTA/FASTQ, optional paired reads)."""

from __future__ import annotations

import math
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
    SAM_CARRIED_TAGS,
    NumericParam,
    alignment_record_context,
    check_numeric_params,
    float_or_none,
    iter_data_lines,
    parse_cigar,
    parse_sam_alignments,
    result_lines,
)
from gseek.capabilities import BackendSpec, Capabilities, ToolRequirement
from gseek.errors import ParseError, UnsupportedFeatureError
from gseek.execution import CommandPlan
from gseek.io import merge_fasta
from gseek.model import AlignmentRecord, IndexRef
from gseek.types import IndexScope, InputKind, JsonValue, OutputKind, Strand

_PRESETS = ("sr", "map-ont", "map-hifi", "asm5", "asm10", "asm20")
_TAG_WHITELIST = frozenset({"tp", "NM", "AS", "ms", "cg", "cs", "de", "rl"})
#: ``-H`` is a bare switch (homopolymer-compressed k-mers), not a value option:
#: emitting ``-H <value>`` makes minimap2 open the value as an input file.
_INDEX_FLAGS = {"k": "-k", "w": "-w", "I": "-I"}
_ALIGN_FLAGS = {
    "k": "-k",
    "w": "-w",
    "f": "-f",
    "g": "-g",
    "G": "-G",
    "A": "-A",
    "B": "-B",
    "O": "-O",
    "E": "-E",
    "z": "-z",
    "s": "-s",
    "N": "-N",
    "p": "-p",
    "m": "-m",
    "n": "-n",
    "r": "-r",
    "e": "-e",
    "U": "-U",
    "K": "-K",
    "I": "-I",
}
_ALLOWED_PARAMS = frozenset(
    {
        "preset",
        "secondary",
        "output_format",
        "cigar",
        "cs",
        "md",
        "eqx",
        "H",
        "threads",
        *_ALIGN_FLAGS,
    }
)
_OUTPUT_FORMATS = frozenset({"paf", "sam"})
_BOOLEAN_PARAMS = frozenset({"cigar", "md", "eqx", "H"})
_CS_MODES = frozenset({"short", "long"})
_INTEGER_PARAMS = {
    "k": NumericParam(integer=True, minimum=1, maximum=28),
    "w": NumericParam(integer=True, minimum=1),
    "A": NumericParam(integer=True, minimum=0),
    "B": NumericParam(integer=True, minimum=0),
    "s": NumericParam(integer=True, minimum=0),
    "N": NumericParam(integer=True, minimum=0),
    "n": NumericParam(integer=True, minimum=1),
    "m": NumericParam(integer=True, minimum=0),
}
_FLOAT_PARAMS = {
    "f": NumericParam(minimum=0, maximum=1),
    "p": NumericParam(minimum=0, maximum=1),
}
#: Options that take an integer with an optional k/M/G suffix. ``e`` is a
#: legacy passthrough; validating it as a size still keeps option-like strings
#: off the command line.
_SIZE_PARAMS = frozenset({"g", "G", "I", "K", "e"})
#: Options that take one or two comma-separated numbers (also suffixed).
_PAIR_PARAMS = frozenset({"O", "E", "z", "r", "U"})
_SIZE_TOKEN = r"\d+(?:\.\d+)?[kKmMgG]?"
_SIZE_PATTERN = re.compile(_SIZE_TOKEN)
_PAIR_PATTERN = re.compile(rf"{_SIZE_TOKEN}(?:,{_SIZE_TOKEN})?")
#: minimap2's SAM carries the PAF columns as tags; keep the ones consumers
#: use for record provenance beyond the shared NM/AS/MD set.
_SAM_CARRIED_TAGS: tuple[str, ...] = (*SAM_CARRIED_TAGS, "tp", "ms", "cm", "de", "rl")


class Minimap2Adapter(BaseAdapter):
    """minimap2 alignment with explicit presets (PAF by default, SAM on request)."""

    spec = BackendSpec(
        name="minimap2",
        family="minimap2",
        summary="minimap2 alignment, PAF or SAM output (short/long reads and assemblies)",
        capabilities=Capabilities(
            inputs=frozenset({InputKind.FASTA, InputKind.FASTQ}),
            outputs=frozenset({OutputKind.ALIGNMENT}),
            paired=True,
            index_scope=IndexScope.TARGET,
            streaming=True,
            threads=True,
            presets=_PRESETS,
        ),
        tools=(
            ToolRequirement(
                binary="minimap2",
                role="aligner",
                version_args=("--version",),
                version_pattern=r"(\d+\.\d+(?:-r\d+)?)",
                min_version=(2, 24),
                hint="install minimap2 (conda-forge/bioconda package `minimap2`)",
            ),
        ),
        aliases=("mm2",),
    )

    # ------------------------------------------------------------------
    # Index
    # ------------------------------------------------------------------

    def index_params(self, params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
        preset = _require_preset(params)
        result: dict[str, JsonValue] = {"preset": preset}
        for key in _INDEX_FLAGS:
            if key in params and params[key] is not None:
                result[key] = params[key]
        if params.get("H") is True:
            result["H"] = True
        return result

    def plan_index(self, request: IndexRequest, ctx: PlanContext) -> IndexPlan:
        params = _validated_params(request.params)
        preset = _require_preset(params)
        index_dir = (ctx.index_dir or ctx.workspace).resolve()
        index_dir.mkdir(parents=True, exist_ok=True)
        merged = merge_fasta(request.target, index_dir / "targets.fasta", on_duplicate="allow")
        index_path = index_dir / "targets.mmi"
        argv: list[str] = ["minimap2", "-x", preset]
        if params.get("H") is True:
            argv.append("-H")
        for key, flag in _INDEX_FLAGS.items():
            if key in params and params[key] is not None:
                argv.extend([flag, str(params[key])])
        argv.extend(["-d", str(index_path), str(merged)])
        return IndexPlan(
            commands=(CommandPlan(argv=tuple(argv), label="minimap2 index"),),
            entry="targets.mmi",
            artifacts=("targets.mmi",),
            params=self.index_params(params),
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
        preset = _require_preset(params)
        secondary = str(params.get("secondary", "no")).lower()
        if secondary not in {"no", "all"}:
            raise UnsupportedFeatureError(
                f"minimap2 secondary must be 'no' or 'all', got {secondary!r}",
                context={"secondary": secondary},
            )

        if index is not None:
            index_dir = (ctx.index_dir or ctx.workspace).resolve()
            subject = str(index_dir / index.entry)
        else:
            subject = str(
                merge_fasta(
                    request.target,
                    ctx.path("targets.fasta"),
                    on_duplicate="allow",
                ).resolve()
            )

        argv: list[str] = [
            "minimap2",
            "-x",
            preset,
            "-t",
            str(max(1, request.threads)),
        ]
        output_format = str(params.get("output_format", "paf")).lower()
        if secondary == "no":
            argv.append("--secondary=no")
        if output_format == "sam":
            # SAM to stdout: `-a` implies the CIGAR; unmapped reads never
            # become records, so skip them like the PAF path does implicitly.
            argv.extend(["-a", "--sam-hit-only"])
        if params.get("cigar"):
            argv.append("-c")
        if params.get("cs"):
            cs = params["cs"]
            argv.append("--cs" if cs is True else f"--cs={cs}")
        if params.get("md"):
            argv.append("--MD")
        if params.get("eqx"):
            argv.append("--eqx")
        if params.get("H") is True:
            argv.append("-H")
        for key, flag in _ALIGN_FLAGS.items():
            if key in params and params[key] is not None:
                argv.extend([flag, str(params[key])])
        argv.append(subject)
        argv.extend(str(path.resolve()) for path in request.query)
        return AlignPlan(
            commands=(
                CommandPlan(
                    argv=tuple(argv),
                    label="minimap2 align",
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
        if not isinstance(ctx.request, AlignRequest):  # pragma: no cover
            raise ParseError("alignment parser received a non-alignment request")
        secondary_mode = str(ctx.request.params.get("secondary", "no")).lower()
        if str(ctx.request.params.get("output_format", "paf")).lower() == "sam":
            # minimap2's SAM is bwa/bowtie2-shaped: same FLAG and clip
            # semantics, tp:A:P + SA marking supplementary rows.
            yield from parse_sam_alignments(
                ctx, stream, secondary_mode=secondary_mode, carried_tags=_SAM_CARRIED_TAGS
            )
            return
        target_filter = ctx.request.target_filter
        path = str(ctx.plan.result_files[0]) if ctx.plan.result_files else None
        for line_number, line in iter_data_lines(result_lines(ctx, stream), skip_prefixes=("#",)):
            fields = line.split("\t")
            if len(fields) < 12:
                raise ParseError(
                    f"expected >= 12 PAF fields, got {len(fields)}",
                    path=path,
                    line_number=line_number,
                    raw_line=line,
                )
            try:
                qname = fields[0]
                qlen = int(fields[1])
                qstart = int(fields[2])
                qend = int(fields[3])
                strand_value = fields[4]
                if strand_value not in {"+", "-"}:
                    raise ValueError(f"invalid PAF strand {strand_value!r}")
                strand = Strand(strand_value)
                tname = fields[5]
                tlen = int(fields[6])
                tstart = int(fields[7])
                tend = int(fields[8])
                nmatch = int(fields[9])
                alen = int(fields[10])
                mapq = int(fields[11])
            except (TypeError, ValueError) as exc:
                raise ParseError(
                    f"invalid PAF row: {exc}",
                    path=path,
                    line_number=line_number,
                    raw_line=line,
                ) from exc

            # Single pass over the tag fields: keep only the whitelist (plus
            # SA membership) instead of building the full tag dict and then
            # copying a subset — this runs for every PAF row.
            selected: dict[str, str] = {}
            has_sa = False
            for index in range(12, len(fields)):
                key, separator, rest = fields[index].partition(":")
                if not separator:
                    continue
                _type, separator, value = rest.partition(":")
                if not separator:
                    continue
                if key == "SA":
                    has_sa = True
                elif key in _TAG_WHITELIST:
                    selected[key] = value
            is_primary = selected.get("tp", "P") == "P"
            # Supplementary alignments keep tp:A:P but carry an SA tag; mirror
            # bwa's SAM 0x800 semantics (supplementary yet primary).
            is_supplementary = has_sa
            if secondary_mode == "no" and not is_primary:
                continue
            if target_filter is not None and tname not in target_filter:
                continue

            gap_count: int | None = None
            gap_openings: int | None = None
            cigar = selected.get("cg")
            if cigar:
                try:
                    stats = parse_cigar(cigar)
                except ParseError as exc:
                    raise ParseError(
                        f"invalid PAF cg tag: {exc}",
                        path=path,
                        line_number=line_number,
                        raw_line=line,
                    ) from exc
                gap_count = stats.gap_count
                gap_openings = stats.gap_openings

            identity: float | None = None
            identity_method = "paf_matches"
            if alen > 0:
                nm_raw = selected.get("NM")
                if nm_raw is None:
                    identity = 100.0 * nmatch / alen
                else:
                    try:
                        edits = int(nm_raw)
                    except ValueError as exc:
                        raise ParseError(
                            f"invalid PAF NM tag: {exc}",
                            path=path,
                            line_number=line_number,
                            raw_line=line,
                        ) from exc
                    if edits < 0:
                        raise ParseError(
                            f"PAF NM tag must be non-negative, got {edits}",
                            path=path,
                            line_number=line_number,
                            raw_line=line,
                        )
                    identity = 100.0 * max(0, alen - edits) / alen
                    identity_method = "paf_nm"
            score = float_or_none(selected.get("AS"))
            record_tags = {"identity_method": identity_method, **selected}
            with alignment_record_context(path=path, line_number=line_number, raw_line=line):
                yield AlignmentRecord(
                    query_id=qname,
                    target_id=tname,
                    query_length=qlen,
                    target_length=tlen,
                    query_start=qstart,
                    query_end=qend,
                    target_start=tstart,
                    target_end=tend,
                    strand=strand,
                    identity=identity,
                    aligned_length=alen,
                    matches=nmatch,
                    gap_count=gap_count,
                    gap_openings=gap_openings,
                    mapq=mapq,
                    score=score,
                    is_primary=is_primary,
                    is_supplementary=is_supplementary,
                    tags=record_tags,
                )


def _require_preset(params: Mapping[str, JsonValue]) -> str:
    raw = params.get("preset")
    if raw is None:
        raise UnsupportedFeatureError(
            "minimap2 requires params['preset'] (e.g. 'sr', 'map-ont', 'asm5', 'asm20')",
            context={"backend": "minimap2"},
        )
    preset = str(raw)
    if preset not in _PRESETS:
        raise UnsupportedFeatureError(
            f"unknown minimap2 preset {preset!r}; expected one of {_PRESETS}",
            context={"preset": preset},
        )
    return preset


def _validate_flag_params(params: Mapping[str, JsonValue]) -> None:
    for name in _BOOLEAN_PARAMS:
        if name not in params or params[name] is None:
            continue
        value = params[name]
        if not isinstance(value, bool):
            raise UnsupportedFeatureError(
                f"minimap2 {name} must be a boolean, got {value!r}",
                context={"backend": "minimap2", name: repr(value)},
            )
    cs = params.get("cs")
    if cs is None or cs is False:
        return
    if cs is not True and (not isinstance(cs, str) or cs not in _CS_MODES):
        raise UnsupportedFeatureError(
            f"minimap2 cs must be true, 'short' or 'long', got {cs!r}",
            context={"backend": "minimap2", "cs": repr(cs)},
        )


def _validate_sized_params(
    params: Mapping[str, JsonValue], names: frozenset[str], pattern: re.Pattern[str]
) -> None:
    for name in names:
        if name not in params or params[name] is None:
            continue
        value = params[name]
        if isinstance(value, bool):
            valid = False
        elif isinstance(value, (int, float)):
            valid = math.isfinite(value) and value >= 0
        else:
            valid = isinstance(value, str) and pattern.fullmatch(value) is not None
        if not valid:
            raise UnsupportedFeatureError(
                f"minimap2 {name} must be a non-negative number, got {value!r}",
                context={"backend": "minimap2", name: repr(value)},
            )


def _validated_params(params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
    unknown = set(params) - _ALLOWED_PARAMS
    if unknown:
        raise UnsupportedFeatureError(
            f"unsupported minimap2 parameters: {sorted(unknown)}",
            context={"params": ", ".join(sorted(unknown))},
        )
    output_format = str(params.get("output_format", "paf")).lower()
    if output_format not in _OUTPUT_FORMATS:
        raise UnsupportedFeatureError(
            f"unknown minimap2 output_format {params.get('output_format')!r};"
            f" expected one of {sorted(_OUTPUT_FORMATS)}",
            context={"output_format": output_format},
        )
    _validate_flag_params(params)
    check_numeric_params(params, _INTEGER_PARAMS, backend="minimap2")
    check_numeric_params(params, _FLOAT_PARAMS, backend="minimap2")
    _validate_sized_params(params, _SIZE_PARAMS, _SIZE_PATTERN)
    _validate_sized_params(params, _PAIR_PARAMS, _PAIR_PATTERN)
    return {str(key): value for key, value in params.items()}


ADAPTER = Minimap2Adapter

__all__ = ["ADAPTER", "Minimap2Adapter"]
