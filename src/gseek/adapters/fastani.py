"""FastANI adapter: alignment-free whole-genome ANI (query x reference pairs).

FastANI fragments each query genome, maps the fragments onto each reference
by k-mer containment, and reports one row per pair that clears its internal
80% ANI floor: ``query  reference  ANI  orthologous_matches  total_fragments``.
Pairs below the floor are *silently absent* (a 0-byte output is a valid
all-distant result), and the ``-o`` file is mandatory — without it FastANI
prints nothing. ANI is a percentage and ``aligned_fraction`` is
``matches / total_fragments`` (the fraction of the smaller genome that mapped).
There is no database and no index: every run is ``--ql`` x ``--rl``.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping
from pathlib import Path

from gseek.adapter import (
    AlignPlan,
    BaseAdapter,
    DistanceRequest,
    IndexPlan,
    IndexRequest,
    ParseContext,
    PlanContext,
)
from gseek.adapters.base import finite_float, result_lines
from gseek.capabilities import BackendSpec, Capabilities, ToolRequirement
from gseek.errors import InputError, ParseError, UnsupportedFeatureError
from gseek.execution import CommandPlan
from gseek.model import DistanceRecord, IndexRef
from gseek.types import IndexScope, InputKind, JsonValue, OutputKind

_ALLOWED_PARAMS = frozenset(
    {"kmer", "frag_len", "min_fraction", "max_ratio_diff", "threads", "timeout_s"}
)
#: FastANI's hard k-mer ceiling (its hash needs k <= 16).
_MAX_KMER = 16


class FastaniAdapter(BaseAdapter):
    """``fastANI --ql x --rl`` → one ``DistanceRecord`` per reported pair."""

    spec = BackendSpec(
        name="fastani",
        family="ani",
        summary="FastANI whole-genome average nucleotide identity (alignment-free)",
        capabilities=Capabilities(
            inputs=frozenset({InputKind.FASTA, InputKind.FASTQ}),
            outputs=frozenset({OutputKind.DISTANCE}),
            index_scope=IndexScope.NONE,
            streaming=False,
            threads=True,
        ),
        tools=(
            ToolRequirement(
                binary="fastANI",
                role="aligner",
                version_args=("--version",),
                version_pattern=r"version (\d+)\.(\d+)",
                min_version=(1, 3, 0),
                hint="install FastANI (conda-forge/bioconda package `fastani`)",
            ),
        ),
        aliases=("fastani",),
    )

    # ------------------------------------------------------------------
    # Planning
    # ------------------------------------------------------------------

    def plan_index(self, request: IndexRequest, ctx: PlanContext) -> IndexPlan | None:
        # Alignment-free: declared via index_scope=none, nothing to build.
        return None

    def plan_distance(
        self,
        request: DistanceRequest,
        index: IndexRef | None,
        ctx: PlanContext,
    ) -> AlignPlan:
        if index is not None:
            raise UnsupportedFeatureError(
                "fastANI is alignment-free and uses no index; pass index='none'",
                context={"backend": "fastani"},
            )
        if request.external_reference:
            raise UnsupportedFeatureError(
                "fastANI compares genome files directly; external references do not apply",
                context={"backend": "fastani"},
            )
        params = _validated_params(request.params)
        _check_unique_names("reference", request.reference)
        _check_unique_names("query", request.query)

        argv: list[str] = ["fastANI"]
        if len(request.query) == 1:
            argv.extend(["-q", str(request.query[0].resolve())])
        else:
            query_list = ctx.path("queries.txt")
            query_list.write_text(
                "".join(f"{path.resolve()}\n" for path in request.query), encoding="utf-8"
            )
            argv.extend(["--ql", str(query_list)])
        if len(request.reference) == 1:
            argv.extend(["-r", str(request.reference[0].resolve())])
        else:
            ref_list = ctx.path("references.txt")
            ref_list.write_text(
                "".join(f"{path.resolve()}\n" for path in request.reference), encoding="utf-8"
            )
            argv.extend(["--rl", str(ref_list)])
        argv.extend(["-t", str(max(1, request.threads))])
        if "kmer" in params:
            argv.extend(["-k", str(params["kmer"])])
        if "frag_len" in params:
            argv.extend(["--fragLen", str(params["frag_len"])])
        if "min_fraction" in params:
            argv.extend(["--minFraction", str(params["min_fraction"])])
        if "max_ratio_diff" in params:
            argv.extend(["--maxRatioDiff", str(params["max_ratio_diff"])])
        output = ctx.path("fastani.tsv")
        argv.extend(["-o", str(output)])
        return AlignPlan(
            commands=(CommandPlan(argv=tuple(argv), label="fastANI", timeout_s=request.timeout_s),),
            stream=False,
            result_files=(output,),
        )

    # ------------------------------------------------------------------
    # Parsing
    # ------------------------------------------------------------------

    def parse_distance(
        self,
        ctx: ParseContext,
        stream: Iterable[str] | None = None,
    ) -> Iterator[DistanceRecord]:
        if stream is not None:
            raise UnsupportedFeatureError(
                "fastANI parses its result file; streaming input is not supported",
                context={"backend": "fastani"},
            )
        path = ctx.plan.result_files[0] if ctx.plan.result_files else None
        if path is None or not path.is_file():
            raise ParseError(
                "fastANI result file not found",
                path=str(path) if path is not None else None,
            )
        if path.stat().st_size == 0:
            # No pair cleared the 80% ANI floor: a legitimate empty result.
            return
        for line_number, line in enumerate(result_lines(ctx, None), start=1):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            fields = line.split("\t")
            if len(fields) < 5:
                raise ParseError(
                    f"expected 5 fastANI fields, got {len(fields)}",
                    path=str(path),
                    line_number=line_number,
                    raw_line=line,
                )
            try:
                ani = finite_float(fields[2])
                matches = int(fields[3])
                total = int(fields[4])
                if not 0.0 <= ani <= 100.0:
                    raise ValueError(f"ANI out of range: {ani}")
                if matches < 0 or total <= 0 or matches > total:
                    raise ValueError(f"fragment counts inconsistent: {matches}/{total}")
            except (TypeError, ValueError) as exc:
                raise ParseError(
                    f"invalid fastANI field: {exc}",
                    path=str(path),
                    line_number=line_number,
                    raw_line=line,
                ) from exc
            yield DistanceRecord(
                query_id=_display_id(fields[0]),
                reference_id=_display_id(fields[1]),
                ani=ani,
                aligned_fraction=matches / total,
                tags={
                    "metric": "fastani_ani",
                    "query_path": fields[0],
                    "reference_path": fields[1],
                    "orthologous_matches": fields[3],
                    "total_fragments": fields[4],
                },
            )


ADAPTER = FastaniAdapter

__all__ = ["ADAPTER", "FastaniAdapter"]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _validated_params(params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
    unknown = set(params) - _ALLOWED_PARAMS
    if unknown:
        raise UnsupportedFeatureError(
            f"unsupported fastANI parameters: {sorted(unknown)}",
            context={"params": ", ".join(sorted(unknown))},
        )
    for name in ("kmer", "frag_len"):
        if name in params:
            value = params[name]
            if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
                raise UnsupportedFeatureError(
                    f"{name} must be a positive integer, got {value!r}",
                    context={name: str(value)},
                )
    kmer = params.get("kmer")
    if isinstance(kmer, int) and not isinstance(kmer, bool) and kmer > _MAX_KMER:
        raise UnsupportedFeatureError(
            f"kmer must be <= {_MAX_KMER} (fastANI's hash ceiling), got {kmer}",
            context={"kmer": str(kmer)},
        )
    for name, high in (("min_fraction", 1.0), ("max_ratio_diff", None)):
        if name in params:
            value = params[name]
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise UnsupportedFeatureError(
                    f"{name} must be numeric, got {value!r}",
                    context={name: str(value)},
                )
            number = float(value)
            if number < 0.0 or (high is not None and number > high):
                raise UnsupportedFeatureError(
                    f"{name} out of range: {value}",
                    context={name: str(value)},
                )
    return {str(key): value for key, value in params.items()}


def _display_id(value: str) -> str:
    # fastANI echoes the paths it was given; basenames are gseek's ID convention
    # for sketch-family records (mash, sourmash, skani).
    return value.rsplit("/", 1)[-1].strip() if value else value


def _check_unique_names(label: str, paths: Iterable[Path]) -> None:
    """Reject same-basename genomes: their rows would be indistinguishable."""
    seen: dict[str, str] = {}
    for path in paths:
        name = path.name
        if name in seen:
            raise InputError(
                f"{label} genomes share the basename {name!r}: {seen[name]} and {path};"
                " fastANI output cannot distinguish them",
                context={"basename": name},
                hint="rename the files or run them in separate invocations",
            )
        seen[name] = str(path)
