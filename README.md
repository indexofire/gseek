# gseek

[![PyPI](https://img.shields.io/pypi/v/gseek.svg)](https://pypi.org/project/gseek/)
[![Bioconda](https://img.shields.io/conda/v/bioconda/gseek.svg)](https://anaconda.org/bioconda/gseek)
[![CI](https://github.com/indexofire/gseek/actions/workflows/ci.yml/badge.svg)](https://github.com/indexofire/gseek/actions)
[![Python](https://img.shields.io/badge/python-3.12-blue.svg)](https://www.python.org/)

**English** | [简体中文](README.zh.md)

`gseek` is a zero-runtime-dependency Python library that puts a stable,
reproducible interface around DNA alignment and distance tools. It provides
15 built-in backends covering BLAST+, minimap2, MUMmer4, KMA, BWA, BWA-MEM2,
Bowtie 2, strobealign, minibwa, DIAMOND, fastANI, mash, sourmash, skani, and
sylph, with content-addressed indexes and replayable run manifests. It also
ships in-process in-silico PCR (`ispcr`), pairwise alignment (`pairwise`), and
consumer parity tooling (`testing`).

It is the shared alignment layer for [gside](https://github.com/indexofire/gside),
[gspec](https://github.com/indexofire/gspec), and
[gmlst](https://github.com/indexofire/gmlst). Adapters only plan commands and
normalize output; biological interpretation stays in the consumer.

```text
consumer (gside / gspec / gmlst)
              │
              ▼
      gseek.api: align / distance / backends
              │
              ▼
 runner: probe → index → plan → execute → parse → manifest
              │
              ▼
 adapters: blast · minimap2 · mummer · kma · bwa · bowtie2 · strobealign · minibwa · mash · sourmash · skani
```

## Why gseek

Bioinformatics tools solve similar problems with incompatible conventions:

| Concern | Typical consumer code | gseek |
| --- | --- | --- |
| BLAST columns | different `outfmt` per project | one `AlignmentRecord` |
| Coordinates | 1-based inclusive or 0-based half-open | 0-based half-open + strand |
| Identity / coverage | tool-specific formulas | normalized values + source |
| Index reuse | mtime / file existence | content-addressed keys + locks |
| Reproducibility | partial version logging | `gseek.run/1` manifest + replay |

The library does not decide whether a hit is "good"; it preserves the evidence
and lets the consumer apply thresholds and business rules.

## Status

`0.10.9`; Python `>=3.12`; runtime dependencies: **none**.

| Backend | Input | Operations | Index |
| --- | --- | --- | --- |
| `blast` | FASTA (DNA/protein tasks) | alignment | target |
| `minimap2` | FASTA / FASTQ / paired | alignment | target |
| `kma` | FASTA / FASTQ / paired | alignment | target |
| `mummer` | FASTA | alignment (MUMmer 4) | none |
| `bwa` | FASTA / FASTQ / paired | alignment (SAM) | target |
| `bwa-mem2` | FASTA / FASTQ / paired | alignment (SAM) | target |
| `bowtie2` | FASTA / FASTQ / paired | alignment (SAM) | target |
| `strobealign` | FASTA / FASTQ / paired | alignment (SAM) | target (optional; needs `read_length`) |
| `minibwa` | FASTA / FASTQ / paired | alignment (SAM) | target |
| `diamond` | FASTA (protein/DNA tasks) | alignment (outfmt 6) | target |
| `fastani` | FASTA / FASTQ | ANI distance | none |
| `mash` | FASTA / FASTQ | distance / screen | sketch |
| `sourmash` | FASTA / FASTQ | distance / search / gather | sketch |
| `skani` | FASTA | ANI distance | sketch |
| `sylph` | FASTQ / paired | ANI / containment distance | none (external database) |

External tools are installed separately (conda, Bioconda, pixi, or system
packages); `gseek` discovers them at runtime and reports actionable errors when
one is missing or too old.

## Installation

```bash
pip install gseek==0.10.9
# or from Bioconda
conda install -c bioconda gseek==0.10.9
```

From source (requires a Rust toolchain for the bundled `ispcr` extension):

```bash
pip install -e ".[dev]"
pixi install
```

External tools:

```bash
pixi add blast minimap2 mummer4 kma bwa bwa-mem2 bowtie2 strobealign minibwa diamond fastani mash sourmash skani sylph
# or
conda install -c bioconda blast minimap2 mummer4 kma bwa bwa-mem2 bowtie2 strobealign minibwa diamond fastani mash sourmash skani sylph
```

The package itself has no third-party runtime dependencies.

## Python quickstart

```python
from pathlib import Path

import gseek

result = gseek.align(
    backend="minimap2",
    query=Path("sample.fna"),
    target=[Path("scheme/alleles.fna")],
    preset="asm5",
    threads=8,
    index="auto",
    manifest=Path("runs/sample.manifest.json"),
)

print(result.stats.record_count)
for hit in result.records:
    print(hit.query_id, hit.target_id, hit.identity, hit.target_coverage)

best = result.best_per_query_target()
```

Inspect capabilities and tools:

```python
gseek.backends()
gseek.get_backend("blast").probe()
gseek.align(...)
gseek.distance(...)
gseek.replay(Path("run.manifest.json"), check=True)
gseek.verify(Path("run.manifest.json"))
```

### Distance and ANI

```python
result = gseek.distance(
    backend="mash",
    query=Path("assembly.fna"),
    reference=Path("refs.msh"),
    external_reference=True,
    params={"max_distance": 1.0},
    manifest=Path("runs/mash.manifest.json"),
)
```

`distance` supports mash, sourmash, and skani. `external_reference=True` means
the reference is already a sketch/database rather than FASTA to be indexed.

### In-silico PCR and pairwise alignment

`gseek` also includes two in-process, zero-tool capabilities:

- `gseek.ispcr` — in-silico PCR with a bundled Rust q-gram scanner by default
  and a pure-Python fallback; reads TSV or `gseek.primers/1` JSON primer tables.
- `gseek.pairwise` — Edlib-style pairwise alignment (`global` / `infix` /
  `local`) returning `AlignmentRecord` objects with CIGAR strings.

```python
pairs = gseek.read_primers(Path("primers.tsv"))
pcr = gseek.ispcr(Path("assembly.fna"), pairs, max_mismatches=2, max_edits=1)
print(pcr.pairs, pcr.amplicons[0].size, pcr.to_document()["tool"]["engine"])

hit = gseek.pairwise_align("ACGTTGCA", "TTTTACGTTGCAGGGG", mode="infix", max_edits=1)
print(hit.distance, hit.alignments[0].tags["cigar"])
```

`gseek.testing` provides golden-fixture provenance, declarative record parity
(`compare_records` / `to_golden`), consumer formula libraries, and shadow-mode
comparison for gside, gspec, and gmlst migration.

## Result model

`gseek.align()` returns an `AlignmentResult` containing normalized
`AlignmentRecord`s, the index/tool references used, and optional manifest data.

Key provenance fields:

- `query_id`, `target_id`
- `query_start` / `query_end`, `target_start` / `target_end` (0-based half-open)
- `strand`
- `identity`, `aligned_length`, `matches`, `gap_count`, `gap_openings`
- `target_coverage`, `query_coverage`
- `evalue`, `bit_score`, `mapq`, `depth`
- `tags` for tool-specific values (`NM`, `cs`, …)

`AlignmentResult` also provides explicit views such as
`best_per_query_target()`, `summarize_by_target()`, and
`iter_records()`. Views never discard the original records.

`gseek.distance()` returns a `DistanceResult`; distance records keep the query,
reference, distance, and p-value/ANI fields appropriate to the backend.

## CLI

The CLI is a thin wrapper over the public API: argv parsing, JSON output, and
exit-code mapping. It never executes a shell string.

```bash
gseek doctor
gseek backends --json

gseek align \
  --backend minimap2 \
  --query sample.fna \
  --target scheme/alleles.fna \
  --preset asm5 \
  --threads 8 \
  --manifest runs/sample.manifest.json \
  -o runs/sample.json

gseek verify runs/sample.manifest.json
gseek replay runs/sample.manifest.json --check --json

# no-tool built-ins
gseek ispcr -p primers.tsv -q assembly.fna -f tsv
gseek pairwise -q ACGTTGCA -t TTTTACGTTGCAGGGG -m infix -f json
```

Results go to stdout (or `-o`), errors to stderr as `gseek.error/1` JSON by
default. Use `--error-format text` for humans. Exit codes:

| Code | Meaning |
| --- | --- |
| `0` | success |
| `2` | usage/configuration error |
| `3` | missing or unsupported tool |
| `4` | execution/index/manifest error |
| `5` | input/parse error |
| `6` | replay hash mismatch |

## Reproducibility

- Indexes are content-addressed: adapter version, semantic parameters, target
  content hash, and tool version all participate in the key.
- `gseek.run/1` manifests record inputs, tool versions, planned commands, and a
  canonical recipe/result hash.
- `gseek verify` checks recorded files and hashes.
- `gseek replay` re-plans from the manifest and can compare the new
  `result_hash`; it does **not** re-execute arbitrary argv stored in JSON.

## Consumer compatibility

`gseek.compat` centralizes the `legacy | gseek | shadow` switch used by
consumers:

```python
from gseek.compat import Engine

switch = Engine.from_env("GSIDE_ENGINE")
result = switch.run(legacy_call, gseek_call, compare=compare)
```

- `legacy` (default): only the consumer's existing implementation.
- `gseek`: only the gseek path; failures propagate.
- `shadow`: run both, compare/log, and return the legacy result.

The consumer keeps its own business rules and legacy code; `gseek.compat`
only owns mode parsing, shadow execution, and fallback.

## Documentation

- [Documentation site](https://indexofire.github.io/gseek/)
- [Documentation index](docs/index.md)
- [Tutorial](docs/tutorial.md)
- [Quickstart](docs/quickstart.md)
- [CLI reference](docs/cli.md)
- [Error model](docs/errors.md)
- [API reference](docs/api.md)
- [中文 README](README.zh.md)
- [中文文档](docs/index.zh.md)

Development documents:

- [Development plan](dev/development-plan.md)
- [Adapter matrix](dev/adapter-matrix.md)
- [Compatibility and migration](dev/compatibility.md)
- [Testing and contribution rules](AGENTS.md)
- [Security model (threat model)](SECURITY_MODEL.md)
- [Changelog](CHANGELOG.md)

## Development

The project enforces test-first development.

```bash
pixi install
pixi run test          # unit and contract tests
pixi run test-cov      # coverage gate
pixi run lint          # ruff check + format --check
pixi run typecheck     # pyright
pixi run check         # lint + typecheck + test
cargo fmt --all --manifest-path rust/ispcr/Cargo.toml -- --check
cargo clippy --release --locked --all-targets --manifest-path rust/ispcr/Cargo.toml -- -D warnings
cargo test --release --locked --manifest-path rust/ispcr/Cargo.toml
```

Integration tests need the external tools and are skipped when a binary is
absent. The test suite currently passes **1013 tests** (45 skipped integration
cases without optional tools; coverage **91.49%**) and covers adapter
planning/parsing, execution, indexing, manifests, replay, Rust/Python `ispcr`
parity, pairwise alignment, and consumer parity.

## Design principles

1. Adapters are pure planners/parsers; only `execution.py` starts processes.
2. No information loss: merging is an explicit view.
3. Coordinates are 0-based half-open; strand is a separate field.
4. Identity/coverage carry their source and formula.
5. Indexes are content-addressed; no mtime decisions.
6. Deterministic defaults: stable ordering, absolute paths, `LC_ALL=C`, no shell.
7. Zero runtime dependencies; typed errors with stable codes.
8. Docs and schemas are contracts and evolve with the code.

## License

MIT. See [LICENSE](LICENSE).
