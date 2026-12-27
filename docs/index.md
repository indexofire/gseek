<div class="gseek-hero" markdown>

# gseek

**One reproducible layer for 15 DNA tools, in-silico PCR, and pairwise alignment.**

`gseek` turns BLAST+, minimap2, MUMmer4, KMA, BWA, BWA-MEM2, Bowtie 2,
strobealign, minibwa, DIAMOND, fastANI, mash, sourmash, skani, and sylph into
one request/result model — with content-addressed indexes, lossless records,
replayable run manifests, bundled Rust-accelerated in-silico PCR, and in-process
pairwise alignment. It has zero third-party runtime dependencies.

<span class="gseek-badge">Python ≥ 3.12</span>
<span class="gseek-badge">15 backends</span>
<span class="gseek-badge">Rust-accelerated ispcr</span>
<span class="gseek-badge">MIT</span>

[Quickstart](quickstart.md){ .md-button .md-button--primary }
[Tutorial](tutorial.md){ .md-button }
[API reference](api.md){ .md-button }

</div>

## Why gseek

<div class="grid cards" markdown>

-   **One record model**

    ---

    BLAST outfmt, PAF, SAM, KMA, and MUMmer output normalize into the same
    `AlignmentRecord` / `DistanceRecord`, with coordinates, identity, and
    coverage carrying their source.

-   **Content-addressed indexes**

    ---

    Index keys include adapter version, semantic parameters, target content
    hash, and tool version. No mtime guessing; concurrent builds are locked.

-   **Replayable manifests**

    ---

    Every run can write `gseek.run/1` with inputs, commands, tool versions,
    result hash, and an allowlisted environment. `verify` and `replay` check
    the evidence instead of trusting logs.

-   **Zero runtime dependencies**

    ---

    The core is stdlib-only Python with a bundled Rust `ispcr` scanner.
    External aligners stay external, discovered at runtime with actionable
    errors when a binary or version is missing.

</div>

## How it fits together

![gseek architecture](assets/diagrams/architecture.png)

*Consumers share one API; adapters only plan commands and parse output;
biological rules stay in the consumer.*

Beyond external backends, gseek ships in-process `gseek.ispcr` (bundled Rust
scanner, Python fallback), `gseek.pairwise` (global / infix / local alignment),
and `gseek.testing` (golden-fixture provenance and declarative parity checks).

## Backends

| Backend | Input | Index | Operations |
| --- | --- | --- | --- |
| `blast` | FASTA | target | alignment (DNA/protein tasks) |
| `minimap2` | FASTA / FASTQ / paired | target | alignment |
| `kma` | FASTA / FASTQ / paired | target | alignment |
| `mummer` | FASTA | none | alignment (MUMmer 4) |
| `bwa` | FASTA / FASTQ / paired | target | alignment (SAM) |
| `bwa-mem2` | FASTA / FASTQ / paired | target | alignment (SAM) |
| `bowtie2` | FASTA / FASTQ / paired | target | alignment (SAM) |
| `strobealign` | FASTA / FASTQ / paired | target (optional) | alignment (SAM) |
| `minibwa` | FASTA / FASTQ / paired | target | alignment (SAM) |
| `diamond` | FASTA | target | alignment (outfmt 6) |
| `fastani` | FASTA / FASTQ | none | ANI distance |
| `mash` | FASTA / FASTQ | sketch | distance / screen |
| `sourmash` | FASTA / FASTQ | sketch | distance / search / gather |
| `skani` | FASTA | sketch | ANI distance |
| `sylph` | FASTQ / paired | none (external DB) | ANI / containment distance |

## Install

```bash
pip install gseek==0.10.9
# or from Bioconda
conda install -c bioconda gseek==0.10.9
gseek --version
gseek doctor
gseek backends --json
```

`doctor` probes every external tool and exits non-zero when one is missing.
`backends --json` is the machine-readable capability matrix.

## First call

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
    print(hit.query_id, hit.target_id, hit.identity)
```

## Start here

<div class="grid cards" markdown>

-   **Quickstart**

    ---

    Install gseek and complete a first CLI or Python alignment.

    [Quickstart](quickstart.md)

-   **Tutorial**

    ---

    A complete walkthrough: indexes, distance, manifests, replay, and errors.

    [Tutorial](tutorial.md)

-   **API reference**

    ---

    Public functions, result models, the adapter protocol, and schemas.

    [API reference](api.md)

-   **CLI reference**

    ---

    Commands, JSON output, exit codes, and automation conventions.

    [CLI reference](cli.md)

-   **Error model**

    ---

    Typed exceptions, `gseek.error/1`, and stable process exit codes.

    [Error model](errors.md)

-   **Compatibility**

    ---

    Migrate gside, gspec, or gmlst through `legacy | gseek | shadow`.

    [Compatibility](https://github.com/indexofire/gseek/blob/main/dev/compatibility.md)

</div>

## Built for the ecosystem

`gseek` is the shared alignment layer for
[gside](https://github.com/indexofire/gside),
[gspec](https://github.com/indexofire/gspec), and
[gmlst](https://github.com/indexofire/gmlst). Consumers keep their own
thresholds, allele calling, and species rules; gseek keeps the evidence
reproducible.

## Development

- [Development plan](https://github.com/indexofire/gseek/blob/main/dev/development-plan.md)
- [Adapter matrix](https://github.com/indexofire/gseek/blob/main/dev/adapter-matrix.md)
- [Compatibility and migration](https://github.com/indexofire/gseek/blob/main/dev/compatibility.md)
- [AGENTS.md](https://github.com/indexofire/gseek/blob/main/AGENTS.md) — TDD and architecture rules.
