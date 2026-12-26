# Rust `ispcr` accelerator (bundled by default in `gseek`)

The Rust scanner is built into the default `gseek` wheel as
`gseek._ispcr_fast`. The pure-Python engine remains as the fallback when the
extension is unavailable or a primer/budget combination is outside the
scanner's seed guarantee.

This crate replaces the scan with **one pass per contig**:

1. build a q-gram index of the contig (q = 8) — a bucketed position list built in
   a single sweep (~7 MB for a 1.7 Mb assembly);
2. look each primer's seeds up in the index (O(1) per seed);
3. verify every candidate with a banded unit-cost edit distance, which also
   gives the substitution/insertion/deletion mix and the subject span.

Measured on 1.6-1.7 Mb *C. jejuni* assemblies (single thread, 8 genomes):

| pairs | pure Python | Rust scanner | speedup |
|---|---|---|---|
| 7 | 263 ms/genome | **20 ms/genome** | 13× |
| 30 | 1130 ms/genome | **22 ms/genome** | 51× |

## Build

The extension is part of the main package build (root `pyproject.toml` uses
maturin with `manifest-path = "rust/ispcr/Cargo.toml"`):

```console
# from the repository root
uv build                          # platform/Python-tagged gseek wheel + sdist
maturin build --release           # direct wheel build
```

Rust unit tests:

```console
cargo test --release --locked --manifest-path rust/ispcr/Cargo.toml
```

Source builds require a Rust toolchain. Set `PYO3_PYTHON=<interpreter>` when
the build environment's Python is not the one you want to link against.

## Contract

`SiteScanner(haystack).sites(primer, max_mismatches, max_edits)` returns
`(position, substitutions, span, insertions, deletions)` tuples — exactly the
site records the Python engine produces. Short or IUPAC-degenerate primers,
budgets that cannot leave a clean 8 nt seed, and low-complexity contigs whose
q-gram bucket exceeds the Python engine's 4096-hit cap all fall back to the
Python engine. `tests/test_ispcr.py` pins that parity and forces the Python
engine as a reference, so the accelerator stays a performance knob and never
a behaviour change. CI requires the Rust extension in packaged builds.

## Why q = 8

Every primer seed in the Python engine is at most 8 nt (`_MIN_SEED` = 6, seeds are
`len // (mismatches + 1)`). Indexing 8-mers therefore lets the accelerator serve
both the substitution pass and the 6 nt seeds of the indel pass from one index,
and 4^8 = 65 536 buckets keeps the head table small enough for L2.
