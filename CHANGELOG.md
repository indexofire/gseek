# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [0.10.9] - 2026-12-27

### Fixed

- **`IspcrBatch` document fidelity and batch API**: batch JSON now records the
  actual `max_mismatches`/`max_edits` and size overrides, effective per-pair
  parameters, and distinct positive pair count (previously hard-coded the
  default `max_mismatches=2` and summed positives across files).
  `ispcr_many()` now accepts `max_edits`, `min_size`, and `max_size` like
  `ispcr()`.
- **Primer table hardening**: `read_primers()` streams TSV rows instead of
  loading a duplicate line list, enforces 16 MiB / 10,000-pair caps, and maps
  invalid UTF-8/CSV/JSON inputs to typed `UsageError`s with file context.
- **Rust `ispcr` scanner accuracy parity**: differential testing against the
  Python engine found and fixed five mismatches — gapped candidate shifts now
  search both directions (`±max_edits`), hamming seed offsets are truly
  disjoint, targets shorter than the primer by an allowed deletion are
  searched, IUPAC/degenerate primers stay on the Python engine (the Rust
  scanner compares bytes literally), and low-complexity contigs whose q-gram
  bucket exceeds the 4096-hit cap fall back to the capped Python sweep.
  `SiteScanner.reverse_complement` now matches Python's IUPAC/case-preserving
  complement.
- **CLI `version` subcommand fully removed**: the parser still advertised
  and accepted `version` even though dispatch rejected it; `--version` / `-V`
  is now the only supported way to print the version, and `gseek version`
  fails as an invalid choice.
- **Coverage exclusions no longer hide typed code**: the stub-line pattern in
  `pyproject.toml` matched any annotation containing `...`
  (`tuple[Any, ...]`), excluding whole function bodies from coverage; it is
  now anchored to standalone stub lines.
- **Atomic writes no longer mutate the process umask**: temp files are created
  through `os.open(..., 0o666)` so the kernel applies the umask without the
  thread-unsafe `os.umask(0)` probe.
- **Failed-run manifests no longer duplicate streamed commands**: the shared
  runner execution path attaches each executed command exactly once, for
  alignment and distance runs alike.
- **Release version check covers every declaration**: the release workflow now
  verifies the tag against `gseek.__version__`, `pyproject.toml`, and
  `pixi.toml`; contract tests pin the package version sources together.

### Changed

- **PEP 517 manylinux wheels**: release and CI builds pass the maturin
  `build-args=--compatibility manylinux_2_34` config setting, producing
  PyPI-accepted `manylinux_2_34` wheels instead of rejected native `linux` tags.
- **Bioconda distribution**: `gseek` is available from the `bioconda` channel;
  installation docs include `conda install -c bioconda gseek==0.10.9`, and the
  release checklist documents the maturin/Rust Bioconda recipe update flow.
- **Documentation refreshed for current capabilities**: README, docs home,
  quickstart, CLI/API/tutorial references (English and Chinese) now list all
  15 backends, BWA-MEM2, DIAMOND, fastANI, sylph, in-silico PCR, pairwise
  alignment, parity tooling, current test/coverage figures, and the Rust
  toolchain/CI build workflow.
- **`ispcr/1` records the actual scanner engine**: `tool.engine` reports
  `rust`, `python`, or `mixed` for a run (and the batch aggregate), making
  fallback behavior auditable.
- **Large modules split without public API changes**: `runner.py` →
  `runner/{common,indexing,data,align,stream,distance}.py`; `index.py` →
  `index/{core,leases,publish,gc,store}.py`; `provenance.py` →
  `provenance/{hashing,json,refs,recipes,manifest}.py`; `cli.py` →
  `cli/{parser,render,commands_core,commands_tools}.py`; `pairwise.py` →
  `pairwise/{core,api}.py`; `io.py` → `io/{base,fasta,writers}.py`;
  `adapters/base.py` → `base_helpers.py` + `sam_common.py` + `sam_parse.py`;
  `adapters/blast.py` → `blast_{params,spec,parse}.py`; `executor.py` →
  `capture.py` + `stream.py`. Each module is now below 350 lines.
- **`ispcr` split into internal modules** (`gseek.ispcr.models`, `.batch`,
  `.primers`, `.scanner`, `.accelerator`) while keeping the single
  `gseek.ispcr` public API and bundled distribution; `src/gseek/ispcr.py`
  shrank from ~1,000 lines to modules of ~320 lines or less. CI/packaging
  checks now cover Rust formatting/clippy and primer-table safety limits.
- **Rust quality gate and pixi toolchain**: `rust/ispcr` loop lints fixed;
  CI now runs `cargo fmt --check` and `cargo clippy -D warnings` alongside
  unit tests; `pixi.toml`/`pixi.lock` declare `rust>=1.75`.
- **Docs and release verification**: release workflow smoke-installs the wheel
  and asserts `ispcr_backend() == "rust"`; current-doc version references are
  tested, stale status/security notes and `ispcr` module docs updated.
- **Default `ispcr` uses the bundled Rust scanner**: the main `gseek` wheel is
  now a maturin mixed Rust/Python build that ships `gseek._ispcr_fast`; the
  pure-Python engine remains the fallback when the extension is unavailable or
  a short primer / seed budget is outside the scanner guarantee. Wheels are
  platform/Python-tagged and source builds require a Rust toolchain. PyO3 was
  upgraded to 0.30 so builds cover Python 3.12–3.14.
- Internal runner setup shared between alignment, iterable alignment, and
  distance runs (probe/bind, effective request, workspace, plan execution),
  removing duplicated orchestration and a dead index-planning line.
- `pairwise_backend()` no longer advertises a nonexistent optional Rust
  accelerator.
- CI builds and tests the optional `gseek-ispcr-fast` wheel, whose
  `Cargo.lock` is now tracked for reproducible builds.

### Added

- **`strobealign` backend** (`strobealign >= 0.20.0`): short-read SAM alignment
  with streaming output and paired-end support. On-the-fly indexing by default;
  when `params={"read_length": N}` is supplied, a read-length-specific `.sti`
  index is built and cached content-addressably (`--use-index`) for repeated
  sample mappings (gmlst/gspec/gside). Supports `read_length`,
  `profile="noisy"`, `mcs`, `secondary="all"` (bounded by `max_secondary`,
  default 5) and `eqx`; reuses the shared SAM parser with
  `identity_method="sam_nm"` and `NM`/`AS` provenance. Added unit,
  parity-fixture and real-tool integration tests; docs/backend tables updated.
- **`minibwa` backend** (`minibwa >= 0.7`): SAM alignment against a reusable
  FM-index (`.mbw` + `.l2b`) with paired-end support, `adap`/`sr`/`lr` presets,
  `eqx`, bounded secondary output and content-addressed index caching. Supports
  index `seed`/`sample_rate` parameters; reuses the shared SAM parser with
  `identity_method="sam_nm"`, `NM`/`AS`/`ms`/`XA` tags. Added unit,
  parity-fixture and real-tool integration tests; docs/backend tables updated.

## [0.10.8] - 2026-12-04

### Fixed

- `replay` resolves its default `base_dir` from the manifest's real
  location (symlinks followed), the base `verify` already used, so a
  symlinked manifest verifies and replays against one directory; with
  `strict_paths=True` a rejected path is reported by its recorded text,
  never by the symlink target it resolves to. `strict_paths` stays
  opt-in: by default `verify` / `replay` read the paths a manifest
  records wherever they live.
- **blastx reverse frames were reported as `+`**: a nucleotide query aligned
  to a protein subject in a reverse frame has `qstart > qend`, while the
  protein coordinates never descend. BLAST and DIAMOND parsers read the strand
  only from `sstart > send`, so every reverse-frame `blastx` hit came back as
  plus-strand with sorted query coordinates. Both now pick the signal by task
  (`qstart > qend` for blastx, `sstart > send` for nucleotide subjects,
  always `+` for blastp).
- **minimap2 `-H` is a bare switch**: the adapter emitted `-H <value>`, and
  minimap2 read the value as another input file (`failed to open file '1'`).
  `H: true` now produces a lone `-H`; non-boolean values are rejected.
- **Bowtie 2 null optional params**: `{"max_hits": None}` or
  `{"score_min": None}` kept the key, bypassed the adapter's default and emitted
  `"None"` as an argv value (`-k None`, `--score-min None`). Null-valued
  optional keys are dropped after validation; explicit nulls for non-nullable
  numeric params are still rejected as before.
- **`ispcr` short-primer false negatives**: the seed-and-verify scan used fewer
  than `mismatches + 1` seeds when the primer was short (or mostly degenerate),
  so a valid site whose mismatches hid every seed was silently missed. When the
  pigeonhole guarantee cannot be met, the scanner now sweeps every position,
  and the optional Rust accelerator is bypassed for those combinations (its
  fixed seed scheme cannot guarantee coverage there).
- **`ispcr` gapped budgets**: `max_edits` is now also capped at one less than
  the number of searchable 6 nt seeds. Budgets that could hide every seed were
  accepted but produced silent false negatives; they now raise `UsageError`
  before scanning. The Rust scanner gets the same short-primer full sweep and
  8 nt seed-length reporting, so it stays a performance knob.
- **Parser coordinate errors carry line context**: out-of-range coordinates
  from BLAST, DIAMOND, minimap2 PAF, MUMmer, KMA or SAM now raise `ParseError`
  with the path/line/raw row instead of a bare model `InputError`.
- **SAM secondary mode**: `parse_sam_alignments` now honours its
  `secondary_mode` argument instead of silently recomputing it from the
  request params.
- **BLAST `seg`/`dust` null**: an explicit null now means the default filter
  (`-seg no` / `-dust no`) instead of emitting `"None"` as the option value;
  option-like strings remain rejected.
- **Malformed primer JSON**: invalid JSON and non-object primer entries now
  raise `UsageError` with the file path instead of leaking
  `JSONDecodeError`/`ValueError`.
- **`ispcr` result provenance, primer files and CLI JSON**: the
  `gseek.ispcr/1` document now records each pair's effective `max_edits` and
  any run-wide `min_size`/`max_size` overrides; primer files accept a
  `max_edits` column/key and keep an explicit `min_size: 0`/`max_size: 0`
  instead of replacing it with the defaults; multi-query JSON output keeps the
  complete parameter set (including `--max-mismatches 0`) and counts a positive
  pair once in the merged summary instead of once per query file.
- **skani 0.4**: the adapter declared the pre-0.4 database files
  (`db/index.db`, `db/sketches.db`) as index artifacts, so every index build
  on skani >= 0.4 failed with "index artifacts missing after build" — 0.4
  renamed them `index.db2` / `sketches.db2` / `markers.bin2` so older
  binaries would not misread them. The declared artifacts are now patterns
  that match either layout; the index key already carries the tool version,
  so each binary only reuses sketches it wrote itself. Prebuilt databases
  passed as `external_reference` were never affected. Found by the nightly
  integration job once it could run.
- **skani floor raised to 0.4.** The backend now requires skani >= 0.4 (what
  bioconda ships and the nightly CI tests); older binaries are rejected with
  the usual ToolVersionError. Pre-0.4 databases remain usable when passed as
  `external_reference` — skani 0.4 converts them on load.

## [0.10.7] - 2026-12-04

### Added
- **`gseek.testing`**: parity and golden-fixture tooling for consumers and
  adapter authors. Golden fixtures carry a provenance header
  (`write_fixture` / `read_fixture` / `fixture_provenance`: tool, version,
  command); `compare_records` lines records up with expected rows by
  `key_fields` and reports matched / missing / unexpected / per-field diffs
  (`ParityReport.assert_ok` names the first drift); `to_golden` regenerates
  expected rows from records; `shadow` compares a legacy callable with gseek
  records. Consumer formula libraries (`gside_blast_fields`,
  `gside_paf_fields`, `gspec_blast_fields`, `gspec_paf_fields`,
  `gmlst_blast_fields`, `gmlst_paf_fields`, `gmlst_kma_fields`,
  `gmlst_mummer_fields`) encode dev/compatibility.md §5.1 by name. Proven
  golden files for diamond (blastp/blastx), bowtie2 (unpaired, local `-k 5`)
  and fastani live under `tests/parity/golden/`.

### Fixed
- **bwa / bwa-mem2 / skani**: `plan_index` no longer rejects parameters that
  only the alignment or distance step uses (`secondary`, `read_group`,
  `min_score` for bwa and bwa-mem2; `min_af`, `num_results`, `detailed` for
  skani). The runner hands `plan_index` the whole parameter mapping by design
  (adapters derive index settings from it), but these three validated it
  against an index-only allowlist, so the first run of such a request — the
  one that builds the index — failed with "unsupported … index parameters"
  while every rerun with the cached index succeeded. Unknown keys are still
  rejected, now as "unsupported BWA parameters" / "unsupported skani
  parameters". Found while wiring bwa-mem2 into gside's read screening.

### Security
- Numeric and enumerated adapter params are type- and range-checked before
  planning (`NumericParam` / `check_numeric_params` / `check_pattern_param`
  in `gseek.adapters.base`), so an option-like value such as
  `"--no-self-hits"` raises `UnsupportedFeatureError` instead of reaching the
  tool's argv: DIAMOND `evalue`/`max_targets`/`min_identity`/`query_cover`;
  BLAST `evalue`/`max_targets`/`min_identity`/`culling_limit`/`max_hsps`/
  `qcov_hsp_perc`/`word_size`/`strand`/`dust`/`seg`; BWA/BWA-MEM2 value
  params, `algorithm`, `block_size`, `x`, and `H` (must start with `@`; a
  bare path would make bwa read that file into the header); Bowtie 2
  `score_min`; MUMmer `min_cluster`/`min_match`; mash
  `k`/`sketch_size`/`seed`/`max_distance`; sourmash
  `k`/`scaled`/`threshold`/`threshold_bp`/`num_results`; minimap2
  `k`/`w`/`f`/`g`/`G`/`A`/`B`/`O`/`E`/`z`/`s`/`N`/`p`/`m`/`n`/`r`/`e`/`U`/`K`/`I`
  and the `cigar`/`md`/`eqx`/`H` switches; KMA `k`/`m`/`min_length` and the
  `hc`/`orf`/`cds` switches; skani
  `min_af`/`both_min_af`/`num_results`/`compression_factor`/
  `marker_compression` and the `detailed`/`ci`/`short_header` switches.
  Values must be real JSON numbers (`--param k=21`, not `k="21"`); BWA
  `block_size` and minimap2 size options also take a `K`/`M`/`G`-suffixed
  string (`"10M"`), and minimap2 pair options take `"6,26"`.

- **`ispcr` primer limits**: `PrimerPair` (and so `read_primers`) rejects
  primers longer than 100 nt (`MAX_PRIMER_LENGTH`) or with fewer than half
  A/C/G/T bases, and caps `max_mismatches` at a quarter of the shorter primer
  (minimum 2) and `max_edits` at that and 5 (`MAX_PRIMER_EDITS`); `ispcr`
  checks run-wide budgets before scanning. A crafted primer table (e.g. a
  100,000 nt or all-`N` primer) could otherwise stall a scan for hours.
- The gapped pass verifies each candidate with one banded, early-abandoning
  edit-distance matrix instead of one full matrix per span (same results).
- Both tightenings reject input that earlier releases accepted — over-long or
  mostly degenerate primers, budgets above the caps, and numeric parameters
  passed as strings or option-like values. Results are unchanged for every
  input that remains valid, and the gapped `ispcr` pass got faster (a 100 nt
  primer with `max_edits=5` on a 100 kb genome: 68 s -> 0.2 s).

## [0.10.6] - 2026-12-04

### Added
- **`bwa-mem2` backend**: the BWA-MEM drop-in accelerator as a BWA variant
  (`BwaMem2Adapter(BwaAdapter)`): identical planner, params and SAM parsing,
  its own binary probe (`bwa-mem2 version` ends in a bare `2.2.1` line) and
  index namespace (`.0123/.amb/.ann/.bwt.2bit.64/.pac`, no `.sa`/`.bwt`).
  `BwaAdapter` now exposes `binary` / `index_artifacts` class attributes
  instead of module constants (BWA behaviour unchanged).
- **minimap2 SAM output**: `params={"output_format": "sam"}` adds
  `-a --sam-hit-only` and routes stdout through the shared SAM parser
  (`sam_nm` identity, `tp`/`ms`/`cm`/`de`/`rl` tags carried,
  `tp:A:P` + `SA` supplementary rows with hard clips handled). PAF remains the
  default; a real-tool test asserts PAF and SAM agree on coordinates,
  strand, identity and MAPQ for every record.
- **`bowtie2` backend** (Bowtie 2 >= 2.3): the classic BWA-MEM counterpart.
  `bowtie2-build` index (six `.bt2` artifacts, content-only key), `bowtie2
  -x` with `-U` or native paired `-1/-2`, `--no-unal`, and params `preset`
  (the eight sensitivity presets; `*-local` switch to local alignment),
  `secondary="all"` (+ optional `max_hits`, which emits `-k`, the only way
  Bowtie 2 reports secondary alignments) and `score_min`. Records come from
  gseek's shared SAM parser with Bowtie 2's extra `XM`/`XO`/`XG`/`YS`/`YT`
  tags carried; `AS:i:0` is a perfect end-to-end match (Bowtie 2 scores are
  non-positive), so identity stays `NM`-based and comparable with BWA.
- **Shared SAM parser** (`gseek.adapters.base.parse_sam_alignments`): the
  FLAG/CIGAR/clip-coordinate/identity logic moved out of the BWA adapter so
  BWA and Bowtie 2 normalize through one implementation (BWA behaviour is
  unchanged); adapters pass their carried tag set.
- **`fastani` backend** (FastANI >= 1.3): whole-genome ANI, the reference
  implementation other ANI tools approximate. Alignment-free with no index;
  one query/reference uses `-q`/`-r`, several use `--ql`/`--rl` list files,
  and each reported pair becomes a `DistanceRecord` (`ani`, `aligned_fraction`
  = matches / total fragments, `fastani_ani` metric with the raw counts and
  paths as tags). Pairs under FastANI's 80% ANI floor are a 0-byte result —
  an empty `DistanceResult`, not an error. `kmer` (<= 16), `frag_len`,
  `min_fraction` and `max_ratio_diff` are exposed as params; same-basename
  genomes are rejected up front because their rows would be
  indistinguishable. Real-tool fixtures (all-vs-all, CRLF, empty) and
  integration tests (replay, determinism, distant pair) included.
- **`diamond` backend** (DIAMOND >= 2.1): `blastp` (protein query) and
  `blastx` (translated DNA query) against a content-addressed `diamond
  makedb` protein database, a consumer-owned `.dmnd` via `params={"db": ...}`,
  or a workspace-built database under `index="none"`. Output is the BLAST
  outfmt-6 layout plus `gaps`, so match counts are exact; sensitivity levels
  (`fast` … `ultra-sensitive`), `evalue`, `max_targets`, `min_identity`
  (`--id`) and `query_cover` are exposed as params. Records carry
  `identity_method=diamond_pident`; blastx keeps nucleotide query and
  amino-acid target coordinates as DIAMOND reports them. Real-tool fixtures
  (blastp, blastx, gapped, CRLF, empty) and integration tests included.
- **Pairwise alignment (`gseek.pairwise`)** — an Edlib-style aligner with no
  external tool: `edit_distance` (Myers' bit-vector, any pattern length),
  `pairwise_align` in three modes — `global` (Needleman-Wunsch, unit-cost
  edits), `infix` (semi-global: the query in full inside the target, every
  non-overlapping site within `max_edits`), `local` (Smith-Waterman with
  `match`/`mismatch`/`gap` scores) — and `pairwise_fasta` for one query against
  every record of a FASTA. Results are `AlignmentRecord`s with a CIGAR
  (SAM conventions, gaps left-aligned inside repeats), gapped
  `query_aligned`/`target_aligned`, and `edit_distance`/`score` tags under the
  new `gseek.pairwise/1` document. CIGARs come from a traceback DP banded to
  the edit distance; `gseek pairwise` CLI with `table|json|tsv` output;
  `pairwise_backend()` reports `python` or `rust`.

### Added
- Docs: `SECURITY_MODEL.md`, the threat model (trust boundaries, components,
  entry points, assets, attacker profiles, existing controls, open questions),
  linked from `README.md` and `README.zh.md`.

### Changed
- Docs: security model corrections — bzip2 is listed alongside gzip/xz,
  option injection is attributed to the adapter parameter allowlists (argv
  alone is not a mitigation), and the public API and environment lists name
  `iter_align`, `find`, `ispcr_many` and `GSEEK_TOOL_HASH`.

## [0.10.5] - 2026-11-09

### Added
- **in-silico PCR (`gseek.ispcr`)** — primer pairs in, amplicons out, with no
  external tool and no index: pure-stdlib seed-and-verify matching (forward
  primer on one strand, reverse primer's reverse complement downstream, inside
  the pair's product-size window). Both strands are searched, coordinates are
  0-based half-open on the forward strand, mismatches are counted per primer,
  IUPAC codes in a primer expand while an ambiguity code in the target counts
  as a mismatch, and products never span contigs. New `gseek.ispcr/1` result
  document and `gseek.primers/1` primer-set document; `gseek ispcr` CLI
  (`--format table|tsv|json`); `read_primers`, `ispcr`, `ispcr_many`,
  `positive_pairs`.
- **isPCR indel tolerance** — `max_edits` (run-level and per pair) adds a gapped
  pass: 6 nt seeds with shifted candidates verified by a banded unit-cost edit
  distance, reporting the substitution/insertion/deletion mix and the subject
  span each primer consumed (so the product size moves with the indel). The pass
  runs only when the substitution scan finds nothing, and `0` — the default —
  keeps the substitution-only behaviour byte for byte.
- **Optional Rust accelerator (`rust/ispcr`, `gseek-ispcr-fast`)** — a q-gram
  index (q = 8) built once per contig plus a banded edit-distance verifier,
  imported as `gseek._ispcr_fast` when installed and skipped otherwise: 7 primer
  pairs drop from 263 ms to 20 ms per 1.7 Mb genome (30 pairs: 1130 → 22 ms).
  `gseek.ispcr_backend()` reports which engine is in use.

## [0.10.4] - 2026-11-02

### Security
- Hardened the content-addressed index cache against symlink traversal and
  non-SHA cache keys; cache directories/files are created private (`0700` /
  `0600`) and publish/gc refuse paths outside the cache root.
- Manifest verification now recomputes `recipe_hash`, rejects empty
  input/target lists, and `replay --check` fails closed on a missing
  `result_hash` or any verification issue. `verify`/`replay` accept
  `strict_paths=True` (CLI `--strict-paths`) to confine resolved paths to the
  manifest base directory.
- Precomputed `query_refs`/`target_refs` must now resolve to the same paths as
  the request, preventing a stale or forged ref from redirecting the target
  set.
- Run manifests are written with private permissions; CI Actions are pinned to
  commit SHAs and the docs build no longer receives Pages OIDC/write
  permissions.
- `Executor.run()` now drains stdout/stderr through bounded capture threads and
  exposes `stdout_truncated`/`stderr_truncated`; streamed stdout has a per-line
  limit. Compressed inputs have a decompression budget, manifest reads and
  sketch-tree walks have size/entry limits, and absurd thread counts are
  rejected.
- Index publishes record artifact sizes/SHA-256 in `index.json`; cache lookup
  checks sizes by default and supports opt-in full re-hashing via
  `GSEEK_INDEX_VERIFY=1`/`full` or `IndexStore(verify_artifacts=True)`.
- Index use now holds a refreshed in-use lease; GC/rebuild skip leased entries
  and re-check the directory identity before deletion.
- Tool binary SHA-256 is opt-in (`GSEEK_TOOL_HASH=1` or
  `ToolResolver(hash_tools=True)`), persisted in a per-user cache, and included
  in recipe/index keys when enabled.
- Input paths, sequence IDs, and BWA read groups reject control characters;
  `to_tsv` escapes tabs/newlines. `verify_inputs=True` optionally re-hashes
  refs after a run and rejects inputs that changed mid-flight.

## [0.10.3] - 2026-10-31

### Added
- `gseek.iter_align(...)` yields normalized alignment records as the
  adapter parses them, without materializing an `AlignmentResult`, stats, or
  manifest. Closing the iterator releases the child process/workspace; this is
  the low-memory path for large PAF/BLAST result sets. It does not hash query
  files and hashes targets only when a content-addressed index needs a key;
  `prepare_refs=True` restores eager ref preparation for custom adapters.
- `gseek.align_many(queries=[...], target=...)` merges single-end FASTA query
  files into one backend invocation and restores the original query ids. This
  amortizes target hashing, index lookup/loading, workspace setup, and process
  startup across many small queries. It intentionally does not write a
  manifest because the merged query file is temporary. `annotate_batch=True`
  tags every record with its input `batch_index` for per-file consumers.
  `query_refs` supplies precomputed input refs; `compute_inputs=False` skips
  query-file hashing entirely; `sort_records=False` keeps parser order for
  consumers that immediately re-sort or aggregate.
- `gseek.align(..., query_refs=..., target_refs=...)` accepts precomputed
  `InputRef` tuples, so consumers that run many queries against one target
  hash the database once instead of on every call. The public API now exposes
  the runner's precomputed-ref hook.
- BLAST `params={"db": "<prefix>"}` consumes a consumer-owned BLAST database
  with `index="none"`, skipping gseek's index build/cache and running blastn
  directly against the existing `-db` prefix. Passing both `db` and a gseek
  index is a typed `UnsupportedFeatureError`.

### Changed
- `AlignmentResult`/`DistanceResult` canonical ordering now sorts by the cheap
  structural key first and serializes canonical JSON only for tied rows. A
  100k-record result no longer builds a payload string per record, and
  `AlignmentResult(sort_records=False)` and `align(..., sort_records=False)`
  give consumers a parser-order opt-out. `iter_align` also skips query hashing
  and hashes the target only when a content-addressed index needs its key.
- Docs site: top-tab navigation with page content on the left and the
  right-hand TOC, matching gmlst/gside; Getting Started, Usage, and Reference
  now have bilingual landing pages that link their child pages. Chinese tab
  labels are translated.
- Docs content: English and Chinese pages now share the same section
  structure, API reference, quickstart, CLI, and error-model content.
- Docs homepage: new hero, feature cards, backend matrix, install and first-call
  examples, and ecosystem links.
- Docs diagrams: architecture, run pipeline, and request flow are rendered from
  the Graphviz sources in `dev/diagrams/` instead of ASCII art.

### Fixed
- `AlignmentRecord`/`DistanceRecord` canonical payload caches are now
  `init=False`, so `dataclasses.replace()` (used by `align_many` to restore
  query ids and add `batch_index`) cannot retain a payload describing the old
  fields in `stable_key()`/`result_hash()`.
- CLI: removed the redundant ``version`` subcommand (``--version``/``-V``
  is the only way to print the version).
- CLI: ``backends``, ``doctor``, and ``index list`` render bordered Unicode
  tables (``┌─┬─┐ / ├─┼─┤ / └─┴─┘``) for visual consistency with
  gmlst/gside/gspec output; ``--json`` output is unchanged.
- CLI: bare ``gseek`` now prints help and exits 0 instead of a bare
  argparse error; subcommands with missing required arguments print the
  full help before the error line.
- CLI: ``-V`` is a short alias for ``--version``.
- CLI: commonly used flags now have short forms: ``-b`` (backend),
  ``-q`` (query), ``-t`` (target), ``-r`` (reference), ``-j`` (threads),
  ``-p`` (preset), ``-P`` (param), ``-i`` (index), ``-m`` (manifest),
  ``-k`` (query-kind), ``-K`` (keep-work), ``-e``
  (external-reference), ``-c`` (check), ``-d`` (base-dir).

## [0.10.2] - 2026-10-26

### Added
- New `sylph` backend (v1.x): `sylph sketch` (reads) + `sylph profile`
  against a pre-built `.syldb`/`.syl2db` reference (external_reference) or a
  gseek-planned reference sketch. Records normalize into `DistanceRecord`
  (ANI, coverage, containment from `Containment_ind`), with abundance columns
  preserved as tags. Deterministic sketch output names (`<file>.sylsp`,
  `<R1>.paired.sylsp`) make the two/three-command plan fully static.
- ADR 0003: backend existence is decided by record-model fit. sylph joins
  the sketch family; kraken2/bracken stay consumer-side until a second
  composition-semantics tool justifies a `gseek.profile/1` family.

## [0.10.1] - 2026-10-26

### Added
- `AlignmentResult.from_dict` / `DistanceResult.from_dict` /
  `AlignmentStats.from_dict` / `DistanceStats.from_dict`: the
  `gseek.alignment/1` and `gseek.distance/1` documents written by the CLI can
  now be read back by the library itself (schema-checked, record-validated),
  closing the round-trip gap; `hash_and_count` and `placement_counts` are also
  public now.

### Fixed
- `merge_fasta(on_duplicate="prefix")` disambiguates same-stem sources
  (`dir1/ref.fa` + `dir2/ref.fa`) with deterministic `_2` suffixes instead of
  a spurious DuplicateIdError.
- Staging directories record a boot_id/pid/starttime owner identity, so pid
  reuse can no longer keep crashed-build garbage alive forever.
- `align(preset=..., params={"preset": ...})` with conflicting values raises
  `ConfigError` instead of silently overriding; unknown index policies raise
  `ConfigError` instead of a bare `ValueError`.
- `Executor.with_tool_paths` no longer shadows tool paths the caller bound
  explicitly on their own executor.
- RunManifest params/env/extra and result params are copied on construction:
  mutating the caller's dicts no longer drifts recorded provenance.
- `gseek manifest verify` parses the manifest file once instead of twice.

### Changed
- BLAST probing is lazy in runs: the runner probes only the required
  tools (blastn/makeblastdb); task binaries are probed on demand by
  `validate_tools` (which now receives the resolver and may return
  `{binary: path}` executor bindings). `gseek doctor` keeps probing the
  full suite. Fresh-process marker calls through gside drop from ~1.7x
  to ~1.27x of legacy.
- `BaseAdapter.probe` accepts `include_optional=False`; custom probe
  overrides should accept the new keyword.
- mash rejects same-basename reference files at plan time with an
  actionable `InputError` (their rows would be indistinguishable once
  sketched; external pre-built sketches are exempt).
- Documented the intentional cross-backend policies in
  dev/adapter-matrix.md: duplicate target-ID policy per backend (§0.6,
  with a hint in `DuplicateIdError`) and `query_id` derivation semantics
  (§0.7, per-sequence defline vs per-file stem/name).
- Performance (round 2): minimap2 selects tag fields in one pass (no full
  tag dict per row); sourmash drops per-row `Path()` construction and hoists
  the query fallback name; `to_tsv` reads record attributes directly instead
  of building the 30-key dict per row; `to_jsonl` merges the row type into
  the fresh `to_dict()` result; `input_refs` hashes multiple files
  concurrently (GIL-releasing hashlib updates); `best_per_query_target`
  caches the incumbent quality key; `iter_data_lines` fast-paths a single
  skip prefix; coverage derivation avoids redundant Interval construction;
  `AlignmentResult`/`DistanceResult` skip re-sorting already-canonical input
  (keys computed once). `iter_data_lines` documents the single-result-file
  line-number contract.
- Fixed a regression introduced by the single-traversal change:
  `directory_size` had been reimplemented on top of `_tree_digest_and_size`,
  so size-only callers (external-reference validation, gside's bridge)
  silently paid a full tree hash (+40ms per call on a 127MB sketch panel).
  It is stat-only again; `_tree_digest_and_size` remains the single-pass
  path for callers that need both digest and size, and a regression test
  asserts `directory_size` never hashes file contents.
- Performance: `input_ref` hashes and counts uncompressed FASTA in one pass
  (`hash_and_count`; ~45% faster on large references, exact same outputs);
  replay hashes every input exactly once (verify shares the freshly computed
  refs via `verify_manifest(prefetched=...)` and the runner accepts
  precomputed `query_refs`/`target_refs`); `parse_cigar` is single-pass with
  no per-operation list (long-CIGAR records ~27% faster, identical stats);
  sketch directories are traversed once for both digest and size.

- mash screen no longer truncates reference IDs at `/`: the screen column is
  a sketch defline, not a path (`Path().name` turned
  `"...plasmid/pO157"` into `"pO157"`).
- Replay now restores the recorded `index_policy` (a `--index none` run
  replays in subject mode); manifests record it in `extra`.
- `IndexStore.lock` re-validates the lock file inode after acquiring the
  flock, closing the GC-unlink race where a waiter on an orphaned inode and a
  new opener could both "hold" the lock.
- GC no longer deletes indexes with a fresh in-use lease (`mark_in_use`
  heartbeat; runner refreshes it for every run) — concurrent pipelines cannot
  lose an index out from under an external tool.
- The index-build lock timeout is configurable via
  `GSEEK_INDEX_LOCK_TIMEOUT` (default remains 300s).
- Truncated/corrupt gzip/xz inputs raise `ParseError` with the path instead
  of a bare `EOFError`/`LZMAError`; non-UTF-8 input likewise.
- Records reject intervals beyond the declared sequence length
  (`query_end > query_length`) instead of silently deriving coverage > 1.0.
- Adapter parsers reject non-finite floats (`inf`/`nan`) with a contextual
  `ParseError` (path/line) instead of an unlocalized model `InputError`;
  KMA's `int(float(...))` overflow is caught too.
- A parse failure mid-stream now still audits the streamed command (and any
  leading commands) in the failed-run manifest.
- `gseek --param x=NaN` fails fast with `UsageError` instead of a bare
  `ValueError` from canonical JSON deep in the run.
- Atomic writes fsync the parent directory after rename and apply the user's
  umask (mkstemp's 0600 leaked onto published files); merge_fasta suppresses
  secondary close failures so ENOSPC cleanup cannot mask the real error.
- `expand_fasta_paths(sort=False)` actually preserves caller order now;
  merge_fasta no longer re-sorts/re-resolves an already-expanded list.
- `Interval.from_dict` rejects floats/bools/missing keys with `ParseError`
  instead of silently truncating or raising `KeyError`.
- `to_jsonable` rejects set elements whose `repr` embeds a memory address
  (they would silently make recipe_hash process-dependent).
- summarize_by_target/query use the largest observed length when a group has
  conflicting lengths, instead of depending on sort position.
- `AlignmentRecord.from_dict` no longer coerces `is_primary: "false"` to
  `True` (string bools rejected); record `tags` are immutable
  (`MappingProxyType`) after construction.
- bwa parsing skips blank lines (consistent with every other adapter) and
  filters secondary/filtered-target rows before CIGAR and tags parsing.

### Changed
- Performance: the default `ToolResolver` is a process-level singleton
  (~240ms of per-call re-probing eliminated for the BLAST suite); record
  canonical JSON payloads are cached, making repeated sorts and result
  hashing ~10x cheaper; `result_hash` streams per-record payloads with
  byte-identical output; targets skip record counting when
  `record_manifest=False`; the CLI streams JSON output instead of building
  the full indented document in memory; mash hoists per-row `Path` work out
  of parse loops.
- `AlignmentRecord`/`DistanceRecord` expose `canonical_payload()` (cached
  canonical JSON used by stable_key and result hashing).

## [0.10.0] - 2026-10-25

### Fixed
- `skani dist` (no index) with multiple query files silently treated the extra
  queries as references; it now raises `UnsupportedFeatureError` (indexed
  `search` mode still accepts multiple queries).
- BLAST parsing no longer guesses the `sseq` column from the field count: an
  unescaped tab in `stitle` could leak title text into `target_aligned` when
  `sseq` was not requested. The layout now follows `params={"sseq": ...}`.
- `sourmash search`/`gather` with zero matches write a 0-byte CSV (exit 0);
  this is now parsed as an empty result instead of raising `ParseError`.
- `run_distance` now raises `ParseError` when a distance adapter yields
  non-`DistanceRecord` values instead of silently dropping them (matching the
  alignment branch).
- A corrupted index-cache manifest (non-iterable or absolute-path artifact
  patterns) no longer crashes `IndexStore.lookup` with
  `NotImplementedError`/`TypeError`; it degrades to a cache miss.
- `Executor.run` now kills and reaps the child when `communicate()` fails for
  a non-timeout reason (decode errors, interrupts) instead of leaking an
  orphaned process.
- Streaming commands whose child closes stdout early but keeps finalizing are
  no longer SIGKILLed into a bogus exit code -9; `close()` waits a grace
  period before killing.
- `AlignmentRecord`/`DistanceRecord` reject NaN/Infinity float fields with
  `InputError` at construction instead of crashing canonical-JSON hashing
  later.
- BWA supplementary records with hard-clipped CIGARs (`5H50M15H`) now report
  `query_length` and query coordinates in the original read's coordinate
  system (offset by hard clips, both strands).
- minimap2 PAF rows carrying an `SA` tag now set `is_supplementary` (mirroring
  bwa's SAM `0x800` semantics).
- `merge_fasta` raises typed `InputError` (invalid width / unknown duplicate
  policy) and `views.to_tsv` raises typed `UsageError` for unknown columns,
  instead of bare `ValueError`s.
- `Executor.run`/`stream` decode child output with explicit
  `encoding="utf-8", errors="replace"`: invalid UTF-8 from a tool no longer
  crashes the parent (and orphaned the child) under non-coerced locales.
- `stream()` rejects `stdin` plans before slurping the stdin file, and a
  failure between `Popen` and `start()` (for example an unwritable stderr
  parent) now reaps the child instead of orphaning it; the `_kill` fallback
  no longer leaks `PermissionError` from cleanup paths.
- Stderr files redirected to disk are read as a bounded tail instead of
  loading the whole file before truncating.
- `IndexStore.gc` now also collects stale `.staging-*` directories from
  crashed builds (dead pid in the name) and removes the `.lock` file of every
  index it deletes instead of letting them accumulate.
- `IndexStore.lock` rejects keys that would escape the adapter cache
  directory, matching `path_for`.
- `RunWorkspace.path`/`PlanContext.path` reject absolute or `..` parts that
  would silently escape the workspace.
- `run_alignment`/`run_distance` validate `manifest_path`/`record_manifest`
  up front: config errors fail before any probe, index build, or command.
- Failed runs now leave an audit trail: when a run fails mid-flight the
  manifest is still written with `status=failed`, a `RUN_FAILED` issue, and
  the commands that actually executed (including the failing one).
- The published index manifest now records the exact params/tool versions the
  cache key was hashed from, instead of raw request params.
- `verify` reports an unreadable sketch directory as a `*_UNREADABLE` issue
  instead of crashing.
- `mash screen` with multiple query files is rejected (rows cannot be
  attributed); with `external_reference`, `k`/`sketch_size` tags are marked
  `unknown` instead of recording unverified request values.
- BLAST task binaries are gated per request via the new
  `BaseAdapter.validate_tools` hook: a missing or outdated optional binary
  (e.g. `blastx`, or `blastx-fast` needing BLAST+ >= 2.11) fails fast with an
  actionable error instead of at subprocess spawn.
- MUMmer's strict probe classifies missing vs broken `nucmer` structurally
  (path present) instead of sniffing words like "version" in the error text.
- `sourmash`/`kma` parsers reject a supplied `stream` explicitly instead of
  silently ignoring it; BWA rejects `algorithm` values that name alignment
  algorithms (`aln`/`bwasw`/`mem`) — it selects the index construction method.
- `Interval`, `FileRef`, `InputRef`, and `Issue` raise typed `InputError`
  instead of bare `ValueError`; `CommandRecord.from_dict` rejects unknown
  phases with `ManifestError`.
- Record `tags` (NM/identity_method provenance) now participate in record
  equality, consistent with `stable_key`; hashing still excludes them.
- `to_jsonable` decodes stray `bytes` values instead of crashing canonical
  JSON.

### Changed
- Shared adapter helpers `result_lines`/`float_or_none` moved to
  `gseek.adapters.base`, replacing five and three duplicated private copies
  across adapters; `float_or_none` also drops non-finite tool values.
- `gseek.execution` is now a package (`command`/`executor`/`tools`/`workspace`
  modules) and `gseek.model.alignment` is split into
  `alignment_record` + `alignment`; all public import paths are unchanged.
- `ParseContext.request` is typed as `AlignRequest | DistanceRequest`;
  parsers narrow explicitly instead of `type: ignore`.
- `gseek.index.directory_size` renamed to `tree_size` to stop shadowing the
  strict `provenance.directory_size`.
- Removed the unused public helpers `gseek.errors.fail` and
  `gseek.adapters.base.reverse_complement` (no callers in gseek or consumers).

## [0.9.2] - 2026-10-25

### Added
- BLAST records optionally request `sseq` (`params={"sseq": True}`) and expose
  it as `AlignmentRecord.target_aligned`; default output is unchanged.
- minimap2 accepts `-e` and `-U` alignment flags (needed by gmlst speed profiles).

### Fixed
- KMA index parameter validation accepts the alignment-only `mem_mode` flag.

## [0.9.1] - 2026-10-25

### Added

- `gseek.compat`: shared `legacy`/`gseek`/`shadow` switch with shadow
  comparison, logging, and legacy fallback. Consumers keep their own legacy
  implementations; the module only removes duplicated selector/shadow code.

## [0.9.0] - 2026-10-25

### Changed

- With `record_manifest=False`, gseek now skips query record counting. Counting
  millions of FASTQ records only served manifest provenance and made gspec reads
  screening materially slower than the legacy path.

## [0.8.1] - 2026-10-25

### Fixed

- minimap2 target materialization now also allows duplicate subject IDs. VFDB
  reads screening failed before this; the BLAST fix in 0.8.0 covered only the
  BLAST index path.

## [0.8.0] - 2026-10-25

### Fixed

- BLAST target materialization now allows duplicate subject IDs. VFDB contains
  16 repeated IDs with distinct sequences; legacy BLAST databases accept them,
  and rejecting them broke a real consumer (gspec).

## [0.7.0] - 2026-10-25

### Added

- BLAST `blastx-fast` task support (gspec uses this faster protein task).

## [0.6.0] - 2026-10-24

### Added

- `record_manifest=False` on `gseek.align()` / `gseek.distance()`: skip run
  manifest construction and canonical result hashing for latency-sensitive
  consumers that do not need provenance. Default remains `True`; specifying a
  manifest path with `record_manifest=False` is rejected.

## [0.5.0] - 2026-10-24

### Added

- `external_sha256` / `external_size` on `DistanceRequest` and
  `gseek.distance()`: callers can pass a pre-computed reference digest and
  skip re-hashing large external databases. Replay reuses the digest recorded
  in the manifest.
- mash fast path: external reference + FASTA query + default sketch parameters
  runs `mash dist <ref> <query.fa>` directly, avoiding an extra query sketch
  subprocess.

## [0.4.0] - 2026-10-24

### Added

- skani external database directories. `gseek.distance(backend="skani",
  external_reference=True)` accepts a pre-built `skani sketch -o db` directory
  and runs `skani search -d <db> <query>`. Directory references reuse the
  deterministic tree hash, manifest verify, and replay support.

## [0.3.1] - 2026-10-24

### Fixed

- Refresh the PyPI README metadata to reflect that 0.3.x is published and to
  install `gseek==0.3.1`. No package code or API changes.

## [0.3.0] - 2026-10-24

### Added

- Directory external references for sourmash rocksdb databases. `gseek.distance(
  ..., external_reference=True)` now accepts a directory as well as a single
  `.msh`/`.sig`/`.zip` file.
- Deterministic directory tree hashing (`sha256_tree`): sorted relative paths,
  entry type, and regular-file content. Manifest `verify` and `replay` handle
  directory references; symlinks inside the tree are rejected.

## [0.2.0] - 2026-10-24

### Added

- **First PyPI release.**
- `gseek.distance(..., external_reference=True)` for pre-built distance
  artifacts: mash `.msh` and sourmash `.sig`/`.zip` are consumed directly,
  without index construction or reference re-sketching. External artifacts are
  recorded as `InputKind.SKETCH`; replay re-passes the flag.
- mash `reads=True` params append `-m 2 -r` to the query sketch for
  error-filtered FASTQ distance.
- sourmash gather/search parse `query_name` per row and expose
  `reference_name`, `reference_md5`, and `f_unique_weighted` tags.
- `gseek distance --external-reference` exposes the pre-built-artifact path in
  the CLI.
- `gseek --error-format {json,text}`; JSON remains the default for automation,
  text is available for humans.
- User-facing docs: `docs/index.md`, `docs/quickstart.md`, `docs/cli.md`,
  `docs/errors.md`, plus a relative-link regression test.
- `AGENTS.md`: mandatory TDD workflow, architecture boundaries, MUMmer4 policy.
- `CONTRIBUTING.md`, `CHANGELOG.md`, `.editorconfig`, `.pre-commit-config.yaml`.
- ADR-0001: target MUMmer **4.x**, not MUMmer3.
- ADR-0002: rename from `gcore` to `gseek`.
- Project identity tests (`tests/test_project_identity.py`) written before the
  rename, covering import name, schemas, env vars, and CLI.
- **M1 adapters**:
  - BLAST+ `blastn` adapter with `makeblastdb` target indexes, outfmt-6
    streaming parser, reverse-strand coordinates, gap accounting, target
    filtering, and `index_policy=none` subject mode.
  - minimap2 adapter with explicit presets, PAF streaming parser, FASTA/FASTQ,
    paired reads, primary/secondary filtering, `cg`-based gap counts, and
    target indexes.
  - Built-in adapter registry (`gseek.backends()` now lists `blast` and
    `minimap2`).
  - Prefix index entries (e.g. BLAST `targets` backed by `targets.nhr`) in
    `IndexStore`.
- **M2 adapters**:
  - KMA adapter with `kma index` target databases, `.res` parsing (no
    coordinates), assembly/FASTQ/paired modes, depth, and template-level
    identity/coverage.
  - MUMmer4 `nucmer` + `show-coords -rcl -T` adapter, multi-step execution,
    reverse-strand coordinates, no persistent index, and explicit MUMmer4
    version gate.
  - Built-in registry now lists `blast`, `minimap2`, `kma`, and `mummer`.
- **M3 adapters**:
  - BWA-MEM adapter with `bwa index` target prefixes, SAM/CIGAR streaming,
    reverse-strand query intervals, soft-clip accounting, paired reads, and
    secondary/supplementary flags.
  - mash adapter with `mash sketch`, `mash dist`, and reads `screen` mode;
    MinHash distance/containment records.
  - sourmash adapter with DNA sketches, `sourmash search` CSV, and
    Jaccard/containment semantics.
  - CIGAR helper now tracks leading/trailing soft and hard clips.
- **M4 features**:
  - BLAST protein tasks: `blastp`, `blastx`, `tblastn`, `tblastx`, with
    protein/nucleotide `makeblastdb` selection and SEG defaults.
  - sourmash `gather` mode with `--threshold-bp` and gather CSV parsing.
  - skani ANI adapter with sketch/search databases, ANI and aligned-fraction
    records.
  - Safe `gseek.replay` / `gseek replay` with `result_hash` in run manifests;
    replay never executes recorded argv.
- Unit/contract tests for all eight adapters, plus real-tool integration tests
  for index reuse, manifest verification, FASTQ mapping, thread invariance,
  KMA paired reads, MUMmer reverse-strand hits, BWA paired reads, mash
  dist/screen, sourmash search/gather, skani ANI, and manifest replay.

### Changed

- **Renamed the project from `gcore` to `gseek`.** PyPI's `gcore` is already
  owned by the Gcore Python API. Distribution, import package, CLI, environment
  variables (`GSEEK_*`), schemas (`gseek.*`), and plugin entry point group are
  now all `gseek`.
- `GcoreError` → `GseekError`.

### Fixed

- `result_hash` is now computed over a canonical total order, so multi-record
  `replay --check` no longer depends on parser or tool output order.
- `index_policy=rebuild` now actually replaces the published index; the cache
  layer gained `publish(replace=...)` and returns `cache_hit=False` after a
  rebuild.
- Tool paths resolved by `ToolResolver` (`overrides`, `GSEEK_<BINARY>`,
  `extra_paths`, `GSEEK_PATH_PREPEND`) are bound into `Executor` and used for
  execution; manifest commands now record the absolute executable.
- Index-only parameters (KMA `-k`, BWA `-a/-b`, skani `-c/-m`) are accepted by
  the alignment/distance planners and no longer make end-to-end runs fail.
- Manifests record absolute input/target paths; `verify` resolves legacy
  relative paths against the manifest directory, matching `replay`.
- Corrupt `index.json` values (for example a JSON array) are treated as cache
  misses; `IndexStore(enabled=False)` rejects writes and Runner skips indexing.
- Probe caching now keys on resolved path/pattern/min_version/role, re-raises
  cached missing tools under `strict=True`, and does not raise for optional
  outdated tools. `BaseAdapter` distinguishes `ToolNotFoundError` from
  `ToolVersionError` and forwards `ToolRequirement.hint`.
- BLAST always passes `-task` where supported (not `tblastx`), so `blastn` is
  no longer silently megablast; protein tasks reject `-perc_identity`.
- minimap2 identity prefers `NM` (`paf_nm`) and falls back to `nmatch/alen`
  (`paf_matches`); records expose `identity_from_nm`, `identity_from_matches`,
  and `identity_nmatch_nm` parity views.
- JSON/TSV and ingestion fixes: deterministic set serialization, truthful
  JSONL footer status, coordinate-less records preserved by
  `deduplicate_intervals`, strict FASTQ record counting, streamed stderr
  capped during drain, and executor-based manifest environment capture.
- CI integration now installs `skani` and runs nightly in addition to manual
  dispatch.
- Added `external_reference=True` to `gseek.distance()`: mash/sourmash
  adapters can consume pre-built `.msh`/`.sig`/`.zip` artifacts without
  indexing or re-sketching references. External artifacts are recorded as
  `InputKind.SKETCH` and replay re-passes the flag.
- Added real-tool golden fixtures under `tests/fixtures/`, field/formula parity
  tests for gside/gspec/gmlst, and an 8-backend real replay matrix. Sourmash
  reference IDs now fall back from signature name to a genome-like filename to
  the unique `md5`, so references inside one combined `.sig` no longer collide.

## [0.1.0] - 2026-10-22

### Added

- Project foundation:
  - `gseek.model`: `AlignmentRecord`, `AlignmentResult`, `DistanceResult`,
    `RunManifest`, `IndexRef`, `CommandRecord`.
  - `gseek.execution`: deterministic subprocess execution, timeouts, streaming,
    stderr draining, tool resolution/version probing.
  - `gseek.index`: content-addressed index cache, file locks, staging + atomic
    publish, GC.
  - `gseek.provenance`: SHA-256, canonical JSON, recipe hash, manifest
    read/write/verify.
  - `gseek.adapter`, `gseek.registry`, `gseek.runner`: adapter protocol,
    registry, end-to-end orchestration.
  - `gseek.api` and `gseek` CLI: align/distance/backends/doctor/index/manifest.
- Documentation:
  - `docs/api.md`
  - `dev/development-plan.md`
  - `dev/research.md`
  - `dev/adapter-matrix.md`
  - `dev/compatibility.md`
- 250 unit/contract tests + 21 integration tests; 88% coverage; ruff + pyright clean.
- MIT license, pixi environment, GitHub Actions CI.

### Notes

- M1–M4 adapter features (including protein BLAST, gather, skani, replay)
  are implemented. Consumer migration/parity is still pending.
