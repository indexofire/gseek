# AGENTS.md

This file is for AI agents and human contributors working in this repository.
It defines **non-negotiable engineering contracts**. Before starting any task,
read:

1. `README.md`
2. `docs/api.md`
3. `dev/development-plan.md`
4. `dev/adapter-matrix.md`
5. `dev/compatibility.md`
6. ADRs under `dev/decisions/`

## 1. Project Identity

| Item | Value |
| --- | --- |
| Project name | **gseek** |
| Import package | `gseek` |
| PyPI distribution | `gseek` |
| CLI | `gseek` |
| Python | `>=3.12` |
| Runtime dependencies | **Zero** (stdlib only; optional Rust extension bundled in wheels) |
| Former project name | `gcore` (renamed on 2026-10-22 because the PyPI name was taken by Gcore) |

Do not reintroduce `gcore` in new code, documentation, schemas, or environment
variables. See `dev/decisions/0002-project-rename.md` for rename details.

## 2. Current Status

- M0 foundation and M1/M2/M3/M4 adapters are implemented: result models,
  execution layer, index cache, manifests, runner, API, and CLI.
- `gseek backends` currently includes **15 built-in backends**:
  **blast**, **minimap2**, **kma**, **mummer**, **bwa**, **bwa-mem2**,
  **bowtie2**, **strobealign**, **minibwa**, **diamond**, **fastani**,
  **mash**, **sourmash**, **skani**, and **sylph**; real-tool integration tests
  are implemented.
- BLAST supports nucleotide and protein tasks; mash supports dist/screen;
  sourmash supports search/gather; `gseek replay` is implemented.
- In-process `gseek.ispcr` (bundled Rust scanner with Python fallback),
  `gseek.pairwise`, and `gseek.testing` parity tooling are implemented.
- Consumer migration/parity (gside/gspec/gmlst) and the 1.0 release are not
  complete yet.

## 3. TDD Is Mandatory

**No failing test, no production code.**

### 3.1 Red-Green-Refactor

Every behavior change follows this order:

1. **Red**: first write a minimal test expressing the expected behavior.
   - New feature: `tests/test_<area>.py::test_<behavior>`
   - Bug fix: first write a regression test reproducing the bug
   - Rename/refactor: first write a "new contract" test (for example
     `tests/test_project_identity.py`)
2. **Confirm the failure**: run the test and confirm it fails because the
   behavior is missing, not because of a typo/import/fixture error.
   ```bash
   pixi run test tests/test_area.py::test_behavior
   ```
   If the test fails for the wrong reason, fix the test first.
3. **Green**: write the **minimum** production code needed to make the test
   pass. Do not implement untested functionality along the way.
4. **Confirm green**: run only the target test plus related module tests.
5. **Refactor**: refactor with all tests green while preserving behavior.
6. **Full gate**:
   ```bash
   pixi run check
   ```
   Must pass `ruff`, `pyright`, and all `pytest` tests together.

### 3.2 Exceptions

- Pure documentation, comments, READMEs, and ADRs: no production-code tests
  required, but related documentation links must be updated.
- Pure configuration (CI, pixi, pre-commit): if it affects build/test
  behavior, add a verification command or test first.
- Pure formatting: may run directly with tests green, then run the full gate.

### 3.3 TDD Order for Adapter Development

When implementing an adapter, the test order is fixed:

1. `BackendSpec` capability/tool/version constraint tests.
2. Command planning tests (argv, cwd, env, output paths, timeouts).
3. Parser golden tests (real output fixture, including reverse strand,
   gapped cases, empty results, CRLF).
4. Coordinate/identity/coverage normalization tests.
5. Index key / artifacts tests.
6. Integration tests (`@pytest.mark.integration`, skip when tools are absent).
7. Consumer parity tests (existing gmlst/gspec/gside golden fixtures).

Only writing command planning without parsing, or only writing parsing without
error paths, does not count as complete.

## 4. Architecture Boundaries

```text
api → runner → adapters → execution / index / io / model
                  │
                  └→ capabilities / errors
```

Must follow:

1. **Only `execution/` starts subprocesses.** Adapters must not call
   `subprocess` directly.
2. **Adapters are pure planners/parsers.** `plan_index`/`plan_align` return
   commands; `parse_align` returns records.
3. **No business conclusions.** Do not implement allele calling, ST lookup,
   species rules, or resistance determination.
4. **Do not drop original records.** Merging is an explicit view
   (`best_per_query_target`, `deduplicate_intervals`, etc.).
5. **Unified coordinates.** 0-based half-open, forward-sequence coordinates,
   strand as a separate field.
6. **Identity/coverage carry provenance.** Keep `identity_method` and raw
   `NM`/`nmatch`/`alen`.
7. **Content-addressed indexes.** Do not use mtime; the key includes adapter
   version, semantic parameters, target content hash, and tool versions.
8. **Deterministic by default.** No shell, absolute paths, `LC_ALL=C`, stable
   ordering.
9. **Zero runtime dependencies.** New third-party libraries require an ADR
   first; optional features go in extras.
10. **Versioned schemas.** `gseek.alignment/1`, `gseek.run/1`, etc.; breaking
    changes bump the schema version.

## 5. MUMmer Version Decision

**Target: MUMmer 4.x, not MUMmer 3.**

Rationale:

- `gmlst`'s pixi dependency is `mummer4 = ">=4.0"`.
- Current test environment conda package: `mummer4-4.0.1-pl5321h9948957_0`.
- Both `nucmer --version` and `mummer --version` output `4.0.1`.
- MUMmer4 `show-coords -rcl -T` outputs 13 columns (`[TAGS]` header plus two
  tag columns).

Adapter requirements:

- `ToolRequirement(binary="nucmer", version_args=("--version",), min_version=(4, 0, 0))`.
- Use `nucmer` + `show-coords -rcl -T`; do not depend on legacy MUMmer3
  arguments/output.
- MUMmer3 is out of scope for 1.0; if support is required, add a separate
  adapter and ADR instead of guessing versions in the same parser.
- Detect reverse hits with `S2 > E2`; do not hardcode `+`.

Decision record: `dev/decisions/0001-mummer4.md`.

## 6. Code Standards

- Line width 100; `ruff` rules `E,W,F,I,UP,B,C4,SIM,RET,RUF`; `ruff format`.
- Typing: `pyright` standard mode must report 0 errors; prefer precise types
  for new core modules and avoid `Any`.
- Public APIs must have docstrings and `__all__`.
- Keep files around or below 350 lines when practical; split by
  responsibility when larger.
- Use `pathlib.Path`; do not concatenate string paths.
- Raise typed errors from `gseek.errors`; do not raise bare `RuntimeError`.
- Tests use `tmp_path`; unit tests must not depend on the network or external
  binaries.
- Tests requiring external tools use `@pytest.mark.integration` and
  `pytest.skip` when tools are absent.

## 7. Directory Conventions

```text
src/gseek/
├── api.py             # Convenience API
├── adapter.py         # Requests/plans/protocols
├── capabilities.py    # Capability declarations
├── execution/         # Only subprocess layer (executor, capture, stream, tools, workspace)
├── index/             # Content-addressed index (core, leases, publish, gc, store)
├── io/                # FASTA/FASTQ I/O
├── ispcr/             # In-silico PCR (models, batch, primers, scanner, accelerator)
├── pairwise/          # Pairwise alignment (core, api)
├── model/             # Result and manifest models
├── provenance/        # Hashing/JSON/refs/recipes/manifest
├── registry.py        # Adapter registry
├── runner/            # Orchestration (common, indexing, data, align, stream, distance)
├── adapters/          # Built-in alignment/distance adapters
├── cli/               # CLI parser/render/commands
├── testing.py         # Parity and golden-fixture tooling
└── compat.py          # Consumer legacy/gseek/shadow switch
tests/
├── test_*.py          # Unit/contract tests
├── fixtures/          # Real tool output fixtures
├── parity/            # Consumer parity fixtures/tests
└── integration/       # External-tool integration tests
rust/ispcr/            # Bundled Rust accelerator for ispcr
docs/
└── api.md             # Public API reference (users/adapter authors)
dev/
├── development-plan.md
├── adapter-matrix.md
├── compatibility.md
├── research.md
└── decisions/         # ADRs
```

## 8. Verification Commands

```bash
pixi install                 # First-time setup
pixi run test                # Full unit/contract test suite
pixi run test-cov            # Coverage (fail_under=85)
pixi run lint                # ruff check + format --check
pixi run typecheck           # pyright
pixi run check               # lint + typecheck + test
pixi run pre-commit          # All pre-commit hooks
pixi run test tests/test_x.py::test_y   # Target test
```

Rust accelerator checks:

```bash
cargo fmt --all --manifest-path rust/ispcr/Cargo.toml -- --check
cargo clippy --release --locked --all-targets --manifest-path rust/ispcr/Cargo.toml -- -D warnings
cargo test --release --locked --manifest-path rust/ispcr/Cargo.toml
```

Before committing:

- [ ] There was a failing test first (Red), and the failure reason was
      confirmed.
- [ ] The target tests pass (Green).
- [ ] `pixi run check` is fully green.
- [ ] New behavior has tests; bugs have regression tests.
- [ ] Documentation/ADR/CHANGELOG are updated as appropriate.
- [ ] No `dist/`, `.pixi/`, `.scratch/`, cache, or temporary files are
      committed.

## 9. Security and Reproducibility

- Never use `shell=True`; pass argv elements individually.
- Replay **does not execute arbitrary argv from the manifest**; it re-plans
  through the adapter.
- Manifests do not record secrets; environment variables are allowlisted only.
- All output paths must remain inside the workspace or index staging.
- Never silently swallow parse errors; errors must include file/line/backend
  context.
- Missing or outdated external tools must produce actionable hints.

## 10. Version Changes (Mandatory Confirmation)

**Do not change gseek's version without explicit user confirmation.** This
includes `pyproject.toml`, `src/gseek/version.py`, `pixi.toml`, version tests,
version strings in documentation, and creating a Release/tag.

After features, fixes, or refactors, you may suggest a version number, but you
must stop and wait for confirmation; do not bump the version automatically in
the same step. Dependent projects' (gside/gspec, etc.) `gseek` pins may only be
updated after the version is confirmed.

## 11. Commits and Releases

- Commit messages use English, imperative mood, and a short subject; the body
  describes tests and behavior.
- PRs must include: behavior description, test description, verification
  commands, and documentation impact.
- Versions follow SemVer; API may change before 1.0, but schema changes must
  be recorded.
- Before release: update `CHANGELOG.md` and `src/gseek/version.py`, run
  `pixi run check`, build wheel/sdist, and verify installation in a clean
  environment.
