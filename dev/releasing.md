# Releasing gseek

This checklist is for a maintainer publishing a wheel/sdist to PyPI. It supports
GitHub Actions trusted publishing (recommended) or a manual API token. Never
commit or paste a token.

## 0. Before you start

- PyPI project `gseek` exists (first upload creates it).
- For the **first** upload the token must be account-scoped / All projects;
  a project-scoped token can only be created after the project exists.
- `dist/` is gitignored; never commit build artifacts.
- Confirm no secrets are in the tree or manifest.

## 1. Version and changelog

> **Do not change the version without explicit maintainer confirmation.**
> Propose the target version first; only then update the files below. This rule
> also applies to dependent projects' `gseek` pins.

- [ ] `pyproject.toml` → `[project].version`
- [ ] `src/gseek/version.py` → `__version__`
- [ ] `pixi.toml` → `[workspace].version`
- [ ] `tests/test_project_identity.py` expected version
- [ ] all documentation version references (`docs/`, `README.md`, `README.zh.md`, `SECURITY_MODEL.md`)
- [ ] `CHANGELOG.md`: move `Unreleased` to `## [X.Y.Z] - YYYY-MM-DD`

## 2. Gate

```bash
cd /path/to/gseek

PYTHONPATH=src .pixi/envs/default/bin/python3.12 -m pytest -q
PYTHONPATH=src .pixi/envs/default/bin/python3.12 -m pytest --cov=gseek -q
.pixi/envs/default/bin/ruff check .
.pixi/envs/default/bin/ruff format --check src tests
PYTHONPATH=src .pixi/envs/default/bin/python3.12 -m pyright \
  --pythonpath .pixi/envs/default/bin/python3.12
cargo fmt --all --manifest-path rust/ispcr/Cargo.toml -- --check
cargo clippy --release --locked --all-targets --manifest-path rust/ispcr/Cargo.toml -- -D warnings
cargo test --release --locked --manifest-path rust/ispcr/Cargo.toml
```

With external tools on `PATH`:

```bash
PYTHONPATH=src .pixi/envs/default/bin/python3.12 -m pytest -m integration -q
```

## 3. Build

```bash
rm -rf dist
uv build --config-setting "build-args=--compatibility manylinux_2_34" --out-dir dist
ls -lh dist
```

The wheel is platform/Python-tagged because it bundles the Rust `ispcr`
scanner. It is built from the sdist, which catches missing files and
build-backend mistakes. Source builds need a Rust toolchain (`cargo`).
The PEP 517 maturin wrapper needs the explicit `build-args=--compatibility
manylinux_2_34` config setting (the `[tool.maturin] compatibility` value alone
is ignored by PEP 517 builds); otherwise the wheel gets a `linux_x86_64` tag
that PyPI rejects.

## 4. Verify the artifacts

```bash
uvx --from twine twine check dist/*

rm -rf /tmp/gseek-release-venv
uv venv --python 3.12 /tmp/gseek-release-venv
uv pip install --python /tmp/gseek-release-venv/bin/python dist/gseek-X.Y.Z-*.whl
/tmp/gseek-release-venv/bin/gseek --version
/tmp/gseek-release-venv/bin/gseek backends --json
/tmp/gseek-release-venv/bin/gseek --help
/tmp/gseek-release-venv/bin/python -c "import gseek; assert gseek.ispcr_backend() == 'rust'"
```

Also install the sdist in a second venv. Check `py.typed`, `LICENSE`, `METADATA`
(`Name`, `Version`, `Requires-Python`, extras).

## 5. Upload

### Recommended: GitHub Actions trusted publishing

The repository ships `.github/workflows/release.yml`. It is triggered by a
published GitHub Release, builds and checks the distributions, verifies the tag
against `gseek.__version__`, and publishes through OIDC. No PyPI token is stored
in GitHub.

Configure a PyPI **pending publisher** at
<https://pypi.org/manage/account/publishing/> with exactly:

| PyPI field | Value |
| --- | --- |
| PyPI Project Name | `gseek` |
| Owner | `indexofire` |
| Repository name | `gseek` |
| Workflow name | `release.yml` |
| Environment name | `pypi` |

Then:

1. Push `.github/workflows/release.yml` to the default branch.
2. Ensure `main` CI is green.
3. Create and push the release tag, then publish a GitHub Release:

   ```bash
   git tag -a vX.Y.Z -m "gseek X.Y.Z"
   git push origin main --tags
   gh release create vX.Y.Z --title "gseek X.Y.Z" --generate-notes
   ```

4. The `release` workflow builds, runs `twine check`, verifies the tag, and
   publishes to PyPI using the `pypi` environment.

If the GitHub repository uses an environment protection rule, approve the
`pypi` deployment when prompted.

### Manual fallback (API token)

Use a token scoped to the project once it exists; keep it out of shell history:

```bash
read -rs UV_PUBLISH_TOKEN
export UV_PUBLISH_TOKEN
uv publish dist/gseek-X.Y.Z-*.whl dist/gseek-X.Y.Z.tar.gz
unset UV_PUBLISH_TOKEN
```

Do not re-upload an existing version; PyPI rejects duplicate filenames. Bump the
version instead.

## 6. Bioconda release

The Bioconda recipe lives in `bioconda/bioconda-recipes` at
`recipes/gseek/meta.yaml` (plus a `build.sh` since 0.10.9 builds the bundled Rust
`ispcr` extension). Publish to PyPI first, then use the published sdist URL and
SHA-256 from PyPI (do not use a local build's sdist hash blindly):

```bash
curl -s https://pypi.org/pypi/gseek/{{X.Y.Z}}/json | \
  python3 -c 'import json,sys; d=json.load(sys.stdin); u=[f for f in d["urls"] if f["packagetype"]=="sdist"][0]; print(u["url"], u["digests"]["sha256"])'
```

Recipe requirements for a maturin/Rust release:

- `build:` must not use `noarch: python`; use `skip: true  # [py < 312]` and
  `run_exports`.
- `requirements.build` needs `{{ compiler('c') }}`, `{{ compiler('cxx') }}`,
  `{{ compiler('rust') }}`, `{{ stdlib('c') }}`.
- `requirements.host` needs `python >=3.12`, `pip`, and `maturin >=1.7,<2`.
- `build.sh` runs `maturin build --release --locked --strip --interpreter
  "${PYTHON}"` and installs the resulting wheel with `pip install --no-deps
  --no-build-isolation`.
- Test must cover `import gseek`, `gseek --version`, `gseek --help`, and
  `gseek.ispcr_backend() == "rust"`.
- Sync `indexofire/bioconda-recipes`, update the recipe on a branch, and open
  a PR to `bioconda/bioconda-recipes`; wait for the Bioconda bot/CI build and
  verify with `conda search -c bioconda gseek` and a clean install.

## 7. Verify from PyPI

```bash
curl -s https://pypi.org/pypi/gseek/json | \
  python3 -c 'import json,sys; d=json.load(sys.stdin); print(d["info"]["version"])'

rm -rf /tmp/gseek-pypi-venv
uv venv --python 3.12 /tmp/gseek-pypi-venv
uv pip install --python /tmp/gseek-pypi-venv/bin/python gseek==X.Y.Z
/tmp/gseek-pypi-venv/bin/gseek --version
```

## 8. Tag and downstream

```bash
git tag -a vX.Y.Z -m "gseek X.Y.Z"
git push origin main --tags
```

Update consumers (for example gside) from `PYTHONPATH=../gseek/src` to the
published `gseek==X.Y.Z` and rerun their parity tests.
