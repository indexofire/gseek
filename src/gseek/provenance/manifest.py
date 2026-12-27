"""Run manifest persistence and verification."""

from __future__ import annotations

import json
from collections.abc import Mapping
from pathlib import Path

from gseek.errors import InputError, ManifestError
from gseek.io import atomic_write_text
from gseek.model import InputRef, Issue, RunManifest
from gseek.types import InputKind, RunStatus

from .hashing import _tree_digest_and_size, sha256_file, validate_path_text
from .recipes import recipe_hash

_DEFAULT_MAX_MANIFEST_BYTES = 64 * 1024 * 1024


def write_manifest(path: Path, manifest: RunManifest) -> Path:
    """Atomically write a pretty-printed ``gseek.run/1`` manifest."""
    text = json.dumps(manifest.to_dict(), indent=2, ensure_ascii=False, sort_keys=False) + "\n"
    # Manifests contain absolute paths, command argv, and stderr tails; keep
    # them private instead of inheriting a permissive process umask.
    atomic_write_text(path, text, mode=0o600)
    return path


def read_manifest(path: Path, *, max_bytes: int | None = None) -> RunManifest:
    if not path.is_file():
        raise ManifestError(f"manifest not found: {path}", context={"path": str(path)})
    limit = _DEFAULT_MAX_MANIFEST_BYTES if max_bytes is None else max(0, max_bytes)
    try:
        size = path.stat().st_size
    except OSError as exc:
        raise ManifestError(
            f"cannot stat manifest {path}: {exc}", context={"path": str(path)}
        ) from exc
    if size > limit:
        raise ManifestError(
            f"manifest is too large: {size} bytes (limit {limit})",
            context={"path": str(path), "size": str(size), "limit": str(limit)},
        )
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ManifestError(
            f"cannot read manifest {path}: {exc}", context={"path": str(path)}
        ) from exc
    if not isinstance(data, dict):
        raise ManifestError(
            f"manifest root must be a JSON object: {path}", context={"path": str(path)}
        )
    return RunManifest.from_dict(data)


def _resolve_ref_path(ref_path: str, base_dir: Path | None) -> Path:
    path = Path(ref_path)
    if path.is_absolute() or base_dir is None:
        return path
    return base_dir / path


def verify_manifest(
    manifest: RunManifest,
    *,
    base_dir: Path | None = None,
    prefetched: Mapping[str, tuple[int, str]] | None = None,
    strict_paths: bool = False,
) -> tuple[Issue, ...]:
    """Check that recorded files still match their size and SHA-256.

    Tool versions are not re-probed here because that requires a resolver; the
    CLI's ``verify`` command can add that check later. ``strict_paths=True``
    confines every recorded path (after resolving symlinks) to ``base_dir``
    (or the current directory when ``base_dir`` is omitted). A path outside it
    yields only a ``*_PATH_OUTSIDE_BASE`` issue and is never opened, so an
    untrusted manifest cannot probe the existence, size, or hash of arbitrary
    files; use it for manifests you do not trust.

    ``prefetched`` maps a resolved path to a freshly computed ``(size,
    sha256)``. When present the values are used instead of re-reading the
    file, letting callers that just hashed the inputs (replay) verify without
    doubling the I/O; the comparison against the recorded values is unchanged.
    """
    issues: list[Issue] = []
    groups = (
        ("input", manifest.inputs),
        ("target", manifest.targets),
        ("output", manifest.outputs),
    )
    for label, refs in groups:
        for ref in refs:
            path = _resolve_ref_path(ref.path, base_dir)
            try:
                validate_path_text(path)
            except InputError:
                issues.append(
                    Issue(
                        code=f"{label.upper()}_PATH_INVALID",
                        message=f"{label} path contains control characters: {path!r}",
                        severity="error",
                        context={"path": repr(str(path))},
                    )
                )
                continue
            if strict_paths:
                try:
                    root = (base_dir or Path.cwd()).resolve()
                    resolved = path.resolve()
                except (OSError, RuntimeError, ValueError):
                    issues.append(
                        Issue(
                            code=f"{label.upper()}_PATH_UNRESOLVABLE",
                            message=f"{label} path cannot be resolved: {path}",
                            severity="error",
                            context={"path": str(path)},
                        )
                    )
                    continue
                if not resolved.is_relative_to(root):
                    issues.append(
                        Issue(
                            code=f"{label.upper()}_PATH_OUTSIDE_BASE",
                            message=f"{label} path escapes the base directory: {path}",
                            severity="error",
                            context={"path": str(path), "base_dir": str(root)},
                        )
                    )
                    continue
                path = resolved
            known = prefetched.get(str(path)) if prefetched is not None else None
            if known is not None:
                size, digest = known
            elif path.is_dir():
                if not isinstance(ref, InputRef) or ref.kind is not InputKind.SKETCH:
                    issues.append(
                        Issue(
                            code=f"{label.upper()}_UNEXPECTED_DIRECTORY",
                            message=f"{label} points at a directory: {path}",
                            severity="error",
                            context={"path": str(path)},
                        )
                    )
                    continue
                try:
                    digest, size = _tree_digest_and_size(path)
                except (InputError, OSError) as exc:
                    # verify's job is to report damage, not to die on it.
                    issues.append(
                        Issue(
                            code=f"{label.upper()}_UNREADABLE",
                            message=f"{label} directory cannot be read: {path}: {exc}",
                            severity="error",
                            context={"path": str(path)},
                        )
                    )
                    continue
            elif path.is_file():
                size = path.stat().st_size
                digest = sha256_file(path)
            else:
                issues.append(
                    Issue(
                        code=f"{label.upper()}_MISSING",
                        message=f"{label} file is missing: {path}",
                        severity="error",
                        context={"path": str(path)},
                    )
                )
                continue
            if size != ref.size:
                issues.append(
                    Issue(
                        code=f"{label.upper()}_SIZE_MISMATCH",
                        message=f"{label} size changed: {path} ({ref.size} -> {size})",
                        severity="error",
                        context={"path": str(path)},
                    )
                )
                continue
            if digest != ref.sha256:
                issues.append(
                    Issue(
                        code=f"{label.upper()}_HASH_MISMATCH",
                        message=f"{label} content changed: {path}",
                        severity="error",
                        context={"path": str(path), "expected": ref.sha256, "actual": digest},
                    )
                )

    # Structural and recipe checks: a manifest that only happens to point at
    # intact files is not necessarily a complete or internally consistent run.
    if not manifest.inputs:
        issues.append(
            Issue(
                code="INPUTS_EMPTY",
                message="manifest records no inputs",
                severity="error",
                context={"backend": manifest.backend},
            )
        )
    if not manifest.targets:
        issues.append(
            Issue(
                code="TARGETS_EMPTY",
                message="manifest records no targets",
                severity="error",
                context={"backend": manifest.backend},
            )
        )
    if manifest.status is RunStatus.FAILED:
        issues.append(
            Issue(
                code="RUN_STATUS_FAILED",
                message="manifest records a failed run",
                severity="error",
                context={"backend": manifest.backend},
            )
        )
    try:
        expected_recipe = recipe_hash(
            backend=manifest.backend,
            adapter_version=manifest.backend_version,
            inputs=manifest.inputs,
            targets=manifest.targets,
            params=manifest.params,
            tools=manifest.tools,
            index_key=manifest.index.key if manifest.index is not None else None,
            gseek_version_value=manifest.gseek_version,
        )
    except (InputError, TypeError, ValueError) as exc:
        issues.append(
            Issue(
                code="RECIPE_HASH_UNVERIFIABLE",
                message=f"manifest recipe cannot be recomputed: {exc}",
                severity="error",
                context={"backend": manifest.backend},
            )
        )
    else:
        if expected_recipe != manifest.recipe_hash:
            issues.append(
                Issue(
                    code="RECIPE_HASH_MISMATCH",
                    message="manifest recipe hash does not match its recorded fields",
                    severity="error",
                    context={
                        "expected": manifest.recipe_hash,
                        "actual": expected_recipe,
                    },
                )
            )
    return tuple(issues)
