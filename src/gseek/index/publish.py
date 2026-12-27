"""Index lookup and atomic publication mixin."""

from __future__ import annotations

import json
import os
import shutil
import uuid
from collections.abc import Mapping, Sequence
from contextlib import suppress
from pathlib import Path

from gseek.errors import CacheError, IndexBuildError, InputError
from gseek.model import IndexRef
from gseek.provenance import sha256_file, utc_now_iso
from gseek.types import INDEX_SCHEMA, JsonValue

from .core import (
    _OWNER_FILE,
    _entry_exists,
    _harden_dir,
    _harden_tree,
    _resolved_within,
    _StoreContract,
    _valid_artifact_path,
    _valid_artifact_pattern,
    _valid_entry,
    _valid_key,
    _valid_sha256,
)
from .leases import _lease_is_fresh, _process_identity


class _PublishMixin:
    def lookup(self: _StoreContract, adapter: str, key: str) -> IndexRef | None:
        """Return a valid cached index, or ``None`` if missing/corrupt."""
        if not self.enabled or self.index_root.is_symlink():
            return None
        final = self.path_for(adapter, key)
        if final.is_symlink() or not _resolved_within(final, self.index_root):
            return None
        manifest_path = final / "index.json"
        if manifest_path.is_symlink() or not manifest_path.is_file():
            return None
        try:
            data = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            return None
        if not isinstance(data, dict):
            return None
        if (
            data.get("schema") != INDEX_SCHEMA
            or data.get("key") != key
            or data.get("adapter") != adapter
        ):
            return None
        entry = str(data.get("entry", ""))
        raw_artifacts = data.get("artifacts", ())
        if isinstance(raw_artifacts, (str, bytes)) or not isinstance(raw_artifacts, (list, tuple)):
            return None
        if any(
            not isinstance(item, str) or not _valid_artifact_pattern(item) for item in raw_artifacts
        ):
            return None
        artifacts = tuple(raw_artifacts)
        artifact_hashes = data.get("artifact_hashes")
        if not isinstance(artifact_hashes, dict):
            # Legacy or unsealed cache entries cannot be integrity-checked.
            return None
        entry_path = final / entry
        if (
            not _valid_entry(entry)
            or entry_path.is_symlink()
            or not _resolved_within(entry_path, final)
            or not _entry_exists(final, entry)
        ):
            return None
        used_artifacts: dict[str, Path] = {}
        if entry_path.is_file():
            used_artifacts[entry_path.relative_to(final).as_posix()] = entry_path
        try:
            for pattern in artifacts:
                matches = tuple(final.glob(pattern))
                if not matches:
                    return None
                for match in matches:
                    if match.is_symlink() or not _resolved_within(match, final):
                        return None
                    if match.is_file():
                        used_artifacts[match.relative_to(final).as_posix()] = match
        except (NotImplementedError, ValueError, OSError):  # pragma: no cover - defensive
            return None
        for relative, artifact_path in used_artifacts.items():
            record = artifact_hashes.get(relative)
            if not _valid_artifact_path(relative) or not isinstance(record, dict):
                return None
            size = record.get("size")
            digest = record.get("sha256")
            if (
                isinstance(size, bool)
                or not isinstance(size, int)
                or size < 0
                or not isinstance(digest, str)
                or not _valid_sha256(digest)
            ):
                return None
            try:
                if artifact_path.stat().st_size != size:
                    return None
                if self.verify_artifacts and sha256_file(artifact_path) != digest:
                    return None
            except (InputError, OSError, ValueError):
                return None
        try:
            return IndexRef(
                key=key,
                adapter=adapter,
                adapter_version=str(data["adapter_version"]),
                entry=entry,
                source_sha256=str(data["source_sha256"]),
                artifacts=artifacts,
                params=dict(data.get("params", {})),
                created_at=str(data["created_at"]) if data.get("created_at") is not None else None,
                cache_hit=True,
                tool_versions={
                    str(k): str(v) for k, v in dict(data.get("tool_versions", {})).items()
                },
            )
        except (KeyError, TypeError, ValueError):
            return None

    def new_staging(self: _StoreContract, adapter: str, key: str) -> Path:
        self._require_enabled()
        self._ensure_root()
        if not _valid_key(key):
            raise CacheError(f"invalid index key: {key!r}")
        root = self._ensure_adapter_root(adapter)
        staging = root / f".staging-{key}-{os.getpid()}-{uuid.uuid4().hex[:8]}"
        staging.mkdir(parents=False, exist_ok=False, mode=0o700)
        _harden_dir(staging)
        # Owner identity: pid reuse would otherwise keep garbage staging alive
        # forever (same pid, different process). boot_id+starttime disambiguate.
        with suppress(OSError):  # pragma: no cover - defensive
            (staging / _OWNER_FILE).write_text(json.dumps(_process_identity()), encoding="utf-8")
        return staging

    def publish(
        self: _StoreContract,
        staging: Path,
        *,
        adapter: str,
        key: str,
        adapter_version: str,
        entry: str,
        artifacts: Sequence[str],
        source_sha256: str,
        params: Mapping[str, JsonValue],
        tool_versions: Mapping[str, str],
        created_at: str | None = None,
        replace: bool = False,
    ) -> IndexRef:
        """Validate *staging*, write ``index.json``, and atomically publish it.

        With ``replace=False`` an already-published, valid index wins and the
        staging directory is discarded. ``replace=True`` is used by
        ``IndexPolicy.REBUILD`` to publish the newly built artifacts even when
        a valid index already exists.
        """
        self._require_enabled()
        self._ensure_root()
        root = self._ensure_adapter_root(adapter)
        if (
            staging.is_symlink()
            or not staging.is_dir()
            or staging.parent.resolve() != root.resolve()
            or not _resolved_within(staging, root)
        ):
            raise IndexBuildError(
                f"staging directory is not a private build under {root}: {staging}",
                context={"adapter": adapter, "staging": str(staging)},
            )
        _harden_tree(staging)
        if not _valid_entry(entry):
            raise IndexBuildError(
                f"invalid index entry name: {entry!r}",
                context={"entry": entry},
            )
        entry_path = staging / entry
        if entry_path.is_symlink() or not _resolved_within(entry_path, staging):
            raise IndexBuildError(
                f"index entry escapes the staging directory: {entry_path}",
                context={"entry": entry, "staging": str(staging)},
            )
        if not _entry_exists(staging, entry):
            raise IndexBuildError(
                f"index entry {entry!r} was not produced under {staging}",
                context={"entry": entry, "staging": str(staging)},
            )
        missing = [pattern for pattern in artifacts if not any(staging.glob(pattern))]
        if missing:
            raise IndexBuildError(
                f"index artifacts missing after build: {missing}",
                context={"artifacts": ", ".join(missing)},
            )
        artifact_paths: dict[str, Path] = {}
        if entry_path.is_file():
            artifact_paths[entry_path.relative_to(staging).as_posix()] = entry_path
        for pattern in artifacts:
            for match in staging.glob(pattern):
                if match.is_symlink() or not _resolved_within(match, staging):
                    raise IndexBuildError(
                        f"index artifact escapes the staging directory: {match}",
                        context={"artifact": str(match), "staging": str(staging)},
                    )
                if match.is_file():
                    artifact_paths[match.relative_to(staging).as_posix()] = match
        artifact_hashes: dict[str, dict[str, int | str]] = {}
        for relative in sorted(artifact_paths):
            path = artifact_paths[relative]
            try:
                digest = sha256_file(path)
                size = path.stat().st_size
            except (InputError, OSError) as exc:
                raise IndexBuildError(
                    f"cannot hash index artifact {path}: {exc}",
                    context={"artifact": str(path), "staging": str(staging)},
                ) from exc
            artifact_hashes[relative] = {"size": size, "sha256": digest}

        timestamp = created_at or utc_now_iso()
        document = {
            "schema": INDEX_SCHEMA,
            "key": key,
            "adapter": adapter,
            "adapter_version": adapter_version,
            "entry": entry,
            "artifacts": list(artifacts),
            "artifact_hashes": artifact_hashes,
            "source_sha256": source_sha256,
            "params": dict(params),
            "tool_versions": dict(tool_versions),
            "created_at": timestamp,
        }
        manifest_path = staging / "index.json"
        with manifest_path.open("w", encoding="utf-8", newline="\n") as handle:
            handle.write(json.dumps(document, indent=2, ensure_ascii=False, sort_keys=True) + "\n")
            handle.flush()
            os.fsync(handle.fileno())
        with suppress(OSError):
            os.chmod(manifest_path, 0o600)

        final = self.path_for(adapter, key)
        if final.is_symlink() or not _resolved_within(final, self.index_root):
            raise IndexBuildError(
                f"index path escapes the cache root: {final}",
                context={"adapter": adapter, "key": key},
            )
        if final.exists():
            if not replace:
                existing = self.lookup(adapter, key)
                if existing is not None:
                    shutil.rmtree(staging, ignore_errors=True)
                    return existing
            if replace and _lease_is_fresh(final):
                shutil.rmtree(staging, ignore_errors=True)
                raise IndexBuildError(
                    f"index {key} is currently in use; retry the rebuild later",
                    context={"adapter": adapter, "key": key},
                )
            try:
                if final.is_dir() and not final.is_symlink():
                    shutil.rmtree(final)
                else:
                    final.unlink()
            except OSError as exc:
                shutil.rmtree(staging, ignore_errors=True)
                raise IndexBuildError(
                    f"could not replace existing index {key}: {exc}",
                    context={"adapter": adapter, "key": key},
                ) from exc

        final.parent.mkdir(parents=True, exist_ok=True)
        try:
            os.replace(staging, final)
        except OSError as exc:
            shutil.rmtree(staging, ignore_errors=True)
            raise IndexBuildError(f"could not publish index {key}: {exc}") from exc

        return IndexRef(
            key=key,
            adapter=adapter,
            adapter_version=adapter_version,
            entry=entry,
            source_sha256=source_sha256,
            artifacts=tuple(artifacts),
            params=dict(params),
            created_at=timestamp,
            cache_hit=False,
            tool_versions=dict(tool_versions),
        )
