"""Plan → execute → parse → provenance orchestration."""

from __future__ import annotations

from gseek.provenance import gseek_version as gseek_version

from .align import run_alignment
from .common import (
    resolve_adapter,
)
from .common import (
    validate_ref_paths as validate_ref_paths,
)
from .common import (
    verify_refs_unchanged as verify_refs_unchanged,
)
from .data import (
    _default_resolver as _default_resolver,
)
from .data import (
    _prepare_manifest_path as _prepare_manifest_path,
)
from .data import (
    _prepare_queries as _prepare_queries,
)
from .data import (
    _prepare_targets as _prepare_targets,
)
from .distance import run_distance
from .stream import iter_alignment as iter_alignment

__all__ = ["resolve_adapter", "run_alignment", "run_distance"]
