"""Content-addressed index cache with cross-process locking.

Index keys are built from target content hashes, semantic parameters, adapter
version, tool versions, and the index format version — never from mtimes. A
build happens in a private staging directory and is published with a directory
rename; ``index.json`` is written before the rename so a visible index is
always complete.
"""

from __future__ import annotations

import shutil as shutil

from .core import IndexGcEntry, IndexPolicy, compute_index_key, default_cache_root, tree_size
from .leases import IndexLease
from .store import IndexStore

__all__ = [
    "IndexGcEntry",
    "IndexLease",
    "IndexPolicy",
    "IndexStore",
    "compute_index_key",
    "default_cache_root",
    "tree_size",
]
