"""BWA-MEM2 backend: the drop-in BWA-MEM accelerator as its own gseek backend.

BWA-MEM2 keeps BWA-MEM's command line and SAM output byte-for-byte compatible
but writes a different index format (``.bwt.2bit.64`` plus a ``.0123`` file,
no ``.sa``), so it needs its own content-addressed cache namespace and tool
probe. Everything else — planning, parameters, SAM parsing — is inherited from
:class:`gseek.adapters.bwa.BwaAdapter`.
"""

from __future__ import annotations

from gseek.adapters.bwa import BwaAdapter
from gseek.capabilities import BackendSpec, ToolRequirement

#: ``bwa-mem2 index`` artifacts for prefix ``targets``.
_INDEX_ARTIFACTS = (
    "targets.0123",
    "targets.amb",
    "targets.ann",
    "targets.bwt.2bit.64",
    "targets.pac",
)


class BwaMem2Adapter(BwaAdapter):
    """BWA-MEM2: same planner and SAM as BWA, different binary and index."""

    binary: str = "bwa-mem2"
    index_artifacts: tuple[str, ...] = _INDEX_ARTIFACTS

    spec = BackendSpec(
        name="bwa-mem2",
        family="bwa",
        summary="BWA-MEM2 alignment (BWA-MEM-compatible SAM, ~3x faster index)",
        capabilities=BwaAdapter.spec.capabilities,
        tools=(
            ToolRequirement(
                binary="bwa-mem2",
                role="aligner",
                version_args=("version",),
                # `bwa-mem2 version` prints launcher lines naming the SIMD
                # binary, then a bare "2.2.1" line: anchor to that line.
                version_pattern=r"(?m)^\s*(\d+)\.(\d+)\.(\d+)\s*$",
                min_version=(2, 0, 0),
                hint="install BWA-MEM2 (conda-forge/bioconda package `bwa-mem2`)",
            ),
        ),
        aliases=("bwamem2", "bwa-mem"),
    )


ADAPTER = BwaMem2Adapter

__all__ = ["ADAPTER", "BwaMem2Adapter"]
