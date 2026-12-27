"""Static BLAST backend specification."""

from __future__ import annotations

from gseek.capabilities import BackendSpec, Capabilities, ToolRequirement
from gseek.types import IndexScope, InputKind, Molecule, OutputKind

SPEC = BackendSpec(
    name="blast",
    family="blast",
    summary="NCBI BLAST+ nucleotide/protein alignment",
    capabilities=Capabilities(
        inputs=frozenset({InputKind.FASTA}),
        outputs=frozenset({OutputKind.ALIGNMENT}),
        molecule=frozenset({Molecule.DNA, Molecule.PROTEIN}),
        paired=False,
        index_scope=IndexScope.TARGET,
        streaming=True,
        threads=True,
    ),
    tools=(
        ToolRequirement(
            binary="blastn",
            role="aligner",
            version_args=("-version",),
            version_pattern=r"blastn:\s*(\d+)\.(\d+)\.(\d+)",
            min_version=(2, 2, 30),
            hint="install BLAST+ (conda-forge/bioconda package `blast`)",
        ),
        ToolRequirement(
            binary="makeblastdb",
            role="indexer",
            version_args=("-version",),
            version_pattern=r"makeblastdb:\s*(\d+)\.(\d+)\.(\d+)",
            min_version=(2, 2, 30),
            hint="install BLAST+ (conda-forge/bioconda package `blast`)",
        ),
        *(
            ToolRequirement(
                binary=binary,
                role="aligner",
                version_args=("-version",),
                version_pattern=rf"{binary}:\s*(\d+)\.(\d+)\.(\d+)",
                min_version=(2, 2, 30),
                optional=True,
                hint="install BLAST+ (conda-forge/bioconda package `blast`)",
            )
            for binary in ("blastp", "blastx", "tblastn", "tblastx")
        ),
    ),
    aliases=("blastn", "blast+"),
)
