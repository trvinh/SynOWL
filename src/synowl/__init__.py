"""SynOWL - Orthologous Window Locator for gene-level synteny analysis.

Given an ordered window of neighbouring seed genes in a reference genome, locate
the orthologous window in every other genome and judge how well it held together.
"""

from .models import (  # noqa: F401
    ALL_STATUSES,
    Candidate,
    Gene,
    Genome,
    GenomeResult,
    Occurrence,
    OrthologRow,
    ReferenceRegion,
)
from ._version import __version__  # noqa: F401
from .synteny import (  # noqa: F401
    SyntenyParams,
    build_candidates,
    classify,
    genome_status,
    rank_candidates,
    rank_key,
)

__all__ = [
    "ALL_STATUSES",
    "Candidate",
    "Gene",
    "Genome",
    "GenomeResult",
    "Occurrence",
    "OrthologRow",
    "ReferenceRegion",
    "SyntenyParams",
    "build_candidates",
    "classify",
    "genome_status",
    "rank_candidates",
    "rank_key",
    "__version__",
]
