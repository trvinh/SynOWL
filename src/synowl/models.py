"""Typed data structures shared across the synteny pipeline.

The whole tool operates on *gene order indices*, never on base pairs.  Every
gene carries an ``index`` that is its 0-based rank inside its own contig after
sorting by ``(start, end)``.  The number of genes between two genes on the same
contig is therefore simply ``abs(a.index - b.index) - 1``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

# --------------------------------------------------------------------------
# Status vocabulary
# --------------------------------------------------------------------------

STATUS_CONSERVED = "conserved"
STATUS_CONSERVED_REVERSED = "conserved_reversed"
STATUS_REARRANGED = "rearranged"
STATUS_PARTIAL = "partially_conserved"
STATUS_MISSING = "missing"
STATUS_NOT_SYNTENIC = "not_syntenic"
STATUS_DIFFERENT_CONTIGS = "different_contigs"
STATUS_CONTIG_BOUNDARY = "contig_boundary"

ALL_STATUSES: Tuple[str, ...] = (
    STATUS_CONSERVED,
    STATUS_CONSERVED_REVERSED,
    STATUS_REARRANGED,
    STATUS_PARTIAL,
    STATUS_CONTIG_BOUNDARY,
    STATUS_DIFFERENT_CONTIGS,
    STATUS_NOT_SYNTENIC,
    STATUS_MISSING,
)

#: statuses that count as "synteny is conserved" in the strict sense
SYNTENIC_STATUSES = frozenset({STATUS_CONSERVED, STATUS_CONSERVED_REVERSED})

#: Second, orthogonal axis: where the seed orthologs of a genome actually live.
#: ``status`` says what the chosen region looks like on its own contig;
#: ``dispersion`` says whether that region is the whole story for this genome.
DISPERSION_NONE = "none"
DISPERSION_SINGLE = "single_locus"
DISPERSION_DISPERSED = "dispersed_copies"
DISPERSION_SPLIT = "split_locus"
DISPERSION_DUPLICATED = "duplicated_locus"
DISPERSION_COMPLEMENTARY = "complementary_loci"

ALL_DISPERSIONS: Tuple[str, ...] = (
    DISPERSION_SINGLE,
    DISPERSION_DISPERSED,
    DISPERSION_SPLIT,
    DISPERSION_COMPLEMENTARY,
    DISPERSION_DUPLICATED,
    DISPERSION_NONE,
)

#: two loci counting as copies of one another rather than as separate fragments
DUPLICATE_LOCUS_JACCARD = 0.5

ORIENTATION_FORWARD = "forward"
ORIENTATION_REVERSE = "reverse"

INVERSION_STRAND_CONSISTENT = "strand_consistent"
INVERSION_STRAND_INCONSISTENT = "strand_inconsistent"
INVERSION_UNKNOWN = "unknown"


# --------------------------------------------------------------------------
# Genomic objects
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class Gene:
    """A single gene/CDS feature with its rank inside its contig."""

    gene_id: str
    contig: str
    start: int
    end: int
    strand: str  # '+', '-' or '.'
    index: int  # 0-based rank within the contig
    name: str = ""
    product: str = ""
    feature: str = ""

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass
class Genome:
    """All genes of one assembly, indexed by contig and by gene identifier."""

    genome_id: str
    taxon_id: str
    assembly_id: str
    source: str = ""
    contigs: Dict[str, List[Gene]] = field(default_factory=dict)
    by_id: Dict[str, List[Gene]] = field(default_factory=dict)

    def n_genes_on(self, contig: str) -> int:
        return len(self.contigs.get(contig, ()))

    def lookup(self, gene_id: str) -> List[Gene]:
        return self.by_id.get(gene_id, [])

    def slice(self, contig: str, first_index: int, last_index: int) -> List[Gene]:
        """Inclusive slice of the contig's ordered gene list."""
        genes = self.contigs.get(contig, [])
        lo = max(0, first_index)
        hi = min(len(genes) - 1, last_index)
        if hi < lo:
            return []
        return genes[lo : hi + 1]


# --------------------------------------------------------------------------
# Orthology
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class OrthologRow:
    """One line of the ortholog table."""

    seed_id: str
    taxon_id: str
    ortholog_id: str
    assembly_id: str = ""
    score: Optional[float] = None

    @property
    def genome_id(self) -> str:
        return f"{self.taxon_id}|{self.assembly_id}" if self.assembly_id else self.taxon_id


@dataclass(frozen=True)
class Occurrence:
    """A seed ortholog that was successfully located in a genome."""

    seed_id: str
    seed_rank: int  # position of the seed in the supplied reference order
    gene: Gene
    score: Optional[float] = None  # e.g. an fDOG FAS score, when the table carries one


# --------------------------------------------------------------------------
# Reference neighbourhood
# --------------------------------------------------------------------------


@dataclass
class ReferenceRegion:
    """The reference seed neighbourhood the whole analysis is anchored on."""

    region_id: str
    seeds: List[str]  # ordered; supplied by the user, never inferred from orthologs
    genes: Dict[str, Gene] = field(default_factory=dict)  # seed_id -> reference gene
    #: the reference neighbourhood as it really is: seed genes *and* the genes
    #: between them, in contig order.  Empty when the reference is only a seed
    #: list with no genome behind it.
    context_genes: List["Gene"] = field(default_factory=list)
    #: reference gene_id -> seed_id, so context genes can be told from anchors
    seed_of_gene: Dict[str, str] = field(default_factory=dict)
    #: True when the reference carries the seeds in the opposite order to the
    #: one the user supplied -- the reference then re-frames every comparison.
    reversed_vs_input: bool = False
    contig: str = ""
    genome_id: str = ""
    assembly_id: str = ""
    #: short, box-sized labels drawn in the viewer (full ids stay in tooltips)
    labels: Dict[str, str] = field(default_factory=dict)

    @property
    def n_seeds(self) -> int:
        return len(self.seeds)

    def rank(self, seed_id: str) -> int:
        return self.seeds.index(seed_id)

    def label_of(self, seed_id: str) -> str:
        """Short label for a gene box: the seed id when it is tiny, else its rank."""
        if seed_id in self.labels:
            return self.labels[seed_id]
        return seed_id if len(seed_id) <= 4 else str(self.seeds.index(seed_id) + 1)

    def strand_of(self, seed_id: str) -> Optional[str]:
        gene = self.genes.get(seed_id)
        return gene.strand if gene else None


# --------------------------------------------------------------------------
# Candidate syntenic regions
# --------------------------------------------------------------------------


@dataclass
class Candidate:
    """One contig-local cluster of seed orthologs = one candidate region.

    Everything stored here is *cutoff independent*.  Classification and ranking
    are pure functions of these fields plus the user's distance cutoff, which is
    what allows the browser viewer to re-classify without calling back to Python.
    """

    region_id: str
    genome_id: str
    taxon_id: str
    assembly_id: str
    candidate_index: int
    contig: str

    occurrences: List[Occurrence] = field(default_factory=list)  # positional order
    interval_genes: List[Gene] = field(default_factory=list)  # anchors + context

    # order analysis -------------------------------------------------------
    orientation: str = ORIENTATION_FORWARD
    backbone_ranks: List[int] = field(default_factory=list)
    n_out_of_order: int = 0
    n_duplicate_occurrences: int = 0

    # gap analysis ---------------------------------------------------------
    gaps: List[int] = field(default_factory=list)  # between consecutive occurrences
    max_gap: int = 0
    total_intervening_genes: int = 0
    #: genes between the same two seeds in the reference, per gap (0 = unknown)
    ref_gaps: List[int] = field(default_factory=list)
    #: ``max(0, gap - ref_gap)``: genes this genome has *beyond* the reference.
    #: This, not the raw gap, is what the cutoff and the ranking read.
    gap_excess: List[int] = field(default_factory=list)
    max_excess: int = 0
    total_excess: int = 0

    # contig geometry ------------------------------------------------------
    truncated_start: bool = False
    truncated_end: bool = False
    contig_n_genes: int = 0

    # strand ---------------------------------------------------------------
    strand_concordance: Optional[float] = None
    inversion_support: str = INVERSION_UNKNOWN

    # genome level context -------------------------------------------------
    #: expected seeds *missing here* that occur elsewhere in the genome
    seeds_on_other_contigs: List[str] = field(default_factory=list)
    #: every seed ortholog of this genome that is NOT part of this candidate
    ghosts: List[Occurrence] = field(default_factory=list)
    #: ghost[i] scores clearly below the in-region copy of the same seed
    ghost_is_paralog: List[bool] = field(default_factory=list)
    #: seeds present *here* that also have a copy somewhere else in the genome
    dispersed_seeds: List[str] = field(default_factory=list)
    #: genome-wide copy count per seed
    seed_copy_counts: Dict[str, int] = field(default_factory=dict)
    #: mean ortholog score over this candidate's occurrences (None without scores)
    mean_score: Optional[float] = None

    # ---------------------------------------------------------------------
    @property
    def found_seeds(self) -> List[str]:
        seen: List[str] = []
        for occ in self.occurrences:
            if occ.seed_id not in seen:
                seen.append(occ.seed_id)
        return seen

    @property
    def n_found_seeds(self) -> int:
        return len(self.found_seeds)

    @property
    def rearranged(self) -> bool:
        return self.n_out_of_order > 0

    @property
    def anchor_start(self) -> Optional[Occurrence]:
        return self.occurrences[0] if self.occurrences else None

    @property
    def anchor_end(self) -> Optional[Occurrence]:
        return self.occurrences[-1] if self.occurrences else None

    @property
    def observed_order(self) -> List[str]:
        return [occ.seed_id for occ in self.occurrences]

    @property
    def in_region_copy_counts(self) -> Dict[str, int]:
        counts: Dict[str, int] = {}
        for occ in self.occurrences:
            counts[occ.seed_id] = counts.get(occ.seed_id, 0) + 1
        return counts

    @property
    def contig_seed_partition(self) -> str:
        """``c1:{A,B,C}|c2:{A,D}`` over every seed ortholog in the genome."""
        by_contig: Dict[str, List[str]] = {}
        for occ in list(self.occurrences) + list(self.ghosts):
            seeds = by_contig.setdefault(occ.gene.contig, [])
            if occ.seed_id not in seeds:
                seeds.append(occ.seed_id)
        return "|".join(
            f"{contig}:{{{','.join(sorted(by_contig[contig]))}}}" for contig in sorted(by_contig)
        )

    @property
    def n_intervening_genes(self) -> int:
        seed_gene_ids = {occ.gene.gene_id for occ in self.occurrences}
        return sum(1 for g in self.interval_genes if g.gene_id not in seed_gene_ids)


@dataclass
class GenomeResult:
    """Every candidate found for one genome, plus the chosen one."""

    region_id: str
    genome_id: str
    taxon_id: str
    assembly_id: str
    candidates: List[Candidate] = field(default_factory=list)
    unlocated_orthologs: List[str] = field(default_factory=list)
    missing_gff: bool = False

    @property
    def has_orthologs(self) -> bool:
        return any(c.occurrences for c in self.candidates)

    @property
    def n_loci(self) -> int:
        """Candidates substantial enough to count as a locus (>= 2 seeds)."""
        return sum(1 for c in self.candidates if c.n_found_seeds >= 2)

    @property
    def union_seeds(self) -> List[str]:
        seen: List[str] = []
        for cand in self.candidates:
            for occ in cand.occurrences:
                if occ.seed_id not in seen:
                    seen.append(occ.seed_id)
        return seen
