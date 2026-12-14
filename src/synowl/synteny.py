"""The synteny engine.

Pipeline for one (reference region, genome) pair::

    ortholog table  ->  occurrences located in the GFF
                    ->  grouped by contig, sorted by gene order index
                    ->  clustered into candidate regions
                    ->  order analysed with a longest monotone subsequence
                    ->  gaps / truncation / strand measured
                    ->  candidates ranked, best one classified

Everything stored on a :class:`~synowl.models.Candidate` is independent of
the distance cutoff, so :func:`classify` and :func:`rank_key` can be replayed for
any cutoff -- in Python or, identically, in the browser viewer.
"""

from __future__ import annotations

import bisect
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .models import (
    DISPERSION_COMPLEMENTARY,
    DISPERSION_DISPERSED,
    DISPERSION_DUPLICATED,
    DISPERSION_NONE,
    DISPERSION_SINGLE,
    DISPERSION_SPLIT,
    DUPLICATE_LOCUS_JACCARD,
    INVERSION_STRAND_CONSISTENT,
    INVERSION_STRAND_INCONSISTENT,
    INVERSION_UNKNOWN,
    ORIENTATION_FORWARD,
    ORIENTATION_REVERSE,
    STATUS_CONSERVED,
    STATUS_CONSERVED_REVERSED,
    STATUS_CONTIG_BOUNDARY,
    STATUS_DIFFERENT_CONTIGS,
    STATUS_MISSING,
    STATUS_NOT_SYNTENIC,
    STATUS_PARTIAL,
    STATUS_REARRANGED,
    SYNTENIC_STATUSES,
    Candidate,
    Gene,
    Genome,
    GenomeResult,
    Occurrence,
    ReferenceRegion,
)


@dataclass
class SyntenyParams:
    """Knobs that affect *how candidates are built* (a re-run is needed to change these)."""

    distance_cutoff: int = 3
    #: occurrences further apart than this start a new candidate region
    max_candidate_gap: int = 10
    #: extra context genes drawn outside the two anchors
    flank: int = 0
    #: hard cap on genes retained per candidate interval (protects the viewer)
    max_interval_genes: int = 400
    #: a dispersed copy scoring this much below the in-region copy of the same
    #: seed is flagged ``likely_paralog`` (only used when the table has scores)
    paralog_score_margin: float = 0.05
    #: hard cap on dispersed copies retained per candidate
    max_ghosts: int = 12
    #: judge each gap against the gap between the same two seeds in the
    #: reference: only the genes a genome has *in addition* count against the
    #: cutoff and the candidate gap.  Off = every intervening gene counts.
    relative_gaps: bool = True

    @classmethod
    def create(cls, distance_cutoff: int = 3, max_candidate_gap: Optional[int] = None, **kw):
        if max_candidate_gap is None:
            max_candidate_gap = max(10, 3 * distance_cutoff)
        return cls(distance_cutoff=distance_cutoff, max_candidate_gap=max_candidate_gap, **kw)


# --------------------------------------------------------------------------
# Longest monotone subsequence
# --------------------------------------------------------------------------


def longest_increasing_indices(values: Sequence[int]) -> List[int]:
    """Indices of a longest *strictly* increasing subsequence (patience sorting).

    Deterministic: ties always resolve to the left-most feasible tail, so the
    same input always yields the same backbone.
    """
    if not values:
        return []
    tail_values: List[int] = []
    tail_index: List[int] = []
    predecessor: List[int] = [-1] * len(values)
    for i, value in enumerate(values):
        pos = bisect.bisect_left(tail_values, value)
        if pos == len(tail_values):
            tail_values.append(value)
            tail_index.append(i)
        else:
            tail_values[pos] = value
            tail_index[pos] = i
        predecessor[i] = tail_index[pos - 1] if pos > 0 else -1
    chain: List[int] = []
    cursor = tail_index[-1]
    while cursor != -1:
        chain.append(cursor)
        cursor = predecessor[cursor]
    chain.reverse()
    return chain


def longest_decreasing_indices(values: Sequence[int]) -> List[int]:
    """Indices of a longest strictly decreasing subsequence."""
    return longest_increasing_indices([-v for v in values])


# --------------------------------------------------------------------------
# Candidate construction
# --------------------------------------------------------------------------


def locate_occurrences(
    region: ReferenceRegion,
    genome: Genome,
    seed_to_orthologs: Dict[str, Sequence[str]],
    seed_scores: Optional[Dict[Tuple[str, str], float]] = None,
) -> Tuple[List[Occurrence], List[str]]:
    """Map ortholog identifiers onto genes of ``genome``.

    Returns ``(occurrences, unlocated_ortholog_ids)``.  A single ortholog id that
    resolves to several genes (paralogous copies sharing an identifier) produces
    one occurrence per gene -- nothing is discarded.
    """
    occurrences: List[Occurrence] = []
    unlocated: List[str] = []
    seen: set = set()
    for rank, seed in enumerate(region.seeds):
        for ortholog_id in seed_to_orthologs.get(seed, ()):  # type: ignore[arg-type]
            genes = genome.lookup(ortholog_id)
            if not genes:
                unlocated.append(ortholog_id)
                continue
            for gene in genes:
                key = (seed, gene.contig, gene.index)
                if key in seen:
                    continue
                seen.add(key)
                score = (seed_scores or {}).get((seed, ortholog_id))
                occurrences.append(
                    Occurrence(seed_id=seed, seed_rank=rank, gene=gene, score=score)
                )
    return occurrences, unlocated


def reference_gap(region: ReferenceRegion, seed_a: str, seed_b: str) -> int:
    """Genes lying between two seeds in the reference (0 when unknown).

    Counted like any other gap: ``|index_a - index_b| - 1`` along the reference
    contig.  It is 0 -- so the observed gap counts in full -- whenever the
    reference cannot say: no reference genome, a seed the reference does not
    carry, the two seeds on different reference contigs, or two copies of one
    seed (a tandem duplicate has no reference spacing).
    """
    if seed_a == seed_b:
        return 0
    gene_a = region.genes.get(seed_a)
    gene_b = region.genes.get(seed_b)
    if gene_a is None or gene_b is None or gene_a.contig != gene_b.contig:
        return 0
    return max(0, abs(gene_a.index - gene_b.index) - 1)


def _cluster_by_gap(
    occurrences: List[Occurrence],
    max_gap: int,
    region: Optional[ReferenceRegion] = None,
) -> List[List[Occurrence]]:
    """Split contig-sorted occurrences wherever the gap *excess* exceeds ``max_gap``.

    The excess is the observed gap minus the reference gap between the same two
    seeds; without a ``region`` it is the observed gap itself.
    """
    clusters: List[List[Occurrence]] = []
    for occ in occurrences:
        if not clusters:
            clusters.append([occ])
            continue
        previous = clusters[-1][-1]
        gap = occ.gene.index - previous.gene.index - 1
        if region is not None:
            gap -= reference_gap(region, previous.seed_id, occ.seed_id)
        if gap > max_gap:
            clusters.append([occ])
        else:
            clusters[-1].append(occ)
    return clusters


def _analyse_order(cluster: Sequence[Occurrence]) -> Tuple[str, List[int], int, int]:
    """Return ``(orientation, backbone_positions, n_out_of_order, n_duplicates)``."""
    ranks = [occ.seed_rank for occ in cluster]
    forward = longest_increasing_indices(ranks)
    reverse = longest_decreasing_indices(ranks)
    if len(reverse) > len(forward):
        orientation, backbone = ORIENTATION_REVERSE, reverse
    else:
        orientation, backbone = ORIENTATION_FORWARD, forward

    backbone_set = set(backbone)
    backbone_seeds = {cluster[i].seed_id for i in backbone}
    n_out_of_order = 0
    n_duplicates = 0
    for i, occ in enumerate(cluster):
        if i in backbone_set:
            continue
        if occ.seed_id in backbone_seeds:
            n_duplicates += 1  # an extra copy of a seed already on the backbone
        else:
            n_out_of_order += 1  # a seed the backbone had to skip => rearrangement
    return orientation, backbone, n_out_of_order, n_duplicates


def _strand_stats(
    cluster: Sequence[Occurrence], region: ReferenceRegion, orientation: str
) -> Tuple[Optional[float], str]:
    comparable = 0
    matching = 0
    for occ in cluster:
        ref_strand = region.strand_of(occ.seed_id)
        if ref_strand in ("+", "-") and occ.gene.strand in ("+", "-"):
            comparable += 1
            if ref_strand == occ.gene.strand:
                matching += 1
    if comparable == 0:
        return None, INVERSION_UNKNOWN
    concordance = matching / comparable
    if orientation == ORIENTATION_REVERSE:
        support = (
            INVERSION_STRAND_CONSISTENT if concordance <= 0.5 else INVERSION_STRAND_INCONSISTENT
        )
    else:
        support = (
            INVERSION_STRAND_CONSISTENT if concordance >= 0.5 else INVERSION_STRAND_INCONSISTENT
        )
    return concordance, support


def build_candidates(
    region: ReferenceRegion,
    genome: Genome,
    seed_to_orthologs: Dict[str, Sequence[str]],
    params: SyntenyParams,
    seed_scores: Optional[Dict[Tuple[str, str], float]] = None,
) -> GenomeResult:
    """Enumerate every candidate syntenic region for one genome."""
    result = GenomeResult(
        region_id=region.region_id,
        genome_id=genome.genome_id,
        taxon_id=genome.taxon_id,
        assembly_id=genome.assembly_id,
    )
    occurrences, unlocated = locate_occurrences(region, genome, seed_to_orthologs, seed_scores)
    result.unlocated_orthologs = unlocated
    if not occurrences:
        return result

    by_contig: Dict[str, List[Occurrence]] = {}
    for occ in occurrences:
        by_contig.setdefault(occ.gene.contig, []).append(occ)

    raw_clusters: List[Tuple[str, List[Occurrence]]] = []
    for contig in sorted(by_contig):
        ordered = sorted(by_contig[contig], key=lambda o: (o.gene.index, o.seed_rank))
        for cluster in _cluster_by_gap(
            ordered, params.max_candidate_gap, region if params.relative_gaps else None
        ):
            raw_clusters.append((contig, cluster))

    # seed -> set of contigs it occurs on anywhere in this genome
    seed_contigs: Dict[str, set] = {}
    for occ in occurrences:
        seed_contigs.setdefault(occ.seed_id, set()).add(occ.gene.contig)

    seed_copy_counts: Dict[str, int] = {}
    for occ in occurrences:
        seed_copy_counts[occ.seed_id] = seed_copy_counts.get(occ.seed_id, 0) + 1

    for i, (contig, cluster) in enumerate(raw_clusters):
        orientation, backbone, n_out, n_dup = _analyse_order(cluster)
        indices = [occ.gene.index for occ in cluster]
        gaps = [max(0, b - a - 1) for a, b in zip(indices, indices[1:])]
        if params.relative_gaps:
            ref_gaps = [
                reference_gap(region, a.seed_id, b.seed_id) for a, b in zip(cluster, cluster[1:])
            ]
        else:
            ref_gaps = [0] * len(gaps)
        excess = [max(0, g - r) for g, r in zip(gaps, ref_gaps)]
        concordance, support = _strand_stats(cluster, region, orientation)

        first_index, last_index = indices[0], indices[-1]
        contig_n = genome.n_genes_on(contig)
        lo = max(0, first_index - params.flank)
        hi = min(contig_n - 1, last_index + params.flank)
        interval = genome.slice(contig, lo, hi)
        if len(interval) > params.max_interval_genes:
            keep = {occ.gene.gene_id for occ in cluster}
            interval = [g for g in interval if g.gene_id in keep]

        cluster_seeds = {occ.seed_id for occ in cluster}

        elsewhere_contig = sorted(
            seed
            for seed in region.seeds
            if seed not in cluster_seeds and any(c != contig for c in seed_contigs.get(seed, ()))
        )

        # every seed ortholog of this genome that is not part of this candidate
        member_keys = {(occ.gene.contig, occ.gene.index, occ.seed_id) for occ in cluster}
        ghosts = [
            occ
            for occ in occurrences
            if (occ.gene.contig, occ.gene.index, occ.seed_id) not in member_keys
        ]
        ghosts.sort(key=lambda o: (o.seed_rank, o.gene.contig, o.gene.index))
        if len(ghosts) > params.max_ghosts:
            ghosts = ghosts[: params.max_ghosts]

        best_here: Dict[str, float] = {}
        for occ in cluster:
            if occ.score is not None:
                best_here[occ.seed_id] = max(best_here.get(occ.seed_id, occ.score), occ.score)
        ghost_paralog = [
            (
                occ.score is not None
                and occ.seed_id in best_here
                and occ.score < best_here[occ.seed_id] - params.paralog_score_margin
            )
            for occ in ghosts
        ]

        ghost_seeds = {occ.seed_id for occ in ghosts}
        dispersed = sorted(
            (s for s in cluster_seeds if s in ghost_seeds), key=lambda s: region.seeds.index(s)
        )

        scored = [occ.score for occ in cluster if occ.score is not None]
        mean_score = round(sum(scored) / len(scored), 6) if scored else None

        candidate = Candidate(
            region_id=region.region_id,
            genome_id=genome.genome_id,
            taxon_id=genome.taxon_id,
            assembly_id=genome.assembly_id,
            candidate_index=i,
            contig=contig,
            occurrences=list(cluster),
            interval_genes=interval,
            orientation=orientation,
            backbone_ranks=[cluster[b].seed_rank for b in backbone],
            n_out_of_order=n_out,
            n_duplicate_occurrences=n_dup,
            gaps=gaps,
            max_gap=max(gaps) if gaps else 0,
            total_intervening_genes=sum(gaps),
            ref_gaps=ref_gaps,
            gap_excess=excess,
            max_excess=max(excess) if excess else 0,
            total_excess=sum(excess),
            truncated_start=first_index == 0,
            truncated_end=contig_n > 0 and last_index == contig_n - 1,
            contig_n_genes=contig_n,
            strand_concordance=concordance,
            inversion_support=support,
            seeds_on_other_contigs=elsewhere_contig,
            ghosts=ghosts,
            ghost_is_paralog=ghost_paralog,
            dispersed_seeds=dispersed,
            seed_copy_counts=dict(seed_copy_counts),
            mean_score=mean_score,
        )
        result.candidates.append(candidate)

    return result


# --------------------------------------------------------------------------
# Cutoff-dependent classification and ranking
# --------------------------------------------------------------------------


def classify(candidate: Candidate, n_expected: int, cutoff: int) -> str:
    """Classify one candidate.  Mirrored verbatim in the JS viewer.

    The ladder is evaluated top to bottom; the first match wins.
    """
    if not candidate.occurrences:
        return STATUS_MISSING
    if candidate.max_excess > cutoff:
        return STATUS_NOT_SYNTENIC
    if candidate.n_out_of_order > 0:
        return STATUS_REARRANGED
    if candidate.n_found_seeds >= n_expected:
        return (
            STATUS_CONSERVED_REVERSED
            if candidate.orientation == ORIENTATION_REVERSE
            else STATUS_CONSERVED
        )
    if candidate.seeds_on_other_contigs:
        return STATUS_DIFFERENT_CONTIGS
    if candidate.truncated_start or candidate.truncated_end:
        return STATUS_CONTIG_BOUNDARY
    return STATUS_PARTIAL


def rank_key(candidate: Candidate, cutoff: int) -> tuple:
    """Deterministic ranking key; smaller is better.

    Mirrors the user-specified priority order:
    1. most expected seed genes, 2. expected order preserved, 3. within cutoff,
    4. smallest max gap excess, 5. fewest extra intervening genes -- both
    measured against the reference (see :func:`reference_gap`).

    The mean ortholog score enters only *after* all of those, as a late tiebreak.
    That ordering is deliberate: for genuine co-orthologs from a lineage-specific
    duplication neither copy is "wrong", and which copy sits in the ancestral
    neighbourhood is a positional question.  The score breaks ties that geometry
    alone would settle alphabetically.
    """
    first_index = candidate.occurrences[0].gene.index if candidate.occurrences else 0
    return (
        -candidate.n_found_seeds,
        1 if candidate.n_out_of_order > 0 else 0,
        0 if candidate.max_excess <= cutoff else 1,
        candidate.max_excess,
        candidate.total_excess,
        candidate.n_duplicate_occurrences,
        -(candidate.mean_score if candidate.mean_score is not None else 0.0),
        candidate.contig,
        first_index,
    )


def rank_candidates(result: GenomeResult, cutoff: int) -> List[Candidate]:
    return sorted(result.candidates, key=lambda c: rank_key(c, cutoff))


def best_candidate(result: GenomeResult, cutoff: int) -> Optional[Candidate]:
    ranked = rank_candidates(result, cutoff)
    return ranked[0] if ranked else None


def genome_status(result: GenomeResult, n_expected: int, cutoff: int) -> Tuple[Optional[Candidate], str]:
    """Status of the genome as a whole = status of its best candidate."""
    best = best_candidate(result, cutoff)
    if best is None:
        return None, STATUS_MISSING
    return best, classify(best, n_expected, cutoff)


def is_syntenic(status: str) -> bool:
    return status in SYNTENIC_STATUSES


# --------------------------------------------------------------------------
# Dispersion: the second, orthogonal axis
# --------------------------------------------------------------------------


def dispersion(result: GenomeResult, best: Optional[Candidate]) -> str:
    """Where this genome's seed orthologs live, relative to the chosen region.

    ``status`` answers "what does the region look like on its contig"; this
    answers "is that region the whole story".  A conserved region with one stray
    paralog and a conserved region with nothing else are both ``conserved`` --
    they differ here.  Evaluated top to bottom, first match wins; mirrored in the
    viewer.
    """
    if best is None or not best.occurrences:
        return DISPERSION_NONE
    if not best.ghosts:
        return DISPERSION_SINGLE

    best_seeds = set(best.found_seeds)
    others = [c for c in result.candidates if c is not best and c.n_found_seeds >= 2]

    for other in others:
        other_seeds = set(other.found_seeds)
        union = best_seeds | other_seeds
        if union and len(best_seeds & other_seeds) / len(union) >= DUPLICATE_LOCUS_JACCARD:
            return DISPERSION_DUPLICATED

    for other in others:
        if not (set(other.found_seeds) & best_seeds):
            return DISPERSION_COMPLEMENTARY

    if {occ.seed_id for occ in best.ghosts} - best_seeds:
        return DISPERSION_SPLIT
    return DISPERSION_DISPERSED


# --------------------------------------------------------------------------
# Anchoring the region on a real reference genome
# --------------------------------------------------------------------------


def anchor_reference(
    region: ReferenceRegion,
    genome: Genome,
    seed_map: Dict[str, List[str]],
    params: SyntenyParams,
    scores: Optional[Dict[Tuple[str, str], float]] = None,
) -> bool:
    """Re-express a region in the coordinates of the genome chosen as reference.

    The reference is a genome like any other: it rarely carries the seed *ids*
    themselves, its orthologs may sit in any order, and the seeds are usually not
    adjacent.  So it is located exactly the way every other genome is located --
    :func:`build_candidates` -- and its winning locus then *becomes* the frame:

    * seed order is the order the reference has them in (ascending gene index),
      so a reference whose locus runs the other way turns every other genome
      into ``conserved_reversed`` rather than the reverse;
    * the genes lying between the seeds are kept, so the reference line shows the
      real neighbourhood instead of an idealised row of adjacent boxes.

    One deliberate difference from an ordinary genome: the region *is* whatever
    the reference has, so seeds sitting beyond ``max_candidate_gap`` from the
    winning cluster are pulled back in as long as they are on the same contig.
    Clustering exists to decide which of several loci answers the question; for
    the reference there is no question to answer.

    Returns ``True`` when the region could be anchored; the caller keeps the
    user's seed order when it could not.
    """
    result = build_candidates(region, genome, seed_map, params, scores)
    core = best_candidate(result, params.distance_cutoff)
    if core is None or len(core.occurrences) < 2:
        return False

    contig = core.contig
    placed: Dict[str, Gene] = {}
    for occ in core.occurrences:                # the winning cluster comes first
        placed.setdefault(occ.seed_id, occ.gene)
    lo = min(g.index for g in placed.values())
    hi = max(g.index for g in placed.values())

    # a seed the cluster missed, but that the reference does carry on this
    # contig, belongs in the frame: take the copy nearest the cluster
    strays: Dict[str, List[Gene]] = {}
    for cand in result.candidates:
        for occ in cand.occurrences:
            if occ.gene.contig == contig and occ.seed_id not in placed:
                strays.setdefault(occ.seed_id, []).append(occ.gene)
    for seed, genes in strays.items():
        placed[seed] = min(genes, key=lambda g: max(lo - g.index, g.index - hi, 0))

    lo = min(g.index for g in placed.values())
    hi = max(g.index for g in placed.values())
    span = hi - lo + 1
    if span > params.max_interval_genes:
        # a stray copy at the far end of the replicon would drag the whole
        # contig into the reference line; keep the cluster and say so
        placed = {}
        for occ in core.occurrences:
            placed.setdefault(occ.seed_id, occ.gene)
        lo = min(g.index for g in placed.values())
        hi = max(g.index for g in placed.values())

    original = {seed: i for i, seed in enumerate(region.seeds)}
    ordered = sorted(placed, key=lambda s: placed[s].index)
    tail = [s for s in region.seeds if s not in placed]

    ranks = [original[s] for s in ordered if s in original]
    forward = len(longest_increasing_indices(ranks))
    backward = len(longest_decreasing_indices(ranks))

    region.seeds = ordered + tail
    region.genes = placed
    region.contig = contig
    region.assembly_id = genome.assembly_id or region.assembly_id
    region.context_genes = genome.slice(
        contig, max(0, lo - params.flank), hi + params.flank
    )
    region.seed_of_gene = {g.gene_id: s for s, g in placed.items()}
    region.reversed_vs_input = backward > forward
    return True


# --------------------------------------------------------------------------
# One seed plus a window, instead of a seed list
# --------------------------------------------------------------------------

WINDOW_UNIT_SEEDS = "seeds"
WINDOW_UNIT_GENES = "genes"
WINDOW_UNITS: Tuple[str, ...] = (WINDOW_UNIT_SEEDS, WINDOW_UNIT_GENES)


class SeedWindowError(ValueError):
    """The window could not be resolved -- always something the user can fix."""


@dataclass
class SeedWindow:
    """What ``seed_window`` worked out, for the caller to report."""

    seeds: List[str]
    anchor: str
    contig: str
    anchor_index: int
    first_index: int
    last_index: int
    unit: str
    size: int
    #: seeds of the table that fell inside a ``genes`` window but could not be
    #: used, and seeds skipped because they are not in the reference at all
    n_table_seeds_on_contig: int = 0

    @property
    def n_genes_spanned(self) -> int:
        return self.last_index - self.first_index + 1


def _reference_copies(
    genome: Genome, seed: str, seed_map: Dict[str, Sequence[str]]
) -> List[Gene]:
    """Every gene of ``genome`` that is this seed: by seed id, else by ortholog.

    The reference carries the seed ids themselves only when the seed list was
    named after it; normally the ortholog table is the only way across.
    """
    genes = list(genome.lookup(seed))
    if genes:
        return genes
    seen = set()
    for ortholog_id in seed_map.get(seed, ()):  # type: ignore[arg-type]
        for gene in genome.lookup(ortholog_id):
            key = (gene.contig, gene.index)
            if key not in seen:
                seen.add(key)
                genes.append(gene)
    return genes


def seed_window(
    genome: Genome,
    seed_map: Dict[str, Sequence[str]],
    table_seeds: Sequence[str],
    anchor: str,
    size: int,
    unit: str = WINDOW_UNIT_SEEDS,
) -> SeedWindow:
    """Derive a seed list from *one* seed and a window around it.

    Two units, because they answer different questions:

    ``seeds``
        ``size`` neighbouring genes **that have orthologs in the input ortholog
        table**, either
        side.  Always yields up to ``2*size+1`` usable seeds, whatever sits
        between them.  This is the useful default: a seed with no orthologs
        cannot be compared across genomes, so counting it would buy nothing.

    ``genes``
        ``size`` physical neighbours on the reference contig, either side, of
        which the ones present in the input ortholog table become seeds.  Literal, and free to
        come back with one seed or none -- which is a real answer about the
        neighbourhood, not a failure, though there is then no order to judge.

    Either way the window is read off the *reference genome*: it is the only
    place where "upstream" and "downstream" mean anything.
    """
    if unit not in WINDOW_UNITS:
        raise SeedWindowError(f"window unit must be one of {', '.join(WINDOW_UNITS)}; got {unit!r}")
    if size < 0:
        raise SeedWindowError(f"window size must not be negative; got {size}")

    anchor_copies = _reference_copies(genome, anchor, seed_map)
    if not anchor_copies:
        known = [s for s in table_seeds if s == anchor]
        raise SeedWindowError(
            f"seed {anchor!r} is not in the reference genome"
            + ("" if known else " and not in the ortholog table either")
            + ". Pick a seed the reference carries, or a different reference."
        )

    # every table seed, everywhere it occurs in the reference
    located: Dict[str, List[Gene]] = {}
    for seed in table_seeds:
        copies = _reference_copies(genome, seed, seed_map)
        if copies:
            located[seed] = copies

    # the anchor may itself have copies: take the one whose contig carries the
    # most of the other seeds, so the window opens on the real neighbourhood
    def company(gene: Gene) -> Tuple[int, int]:
        n = sum(1 for copies in located.values()
                if any(c.contig == gene.contig for c in copies))
        return (-n, gene.index)

    home = min(anchor_copies, key=company)
    contig = home.contig

    # one position per seed: the copy nearest the anchor on that contig
    positions: Dict[str, int] = {}
    for seed, copies in located.items():
        here = [c.index for c in copies if c.contig == contig]
        if here:
            positions[seed] = min(here, key=lambda i: abs(i - home.index))
    positions[anchor] = home.index

    ordered = sorted(positions, key=lambda s: positions[s])
    if unit == WINDOW_UNIT_SEEDS:
        at = ordered.index(anchor)
        chosen = ordered[max(0, at - size) : at + size + 1]
    else:
        lo, hi = home.index - size, home.index + size
        chosen = [s for s in ordered if lo <= positions[s] <= hi]

    return SeedWindow(
        seeds=chosen,
        anchor=anchor,
        contig=contig,
        anchor_index=home.index,
        first_index=positions[chosen[0]],
        last_index=positions[chosen[-1]],
        unit=unit,
        size=size,
        n_table_seeds_on_contig=len(positions),
    )
