"""Normalised output tables and the compact JSON payload used by the viewer."""

from __future__ import annotations

import datetime as _dt
import json
import os
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .models import (
    ALL_DISPERSIONS,
    ALL_STATUSES,
    INVERSION_STRAND_CONSISTENT,
    INVERSION_STRAND_INCONSISTENT,
    ORIENTATION_REVERSE,
    Candidate,
    Gene,
    GenomeResult,
    ReferenceRegion,
)
from .synteny import SyntenyParams, classify, dispersion, is_syntenic, rank_candidates

JSON_SCHEMA_VERSION = 2

_STRAND_CODE = {"+": 1, "-": 2}
_INV_CODE = {INVERSION_STRAND_CONSISTENT: 1, INVERSION_STRAND_INCONSISTENT: 2}

REGION_COLUMNS: Tuple[str, ...] = (
    "region_id",
    "genome_id",
    "taxon_id",
    "assembly_id",
    "candidate_index",
    "is_best_candidate",
    "reference_region_id",
    "anchor_start_seed",
    "anchor_start_ortholog",
    "anchor_end_seed",
    "anchor_end_ortholog",
    "contig",
    "contig_n_genes",
    "n_expected_seeds",
    "n_found_seeds",
    "observed_order",
    "expected_order",
    "orientation",
    "strand_concordance",
    "inversion_support",
    "max_gap",
    "gaps",
    "total_intervening_genes",
    "reference_gaps",
    "gap_excess",
    "max_gap_excess",
    "total_gap_excess",
    "n_intervening_genes",
    "n_out_of_order",
    "n_duplicate_orthologs",
    "same_contig",
    "truncated_start",
    "truncated_end",
    "seeds_on_other_contigs",
    "missing_seeds",
    "passes_cutoff",
    "syntenic",
    "status",
    # --- dispersion axis: where the genome's seed orthologs actually live ----
    "dispersion",
    "n_loci",
    "union_seed_coverage",
    "seed_copies",
    "dispersed_seeds",
    "n_dispersed_seeds",
    "n_copies_elsewhere",
    "contig_seed_partition",
    "mean_ortholog_score",
)

GENE_COLUMNS: Tuple[str, ...] = (
    "region_id",
    "genome_id",
    "taxon_id",
    "assembly_id",
    "candidate_index",
    "gene_id",
    "seed_id",
    "is_seed_ortholog",
    "is_context_gene",
    "contig",
    "start",
    "end",
    "strand",
    "order_index",
    "relative_position",
    "gene_label",
    "product",
)

LINK_COLUMNS: Tuple[str, ...] = (
    "region_id",
    "seed_id",
    "taxon_id",
    "assembly_id",
    "genome_id",
    "ortholog_id",
    "reference_gene",
    "contig",
    "candidate_index",
    "in_best_candidate",
    "score",
    "copy_class",
    "score_delta_vs_region_best",
    "likely_paralog",
)


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------


class StringTable:
    """Interning table so the JSON payload stores each contig/product once."""

    def __init__(self) -> None:
        self.values: List[str] = []
        self._index: Dict[str, int] = {}

    def add(self, value: str) -> int:
        value = value or ""
        idx = self._index.get(value)
        if idx is None:
            idx = len(self.values)
            self.values.append(value)
            self._index[value] = idx
        return idx


def _fmt(value) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, float):
        return f"{value:.4g}"
    return str(value)


def _write_tsv(path: str, columns: Sequence[str], rows: Iterable[Sequence]) -> int:
    n = 0
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in rows:
            handle.write("\t".join(_fmt(v) for v in row) + "\n")
            n += 1
    return n


def _seed_copies(region: ReferenceRegion, candidate: Candidate) -> str:
    """``A:2/1,B:1/1`` = copies in the genome / copies inside the chosen region."""
    inside = candidate.in_region_copy_counts
    parts = []
    for seed in region.seeds:
        total = candidate.seed_copy_counts.get(seed, 0)
        if total:
            parts.append(f"{region.label_of(seed)}:{total}/{inside.get(seed, 0)}")
    return ",".join(parts)


def _relative_position(gene: Gene, first: int, last: int) -> float:
    span = last - first
    if span <= 0:
        return 0.0
    return round((gene.index - first) / span, 6)


# --------------------------------------------------------------------------
# table builders
# --------------------------------------------------------------------------


def region_rows(
    region: ReferenceRegion,
    results: Sequence[GenomeResult],
    cutoff: int,
    *,
    best_only: bool = False,
) -> List[List]:
    rows: List[List] = []
    expected = ",".join(region.seeds)
    n_expected = region.n_seeds

    for result in results:
        if not result.candidates:
            rows.append(
                [
                    region.region_id,
                    result.genome_id,
                    result.taxon_id,
                    result.assembly_id,
                    -1,
                    True,
                    region.region_id,
                    None, None, None, None,
                    None, 0,
                    n_expected, 0,
                    "", expected,
                    None, None, "unknown",
                    None, "", 0,
                    "", "", None, 0,  # reference_gaps .. total_gap_excess
                    0, 0, 0,
                    None, False, False,
                    "", expected,
                    False, False, "missing",
                    "none", 0, 0, "", "", 0, 0, "", None,
                ]
            )
            continue

        ranked = rank_candidates(result, cutoff)
        best = ranked[0]
        for candidate in ranked:
            if best_only and candidate is not best:
                continue
            status = classify(candidate, n_expected, cutoff)
            found = set(candidate.found_seeds)
            missing = [s for s in region.seeds if s not in found]
            rows.append(
                [
                    region.region_id,
                    candidate.genome_id,
                    candidate.taxon_id,
                    candidate.assembly_id,
                    candidate.candidate_index,
                    candidate is best,
                    region.region_id,
                    candidate.anchor_start.seed_id if candidate.anchor_start else None,
                    candidate.anchor_start.gene.gene_id if candidate.anchor_start else None,
                    candidate.anchor_end.seed_id if candidate.anchor_end else None,
                    candidate.anchor_end.gene.gene_id if candidate.anchor_end else None,
                    candidate.contig,
                    candidate.contig_n_genes,
                    n_expected,
                    candidate.n_found_seeds,
                    ",".join(candidate.observed_order),
                    expected,
                    candidate.orientation,
                    candidate.strand_concordance,
                    candidate.inversion_support,
                    candidate.max_gap,
                    ",".join(str(g) for g in candidate.gaps),
                    candidate.total_intervening_genes,
                    ",".join(str(g) for g in candidate.ref_gaps),
                    ",".join(str(g) for g in candidate.gap_excess),
                    candidate.max_excess,
                    candidate.total_excess,
                    candidate.n_intervening_genes,
                    candidate.n_out_of_order,
                    candidate.n_duplicate_occurrences,
                    True,  # same_contig: true by construction
                    candidate.truncated_start,
                    candidate.truncated_end,
                    ",".join(candidate.seeds_on_other_contigs),
                    ",".join(missing),
                    candidate.max_excess <= cutoff,
                    is_syntenic(status),
                    status,
                    dispersion(result, best) if candidate is best else "",
                    result.n_loci,
                    len(result.union_seeds),
                    _seed_copies(region, candidate),
                    ",".join(region.label_of(s) for s in candidate.dispersed_seeds),
                    len(candidate.dispersed_seeds),
                    len(candidate.ghosts),
                    candidate.contig_seed_partition,
                    candidate.mean_score,
                ]
            )
    return rows


def gene_rows(
    region: ReferenceRegion,
    results: Sequence[GenomeResult],
    cutoff: int,
    *,
    best_only: bool = True,
) -> List[List]:
    rows: List[List] = []
    for result in results:
        if not result.candidates:
            continue
        ranked = rank_candidates(result, cutoff)
        best = ranked[0]
        for candidate in ranked:
            if best_only and candidate is not best:
                continue
            seed_of = {occ.gene.gene_id: occ.seed_id for occ in candidate.occurrences}
            if not candidate.interval_genes:
                continue
            first = candidate.interval_genes[0].index
            last = candidate.interval_genes[-1].index
            for gene in candidate.interval_genes:
                seed_id = seed_of.get(gene.gene_id)
                rows.append(
                    [
                        region.region_id,
                        candidate.genome_id,
                        candidate.taxon_id,
                        candidate.assembly_id,
                        candidate.candidate_index,
                        gene.gene_id,
                        seed_id,
                        seed_id is not None,
                        seed_id is None,
                        gene.contig,
                        gene.start,
                        gene.end,
                        gene.strand,
                        gene.index,
                        _relative_position(gene, first, last),
                        seed_id or gene.name or gene.gene_id,
                        gene.product,
                    ]
                )
    return rows


def link_rows(
    region: ReferenceRegion,
    results: Sequence[GenomeResult],
    cutoff: int,
    params: Optional[SyntenyParams] = None,
) -> List[List]:
    """One row per seed-ortholog occurrence, tagged relative to the chosen region.

    ``copy_class`` is ``in_region`` / ``dispersed_same_contig`` /
    ``dispersed_other_contig``; ``likely_paralog`` marks a dispersed copy whose
    ortholog score sits clearly below the in-region copy of the same seed.
    """
    margin = params.paralog_score_margin if params else 0.05
    rows: List[List] = []
    for result in results:
        if not result.candidates:
            continue
        ranked = rank_candidates(result, cutoff)
        best = ranked[0]
        best_gene_keys = {
            (occ.gene.contig, occ.gene.index, occ.seed_id) for occ in best.occurrences
        }
        best_score_by_seed: Dict[str, float] = {}
        for occ in best.occurrences:
            if occ.score is not None:
                best_score_by_seed[occ.seed_id] = max(
                    best_score_by_seed.get(occ.seed_id, occ.score), occ.score
                )

        seen: set = set()
        for candidate in ranked:
            for occ in candidate.occurrences:
                key = (occ.gene.contig, occ.gene.index, occ.seed_id)
                if key in seen:
                    continue
                seen.add(key)

                if key in best_gene_keys:
                    copy_class = "in_region"
                elif occ.gene.contig == best.contig:
                    copy_class = "dispersed_same_contig"
                else:
                    copy_class = "dispersed_other_contig"

                region_best_score = best_score_by_seed.get(occ.seed_id)
                delta = (
                    round(occ.score - region_best_score, 6)
                    if occ.score is not None and region_best_score is not None
                    else None
                )
                paralog = (
                    copy_class != "in_region" and delta is not None and delta < -margin
                )

                ref_gene = region.genes.get(occ.seed_id)
                rows.append(
                    [
                        region.region_id,
                        occ.seed_id,
                        candidate.taxon_id,
                        candidate.assembly_id,
                        candidate.genome_id,
                        occ.gene.gene_id,
                        ref_gene.gene_id if ref_gene else occ.seed_id,
                        occ.gene.contig,
                        candidate.candidate_index,
                        candidate is best,
                        occ.score,
                        copy_class,
                        delta,
                        paralog,
                    ]
                )
    return rows


# --------------------------------------------------------------------------
# JSON payload
# --------------------------------------------------------------------------


def _encode_gene(
    gene: Gene, seed_index: int, strings: StringTable
) -> List:
    return [
        seed_index,
        gene.index,
        _STRAND_CODE.get(gene.strand, 0),
        gene.start,
        gene.end,
        strings.add(gene.gene_id),
        strings.add(gene.product or gene.name or ""),
    ]


def _encode_candidate(
    candidate: Candidate,
    seed_rank: Dict[str, int],
    strings: StringTable,
    include_genes: bool,
) -> Dict:
    seed_of = {occ.gene.gene_id: occ.seed_id for occ in candidate.occurrences}
    payload = {
        "c": strings.add(candidate.contig),
        "ci": candidate.candidate_index,
        "nf": candidate.n_found_seeds,
        "ori": 1 if candidate.orientation == ORIENTATION_REVERSE else 0,
        "ooo": candidate.n_out_of_order,
        "dup": candidate.n_duplicate_occurrences,
        # mx / ti are what the classifier reads: gaps *beyond the reference*
        "mx": candidate.max_excess,
        "ti": candidate.total_excess,
        "mg": candidate.max_gap,
        "ts": 1 if candidate.truncated_start else 0,
        "te": 1 if candidate.truncated_end else 0,
        "cn": candidate.contig_n_genes,
        "gaps": candidate.gaps,
        "rg": candidate.ref_gaps,
        "elsew": [seed_rank[s] for s in candidate.seeds_on_other_contigs if s in seed_rank],
        "occ": [[seed_rank[occ.seed_id], occ.gene.index] for occ in candidate.occurrences],
        "inv": _INV_CODE.get(candidate.inversion_support, 0),
    }
    if candidate.strand_concordance is not None:
        payload["sc"] = round(candidate.strand_concordance, 3)
    payload["gh"] = [
        [
            seed_rank[occ.seed_id],
            strings.add(occ.gene.contig),
            occ.gene.index,
            _STRAND_CODE.get(occ.gene.strand, 0),
            occ.gene.start,
            occ.gene.end,
            strings.add(occ.gene.gene_id),
            1 if flag else 0,
        ]
        for occ, flag in zip(candidate.ghosts, candidate.ghost_is_paralog)
        if occ.seed_id in seed_rank
    ]
    payload["disp"] = [seed_rank[s] for s in candidate.dispersed_seeds if s in seed_rank]
    if candidate.mean_score is not None:
        payload["ms"] = candidate.mean_score
    if include_genes:
        payload["g"] = [
            _encode_gene(gene, seed_rank.get(seed_of.get(gene.gene_id, ""), -1), strings)
            for gene in candidate.interval_genes
        ]
    return payload


DEFAULT_LINKS: Dict[str, str] = {
    "protein": "https://www.ncbi.nlm.nih.gov/protein/{id}",
    "assembly": "https://www.ncbi.nlm.nih.gov/datasets/genome/{id}/",
    "contig": "https://www.ncbi.nlm.nih.gov/nuccore/{id}",
    "taxon": "https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={id}",
    "search": "https://www.ncbi.nlm.nih.gov/search/all/?term={id}",
}


def build_json_payload(
    regions: Sequence[Tuple[ReferenceRegion, Sequence[GenomeResult]]],
    params: SyntenyParams,
    *,
    max_candidates: int = 8,
    include_alternative_genes: bool = True,
    links: Optional[Dict[str, str]] = None,
) -> Dict:
    strings = StringTable()
    out_regions = []

    for region, results in regions:
        seed_rank = {seed: i for i, seed in enumerate(region.seeds)}
        ref_genes = []
        if region.context_genes:
            # the reference neighbourhood as it really is: anchors *and* the
            # genes between them, so the reference line is a genome, not a legend
            ref_genes = [
                _encode_gene(
                    gene,
                    seed_rank.get(region.seed_of_gene.get(gene.gene_id, ""), -1),
                    strings,
                )
                for gene in region.context_genes
            ]
        else:
            for seed in region.seeds:
                gene = region.genes.get(seed)
                if gene is not None:
                    ref_genes.append(_encode_gene(gene, seed_rank[seed], strings))
        rows = []
        for result in results:
            if not result.candidates:
                rows.append(
                    {
                        "gid": result.genome_id,
                        "tax": result.taxon_id,
                        "asm": result.assembly_id,
                        "cands": [],
                    }
                )
                continue
            # cutoff-independent pre-selection so the slider never runs out of data
            ordered = sorted(
                result.candidates,
                key=lambda c: (-c.n_found_seeds, c.max_excess, c.total_excess, c.contig),
            )[:max_candidates]
            ordered.sort(key=lambda c: c.candidate_index)
            rows.append(
                {
                    "gid": result.genome_id,
                    "tax": result.taxon_id,
                    "asm": result.assembly_id,
                    "cands": [
                        _encode_candidate(
                            c,
                            seed_rank,
                            strings,
                            include_genes=include_alternative_genes or i == 0,
                        )
                        for i, c in enumerate(ordered)
                    ],
                }
            )
        out_regions.append(
            {
                "region_id": region.region_id,
                "seeds": region.seeds,
                "labels": [region.label_of(seed) for seed in region.seeds],
                "reference": {
                    "genome_id": region.genome_id,
                    "contig": strings.add(region.contig),
                    "assembly": region.assembly_id,
                    "genes": ref_genes,
                    "anchored": 1 if region.context_genes else 0,
                    "reversed": 1 if region.reversed_vs_input else 0,
                },
                "rows": rows,
            }
        )

    return {
        "meta": {
            "schema": JSON_SCHEMA_VERSION,
            "generated": _dt.datetime.now().isoformat(timespec="seconds"),
            "default_cutoff": params.distance_cutoff,
            "max_candidate_gap": params.max_candidate_gap,
            "relative_gaps": bool(params.relative_gaps),
            "flank": params.flank,
            "statuses": list(ALL_STATUSES),
            "dispersions": list(ALL_DISPERSIONS),
            "duplicate_locus_jaccard": 0.5,
            "links": {k: v for k, v in (DEFAULT_LINKS if links is None else links).items() if v},
            "n_regions": len(out_regions),
            "n_rows": sum(len(r["rows"]) for r in out_regions),
        },
        "strings": strings.values,
        "regions": out_regions,
    }


# --------------------------------------------------------------------------
# top-level writer
# --------------------------------------------------------------------------


def write_all(
    outdir: str,
    regions: Sequence[Tuple[ReferenceRegion, Sequence[GenomeResult]]],
    params: SyntenyParams,
    *,
    best_only_regions: bool = False,
    max_candidates: int = 8,
    links: Optional[Dict[str, str]] = None,
) -> Dict[str, int]:
    os.makedirs(outdir, exist_ok=True)
    cutoff = params.distance_cutoff

    all_regions: List[List] = []
    all_genes: List[List] = []
    all_links: List[List] = []
    for region, results in regions:
        all_regions.extend(region_rows(region, results, cutoff, best_only=best_only_regions))
        all_genes.extend(gene_rows(region, results, cutoff, best_only=True))
        all_links.extend(link_rows(region, results, cutoff, params))

    counts = {
        "regions.tsv": _write_tsv(os.path.join(outdir, "regions.tsv"), REGION_COLUMNS,
                                  [r for r in all_regions if r[5]]),
        "regions_all_candidates.tsv": _write_tsv(
            os.path.join(outdir, "regions_all_candidates.tsv"), REGION_COLUMNS, all_regions
        ),
        "genes.tsv": _write_tsv(os.path.join(outdir, "genes.tsv"), GENE_COLUMNS, all_genes),
        "links.tsv": _write_tsv(os.path.join(outdir, "links.tsv"), LINK_COLUMNS, all_links),
    }

    payload = build_json_payload(regions, params, max_candidates=max_candidates, links=links)
    json_path = os.path.join(outdir, "synteny.json")
    with open(json_path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, separators=(",", ":"))
    counts["synteny.json"] = payload["meta"]["n_rows"]
    return counts


def write_parquet(outdir: str, tables: Dict[str, Tuple[Sequence[str], Sequence[Sequence]]]) -> List[str]:
    """Optional Parquet export (requires pyarrow); silently skipped if absent."""
    try:
        import pyarrow as pa  # type: ignore
        import pyarrow.parquet as pq  # type: ignore
    except ImportError:
        return []
    written = []
    for name, (columns, rows) in tables.items():
        arrays = {col: [r[i] for r in rows] for i, col in enumerate(columns)}
        table = pa.table(arrays)
        path = os.path.join(outdir, f"{name}.parquet")
        pq.write_table(table, path)
        written.append(path)
    return written
