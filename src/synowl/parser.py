"""Readers for the ortholog table and the reference-region definition."""

from __future__ import annotations

import os
import re
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .models import OrthologRow, ReferenceRegion

# Header aliases understood without any configuration.
_SEED_KEYS = {"seed_id", "seedid", "geneid", "gene_id", "seed", "orthogroup", "group_id"}
_TAXON_KEYS = {"taxon_id", "taxonid", "ncbiid", "ncbi_id", "taxon", "species", "species_id"}
_ORTHO_KEYS = {"ortholog_id", "orthologid", "orthoid", "ortholog", "protein_id", "proteinid"}
_ASSEMBLY_KEYS = {"assembly_id", "assemblyid", "assembly", "genome", "genome_id", "gff"}
_SCORE_KEYS = {"score", "fas", "fas_f", "fas_b", "confidence", "bitscore"}

#: matches the fDOG/PhyloProfile ortholog id, e.g.
#: ``WP_000718002.1|ESCCO@562@000005845|WP_000718002.1|1``
_PHYLO_RE = re.compile(r"^[^|]+\|([^|]+)\|([^|]+)\|")


class OrthologParseError(RuntimeError):
    pass


def _norm(name: str) -> str:
    return name.strip().lstrip("#").lower().replace(" ", "_")


def split_phyloprofile_id(value: str) -> Optional[Tuple[str, str]]:
    """Return ``(ortholog_id, assembly_number)`` from a PhyloProfile ortholog id.

    ``WP_1.1|ESCCO@562@000005845|WP_1.1|1`` -> ``("WP_1.1", "000005845")``.
    Returns ``None`` when the value is not in that format.
    """
    match = _PHYLO_RE.match(value)
    if not match:
        return None
    species_field, ortholog = match.group(1), match.group(2)
    assembly = species_field.split("@")[-1] if "@" in species_field else ""
    return ortholog, assembly


def read_orthologs(
    path: str,
    *,
    columns: Optional[Sequence[str]] = None,
    assembly_prefix: str = "",
    score_column: Optional[str] = None,
    skip_values: Sequence[str] = ("fdogMA", "NA", "", "."),
) -> List[OrthologRow]:
    """Read a tab-delimited ortholog table.

    Recognised layouts, in order of preference:

    1. A header naming the columns (``seed_id``/``geneID``, ``taxon_id``/``ncbiID``,
       ``ortholog_id``/``orthoID``, optional ``assembly_id``).
    2. ``columns`` given explicitly as four (or three) header names.
    3. No header: the first three/four columns are used positionally.

    Composite PhyloProfile ortholog ids are decomposed automatically, which also
    supplies the assembly id when the table has no assembly column.

    ``score_column`` names an optional numeric column (e.g. fDOG's ``FAS_F``)
    carrying orthology confidence; it is used only as a late tiebreak between
    otherwise equally good candidate regions, and to flag dispersed copies that
    score clearly below the copy inside the region.
    """
    if not os.path.exists(path):
        raise OrthologParseError(f"Ortholog table not found: {path}")

    skip = {s.lower() for s in skip_values}
    rows: List[OrthologRow] = []

    with open(path, "r", encoding="utf-8") as handle:
        lines = [ln.rstrip("\n") for ln in handle if ln.strip()]
    if not lines:
        raise OrthologParseError(f"Ortholog table is empty: {path}")

    first = lines[0].split("\t")
    idx_seed = idx_taxon = idx_ortho = idx_asm = idx_score = None
    header_used = False

    if columns:
        wanted = list(columns)
        header = [_norm(c) for c in first]
        try:
            idx_seed = header.index(_norm(wanted[0]))
            idx_taxon = header.index(_norm(wanted[1]))
            idx_ortho = header.index(_norm(wanted[2]))
            if len(wanted) > 3:
                idx_asm = header.index(_norm(wanted[3]))
            header_used = True
        except ValueError as exc:  # pragma: no cover - user error path
            raise OrthologParseError(
                f"--columns {','.join(wanted)} not found in header {first}"
            ) from exc
    else:
        header = [_norm(c) for c in first]
        if any(h in _SEED_KEYS for h in header) and any(h in _ORTHO_KEYS for h in header):
            header_used = True
            for i, h in enumerate(header):
                if idx_seed is None and h in _SEED_KEYS:
                    idx_seed = i
                elif idx_taxon is None and h in _TAXON_KEYS:
                    idx_taxon = i
                elif idx_ortho is None and h in _ORTHO_KEYS:
                    idx_ortho = i
                elif idx_asm is None and h in _ASSEMBLY_KEYS:
                    idx_asm = i

    if not header_used:
        idx_seed, idx_taxon, idx_ortho = 0, 1, 2
        idx_asm = 3 if len(first) > 3 else None
    if idx_seed is None or idx_taxon is None or idx_ortho is None:
        raise OrthologParseError(
            f"Could not identify seed/taxon/ortholog columns in {path}; use --columns."
        )

    if score_column:
        header_norm = [_norm(c) for c in first]
        try:
            idx_score = header_norm.index(_norm(score_column))
        except ValueError as exc:
            raise OrthologParseError(
                f"--score-column {score_column!r} not found in the header of {path}: {first}"
            ) from exc
        if not header_used:
            raise OrthologParseError("--score-column needs a header row in the ortholog table")

    body = lines[1:] if header_used else lines
    for line in body:
        cols = line.split("\t")
        need = max(
            i for i in (idx_seed, idx_taxon, idx_ortho, idx_asm, idx_score) if i is not None
        )
        if len(cols) <= need:
            continue
        seed = cols[idx_seed].strip()
        taxon = cols[idx_taxon].strip()
        ortho = cols[idx_ortho].strip()
        assembly = cols[idx_asm].strip() if idx_asm is not None else ""

        if ortho.lower() in skip or seed.lower() in skip:
            continue

        decomposed = split_phyloprofile_id(ortho)
        if decomposed:
            ortho, derived_assembly = decomposed
            if not assembly and derived_assembly:
                assembly = f"{assembly_prefix}{derived_assembly}" if assembly_prefix else derived_assembly

        if not seed or not taxon or not ortho:
            continue

        score = None
        if idx_score is not None:
            try:
                score = float(cols[idx_score])
            except (ValueError, IndexError):
                score = None

        rows.append(
            OrthologRow(
                seed_id=seed,
                taxon_id=taxon,
                ortholog_id=ortho,
                assembly_id=assembly,
                score=score,
            )
        )

    if not rows:
        raise OrthologParseError(f"No usable ortholog rows in {path}")
    return rows


def read_seed_list(path: str) -> Tuple[List[str], Dict[str, str]]:
    """Read an ordered seed list: one seed per line.

    Blank lines and ``#`` comments are ignored.  An optional second column
    (tab- or whitespace-separated) is taken as the short label drawn inside the
    gene boxes, so one file can carry both the order and the gene symbols::

        WP_000730797.1    hyp1
        WP_000234567.1    pilB
        WP_000986576.1    M23

    The order in the file is the reference order and is used verbatim.
    """
    if not os.path.exists(path):
        raise OrthologParseError(f"Seed list not found: {path}")

    seeds: List[str] = []
    labels: Dict[str, str] = {}
    seen = set()
    with open(path, "r", encoding="utf-8") as handle:
        for lineno, raw in enumerate(handle, 1):
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            cols = line.split("\t") if "\t" in line else line.split()
            seed = cols[0].strip()
            if not seed:
                continue
            if _norm(seed) in {"seed_id", "seedid", "geneid", "gene_id", "seed"} and lineno == 1:
                continue  # tolerate a header line
            if seed in seen:
                continue  # a repeated seed would break the rank mapping
            seen.add(seed)
            seeds.append(seed)
            if len(cols) > 1 and cols[1].strip():
                labels[seed] = cols[1].strip()

    if not seeds:
        raise OrthologParseError(f"No seeds found in {path}")
    return seeds, labels


def read_region_definitions(path: str) -> List[Tuple[str, List[str]]]:
    """Read ``region_id <tab> A,B,C,D`` (or ``region_id <tab> A <tab> B ...``)."""
    regions: List[Tuple[str, List[str]]] = []
    with open(path, "r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 2:
                cols = line.split()
            if len(cols) < 2:
                continue
            if _norm(cols[0]) in {"region_id", "regionid", "region"}:
                continue
            region_id = cols[0]
            if len(cols) == 2 and ("," in cols[1] or " " in cols[1]):
                seeds = [s for s in re.split(r"[,\s]+", cols[1]) if s]
            else:
                seeds = [s for s in cols[1:] if s]
            if seeds:
                regions.append((region_id, seeds))
    if not regions:
        raise OrthologParseError(f"No region definitions found in {path}")
    return regions


def build_reference_region(
    region_id: str,
    seeds: Sequence[str],
    reference_genome=None,
    *,
    infer_order: bool = False,
) -> ReferenceRegion:
    """Attach reference coordinates to an explicitly ordered seed list.

    ``infer_order`` re-sorts the seeds by their position in the *reference GFF*
    (never by anything from the ortholog table).  It requires every seed to be
    locatable on a single reference contig.
    """
    region = ReferenceRegion(region_id=region_id, seeds=list(seeds))
    if reference_genome is None:
        return region

    region.genome_id = reference_genome.genome_id
    located: Dict[str, object] = {}
    for seed in seeds:
        hits = reference_genome.lookup(seed)
        if hits:
            located[seed] = hits[0]
    region.genes = located  # type: ignore[assignment]

    contigs = {g.contig for g in located.values()}  # type: ignore[attr-defined]
    if len(contigs) == 1:
        region.contig = next(iter(contigs))

    if infer_order:
        if len(located) != len(seeds):
            missing = [s for s in seeds if s not in located]
            raise OrthologParseError(
                "--infer-seed-order-from-reference needs every seed in the reference GFF; "
                f"missing: {', '.join(missing[:10])}"
            )
        if len(contigs) != 1:
            raise OrthologParseError(
                "--infer-seed-order-from-reference needs all seeds on one reference contig; "
                f"found {len(contigs)}: {sorted(contigs)}"
            )
        region.seeds = sorted(seeds, key=lambda s: located[s].index)  # type: ignore[attr-defined]

    return region
