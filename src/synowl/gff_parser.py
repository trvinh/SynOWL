"""GFF3 parsing.

The parser is deliberately tolerant: GFF files differ wildly in which attribute
carries the identifier that an orthology table refers to.  The caller supplies
an ordered list of attribute keys (``--id-attributes``); the first one present
on a feature becomes the gene's *primary* identifier, and **every** value found
for **any** of the listed keys is registered as an alias so that lookups succeed
regardless of which flavour of identifier the ortholog table uses.

Multi-line features (e.g. multi-exon CDS sharing one identifier) are merged into
a single gene spanning ``min(start) .. max(end)``.
"""

from __future__ import annotations

import gzip
import io
import os
import re
from typing import Dict, Iterable, List, Optional, Sequence, Tuple
from urllib.parse import unquote

from .models import Gene, Genome

#: Tried in this order unless the user overrides it.
DEFAULT_ID_ATTRIBUTES: Tuple[str, ...] = (
    "protein_id",
    "locus_tag",
    "ID",
    "gene_id",
    "Name",
    "Parent",
)

DEFAULT_FEATURE_TYPES: Tuple[str, ...] = ("CDS",)

#: Prefixes NCBI adds to ``ID=``/``Parent=`` values; stripped to build aliases.
_ID_PREFIXES = ("cds-", "gene-", "rna-", "id-", "exon-")

_ATTR_SPLIT = re.compile(r"\s*;\s*")


class GffParseError(RuntimeError):
    pass


def _open_text(path: str):
    if path.endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def parse_attributes(blob: str) -> Dict[str, str]:
    """Parse the 9th GFF column into a dict (last value wins for repeats)."""
    attrs: Dict[str, str] = {}
    for chunk in _ATTR_SPLIT.split(blob.strip()):
        if not chunk:
            continue
        if "=" in chunk:
            key, _, value = chunk.partition("=")
        elif " " in chunk:  # GTF-ish fallback
            key, _, value = chunk.partition(" ")
            value = value.strip().strip('"')
        else:
            continue
        key = key.strip()
        if key and key not in attrs:
            attrs[key] = unquote(value.strip())
        elif key:
            attrs[key] = unquote(value.strip())
    return attrs


def _strip_prefix(value: str) -> str:
    for prefix in _ID_PREFIXES:
        if value.startswith(prefix):
            return value[len(prefix) :]
    return value


def _aliases_for(attrs: Dict[str, str], id_attributes: Sequence[str]) -> List[str]:
    out: List[str] = []
    for key in id_attributes:
        raw = attrs.get(key)
        if not raw:
            continue
        for value in raw.split(","):
            value = value.strip()
            if not value:
                continue
            if value not in out:
                out.append(value)
            stripped = _strip_prefix(value)
            if stripped != value and stripped not in out:
                out.append(stripped)
    return out


def parse_gff(
    path: str,
    *,
    genome_id: str,
    taxon_id: str = "",
    assembly_id: str = "",
    id_attributes: Sequence[str] = DEFAULT_ID_ATTRIBUTES,
    feature_types: Sequence[str] = DEFAULT_FEATURE_TYPES,
    fallback_feature_types: Sequence[str] = ("gene",),
) -> Genome:
    """Read one GFF3 file into a :class:`Genome`.

    ``feature_types`` is matched case-insensitively.  If it yields no features at
    all, ``fallback_feature_types`` is tried before giving up, which keeps the
    tool usable on annotation files that only carry ``gene`` rows.
    """
    if not os.path.exists(path):
        raise GffParseError(f"GFF file not found: {path}")

    wanted = {t.lower() for t in feature_types}
    fallback = {t.lower() for t in fallback_feature_types}

    def _scan(types: set) -> Dict[str, Dict[str, dict]]:
        # contig -> primary_id -> record
        collected: Dict[str, Dict[str, dict]] = {}
        with _open_text(path) as handle:
            for line in handle:
                if not line or line[0] == "#":
                    continue
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 9:
                    continue
                if cols[2].lower() not in types:
                    continue
                try:
                    start = int(cols[3])
                    end = int(cols[4])
                except ValueError:
                    continue
                attrs = parse_attributes(cols[8])
                aliases = _aliases_for(attrs, id_attributes)
                if not aliases:
                    continue
                # NCBI-style ID=cds-WP_123.1 displays as WP_123.1; both forms
                # stay in `aliases`, so lookups succeed either way.
                primary = _strip_prefix(aliases[0])
                contig = cols[0]
                bucket = collected.setdefault(contig, {})
                rec = bucket.get(primary)
                if rec is None:
                    bucket[primary] = {
                        "start": start,
                        "end": end,
                        "strand": cols[6] if cols[6] in "+-" else ".",
                        "aliases": aliases,
                        "name": attrs.get("Name", "") or attrs.get("gene", ""),
                        "product": attrs.get("product", "") or attrs.get("Note", ""),
                        "feature": cols[2],
                    }
                else:
                    rec["start"] = min(rec["start"], start)
                    rec["end"] = max(rec["end"], end)
                    for alias in aliases:
                        if alias not in rec["aliases"]:
                            rec["aliases"].append(alias)
        return collected

    collected = _scan(wanted)
    if not collected and fallback:
        collected = _scan(fallback)
    if not collected:
        raise GffParseError(
            f"No features of type {sorted(wanted)} with a usable identifier in {path}. "
            f"Try --feature-types / --id-attributes."
        )

    genome = Genome(
        genome_id=genome_id,
        taxon_id=taxon_id or genome_id,
        assembly_id=assembly_id,
        source=path,
    )

    for contig in sorted(collected):
        records = collected[contig]
        ordered = sorted(records.items(), key=lambda kv: (kv[1]["start"], kv[1]["end"], kv[0]))
        genes: List[Gene] = []
        for index, (primary, rec) in enumerate(ordered):
            gene = Gene(
                gene_id=primary,
                contig=contig,
                start=rec["start"],
                end=rec["end"],
                strand=rec["strand"],
                index=index,
                name=rec["name"],
                product=rec["product"],
                feature=rec["feature"],
            )
            genes.append(gene)
            for alias in rec["aliases"]:
                genome.by_id.setdefault(alias, []).append(gene)
        genome.contigs[contig] = genes

    return genome


def load_gff_map(path: str) -> List[Tuple[str, str]]:
    """Read a two/three column ``taxon_id <tab> gff_path [<tab> assembly_id]`` map.

    A relative path is resolved against the **map file's own directory** when
    that finds a file, and against the working directory otherwise.  Taking it
    relative to the map is what makes a map portable: it can then sit beside its
    GFFs and be read from anywhere, instead of only from the one directory its
    author happened to be in.  The fallback keeps older, cwd-relative maps
    working.
    """
    base = os.path.dirname(os.path.abspath(path))
    pairs: List[Tuple[str, str, str]] = []
    with open(path, "r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) == 1:
                cols = line.split()
            if len(cols) < 2:
                continue
            if cols[0].lower() in {"taxon_id", "taxonid", "taxon"} and not pairs:
                continue  # header
            taxon, gff = cols[0], cols[1]
            if not os.path.isabs(gff):
                beside = os.path.join(base, gff)
                if os.path.exists(beside):
                    gff = beside
            assembly = cols[2] if len(cols) > 2 else ""
            pairs.append((taxon, gff, assembly))
    return pairs  # type: ignore[return-value]


def resolve_gff_path(
    directory: str,
    pattern: str,
    *,
    assembly_id: str = "",
    taxon_id: str = "",
) -> Optional[str]:
    """Resolve ``pattern`` (supports ``{assembly}`` / ``{taxon}``) inside ``directory``.

    Falls back to a glob on the assembly accession without its version suffix, so
    ``GCF_000005845`` finds ``GCF_000005845.1.gff`` or ``.2.gff``.
    """
    import glob as _glob

    candidate = os.path.join(directory, pattern.format(assembly=assembly_id, taxon=taxon_id))
    if os.path.exists(candidate):
        return candidate

    if assembly_id:
        stem = assembly_id.split(".")[0]
        for ext in (".gff", ".gff3", ".gff.gz", ".gff3.gz"):
            hits = sorted(_glob.glob(os.path.join(directory, f"{stem}*{ext}")))
            if hits:
                return hits[0]
    if taxon_id:
        for ext in (".gff", ".gff3", ".gff.gz", ".gff3.gz"):
            hits = sorted(_glob.glob(os.path.join(directory, f"{taxon_id}*{ext}")))
            if hits:
                return hits[0]
    return None
