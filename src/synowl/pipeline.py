"""End-to-end orchestration: ortholog table + GFFs -> tables + viewer."""

from __future__ import annotations

import collections
import os
import sys
import time
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from .gff_parser import (
    DEFAULT_FEATURE_TYPES,
    DEFAULT_ID_ATTRIBUTES,
    GffParseError,
    load_gff_map,
    parse_gff,
    resolve_gff_path,
)
from .models import Genome, GenomeResult, ReferenceRegion
from .parser import build_reference_region, read_orthologs, read_region_definitions
from .synteny import (
    WINDOW_UNIT_SEEDS,
    SeedWindow,
    SeedWindowError,
    SyntenyParams,
    anchor_reference,
    build_candidates,
    seed_window,
)


@dataclass
class GenomeSpec:
    genome_id: str
    taxon_id: str
    assembly_id: str
    gff_path: Optional[str] = None
    #: assembly id as the resolved GFF file names it (carries the version suffix
    #: even when the ortholog table only had the bare accession)
    display_assembly: Optional[str] = None
    #: False for a genome known only from the GFF map.  Such a genome has no
    #: ortholog rows at all, which matters when two specs turn out to be the
    #: same assembly: the one the table indexed its orthologs under is the only
    #: one that can produce a result.
    from_table: bool = True


@dataclass
class RunConfig:
    orthologs: str
    outdir: str
    reference_seeds: Optional[List[str]] = None
    #: alternative to a seed list: one anchor seed plus a window around it,
    #: read off the reference genome
    window_seed: Optional[str] = None
    window_size: int = 3
    window_unit: str = WINDOW_UNIT_SEEDS
    regions_file: Optional[str] = None
    reference_gff: Optional[str] = None
    reference_id: str = "reference"
    infer_seed_order: bool = False
    #: take seed order, orientation and neighbourhood from the reference genome
    #: whenever the reference is one of the analysed assemblies (the default --
    #: a reference that is only a seed list is unaffected)
    anchor_on_reference: bool = True
    #: keep the reference genome as a comparison row as well; off by default,
    #: because a genome compared with itself is a row of certainties
    keep_reference_row: bool = False
    gff_map: Optional[str] = None
    gff_dir: Optional[str] = None
    gff_pattern: str = "{assembly}.gff"
    id_attributes: Sequence[str] = DEFAULT_ID_ATTRIBUTES
    feature_types: Sequence[str] = DEFAULT_FEATURE_TYPES
    columns: Optional[Sequence[str]] = None
    seed_labels: Optional[str] = None
    inline_labels: Optional[Dict[str, str]] = None
    score_column: Optional[str] = None
    assembly_prefix: str = ""
    params: SyntenyParams = field(default_factory=SyntenyParams)
    max_candidates: int = 8
    quiet: bool = False
    limit_genomes: int = 0
    #: called as progress(stage, done, total) while the run proceeds
    progress: Optional[Callable[[str, int, int], None]] = None
    #: reuse of parsed GFFs across runs (the local app keeps one of these)
    genome_cache: Optional["GenomeCache"] = None


class GenomeCache:
    """Keeps parsed GFFs between runs, under a gene budget.

    The local app changes reference / cutoff / region far more often than it
    changes the GFF set, and parsing is the expensive step -- so re-running is
    near-instant.  The budget stops a very large dataset from eating memory:
    once it is exceeded the cache stops growing and later genomes are re-parsed.
    """

    def __init__(self, gene_budget: int = 2_000_000):
        self.gene_budget = gene_budget
        self._store: Dict[tuple, Genome] = {}
        self.n_genes = 0
        self.hits = 0
        self.misses = 0

    def key(self, path: str, id_attributes, feature_types) -> tuple:
        try:
            stat = os.stat(path)
            stamp = (stat.st_mtime_ns, stat.st_size)
        except OSError:
            stamp = (0, 0)
        return (os.path.abspath(path), stamp, tuple(id_attributes), tuple(feature_types))

    def get(self, key: tuple) -> Optional[Genome]:
        genome = self._store.get(key)
        if genome is None:
            self.misses += 1
        else:
            self.hits += 1
        return genome

    def put(self, key: tuple, genome: Genome) -> None:
        n = sum(len(v) for v in genome.contigs.values())
        if self.n_genes + n > self.gene_budget:
            return
        self._store[key] = genome
        self.n_genes += n

    def clear(self) -> None:
        self._store.clear()
        self.n_genes = 0


def _rebind(genome: Genome, genome_id: str, taxon_id: str, assembly_id: str) -> Genome:
    """A cached parse reused under a different genome's identity (shares data)."""
    if (genome.genome_id, genome.taxon_id, genome.assembly_id) == (genome_id, taxon_id, assembly_id):
        return genome
    return Genome(
        genome_id=genome_id,
        taxon_id=taxon_id,
        assembly_id=assembly_id,
        source=genome.source,
        contigs=genome.contigs,
        by_id=genome.by_id,
    )


@dataclass
class RunResult:
    regions: List[Tuple[ReferenceRegion, List[GenomeResult]]]
    unresolved: List[GenomeSpec]
    reference_genome: object = None
    n_genomes: int = 0


def _log(cfg: RunConfig, *args) -> None:
    if not cfg.quiet:
        print(*args, file=sys.stderr, flush=True)


def collect_genomes(rows) -> List[GenomeSpec]:
    """One GenomeSpec per distinct (taxon, assembly) seen in the ortholog table."""
    seen: Dict[str, GenomeSpec] = {}
    for row in rows:
        gid = row.genome_id
        if gid not in seen:
            seen[gid] = GenomeSpec(genome_id=gid, taxon_id=row.taxon_id, assembly_id=row.assembly_id)
    return [seen[k] for k in sorted(seen)]


def resolve_gff_paths(cfg: RunConfig, genomes: Sequence[GenomeSpec]) -> Tuple[List[GenomeSpec], List[GenomeSpec]]:
    explicit: Dict[str, str] = {}
    if cfg.gff_map:
        for taxon, path, assembly in load_gff_map(cfg.gff_map):
            key = f"{taxon}|{assembly}" if assembly else taxon
            explicit[key] = path
            explicit.setdefault(taxon, path)
            if assembly:
                explicit.setdefault(assembly, path)

    ok: List[GenomeSpec] = []
    bad: List[GenomeSpec] = []
    #: specs that only matched because the taxon id did -- their assembly id is
    #: spelled differently from the map's, which is usually a missing prefix
    loose: set = set()
    for spec in genomes:
        path = explicit.get(spec.genome_id) or explicit.get(spec.assembly_id)
        if path is None and explicit.get(spec.taxon_id):
            path = explicit[spec.taxon_id]
            if spec.assembly_id:
                loose.add(id(spec))
        if path is None and cfg.gff_dir:
            path = resolve_gff_path(
                cfg.gff_dir, cfg.gff_pattern, assembly_id=spec.assembly_id, taxon_id=spec.taxon_id
            )
        if path and os.path.exists(path):
            spec.gff_path = path
            spec.display_assembly = _canonical_assembly(spec.assembly_id, path)
            ok.append(spec)
        else:
            bad.append(spec)

    ok, dropped = _drop_duplicate_spellings(ok, loose)
    bad.extend(dropped)
    return ok, bad


def _drop_duplicate_spellings(
    ok: List[GenomeSpec], loose: set
) -> Tuple[List[GenomeSpec], List[GenomeSpec]]:
    """Collapse specs that are the same assembly under two different names.

    An ortholog table that spells an assembly ``01`` and a GFF map that spells
    it ``ASM01`` produce two specs for one file.  Analysing both would double
    every genome in the output, so one is dropped -- but *which* one decides
    whether the run says anything at all:

    * the spec the **ortholog table** produced is the one its orthologs are
      indexed under, so it is the only one that can yield occurrences;
    * a spec that exists only because the GFF map listed it carries no ortholog
      rows, and keeping it in preference would turn every genome ``missing``.

    So provenance wins, and how the path happened to match is only the
    tiebreak.  Either way the survivor is reported, because the cause is nearly
    always a forgotten ``--assembly-prefix``.
    """
    by_path: Dict[str, List[GenomeSpec]] = {}
    for spec in ok:
        by_path.setdefault(os.path.realpath(spec.gff_path or ""), []).append(spec)

    keep, dropped = [], []
    for specs in by_path.values():
        if len(specs) < 2:
            keep.extend(specs)
            continue
        from_table = [s for s in specs if s.from_table]
        if from_table and len(from_table) < len(specs):
            # the table's own spec is the only one with orthologs behind it
            keep.extend(from_table)
            dropped.extend(s for s in specs if not s.from_table)
            continue
        exact = [s for s in specs if id(s) not in loose]
        if exact and len(exact) < len(specs):
            keep.extend(exact)
            dropped.extend(s for s in specs if id(s) in loose)
            continue
        keep.extend(specs)                # nothing to choose between: keep all
    keep.sort(key=lambda s: s.genome_id)
    return keep, dropped


GFF_EXTS = (".gff3.gz", ".gff.gz", ".gff3", ".gff")


def _stem(name: str) -> str:
    for ext in GFF_EXTS:
        if name.endswith(ext):
            return name[: -len(ext)]
    return name


def gff_names(directory: str, limit: int = 8000) -> List[str]:
    try:
        names = sorted(os.listdir(directory))
    except OSError:
        return []
    return [n for n in names[:limit] if n.endswith(GFF_EXTS)]


def suggest_assembly_prefix(unresolved: Sequence[GenomeSpec], directory: str) -> Tuple[Optional[str], int]:
    """Infer the prefix that would make the assembly ids line up with the file names.

    ``000005845`` in the table vs ``GCF_000005845.1.gff`` on disk is the common
    case (a PhyloProfile id carries the accession without its ``GCF_``), and the
    fix is one flag -- but only if the error says so.
    """
    stems = [_stem(n) for n in gff_names(directory)]
    if not stems:
        return None, 0
    votes: collections.Counter = collections.Counter()
    for spec in unresolved[:60]:
        aid = spec.assembly_id
        if not aid:
            continue
        for stem in stems:
            pos = stem.find(aid)
            if pos > 0:
                votes[stem[:pos]] += 1
                break
    if not votes:
        return None, 0
    prefix = votes.most_common(1)[0][0]
    matched = 0
    for spec in unresolved:
        target = prefix + (spec.assembly_id or "")
        if any(stem == target or stem.startswith(target + ".") for stem in stems):
            matched += 1
    return prefix, matched


def explain_no_match(cfg: RunConfig, unresolved: Sequence[GenomeSpec]) -> str:
    """A resolution failure that tells you what to change."""
    lines = ["No genome could be matched to a GFF file."]
    examples = [g.assembly_id or g.taxon_id for g in unresolved[:3] if (g.assembly_id or g.taxon_id)]
    lines.append(f"  the ortholog table gave {len(unresolved)} genomes"
                 + (f", e.g. assembly ids: {', '.join(examples)}" if examples else ""))

    if cfg.gff_dir:
        names = gff_names(cfg.gff_dir)
        lines.append(f"  {cfg.gff_dir} holds {len(names)} GFF files"
                     + (f", e.g. {', '.join(names[:3])}" if names else " — none found"))
        if not names:
            lines.append("  -> that folder contains no .gff/.gff3 files; is it the right one?")
            return "\n".join(lines)
        lines.append(f"  the pattern {cfg.gff_pattern!r} produced no hit for any of them")
        prefix, matched = suggest_assembly_prefix(unresolved, cfg.gff_dir)
        if prefix and matched:
            lines.append("")
            lines.append(f"  -> adding the assembly prefix {prefix!r} would match "
                         f"{matched} of {len(unresolved)} genomes.")
            lines.append(f"     CLI:  --assembly-prefix {prefix}")
            lines.append("     app:  put it in the \"Assembly prefix\" field")
        else:
            lines.append("  -> check --gff-pattern; {assembly} and {taxon} are substituted, "
                         "and a version suffix is matched automatically")
    elif cfg.gff_map:
        lines.append(f"  --gff-map {cfg.gff_map}: none of its paths exist "
                     "(the file may hold absolute paths from another machine)")
    else:
        lines.append("  no --gff-dir and no --gff-map was given")
    return "\n".join(lines)


def _canonical_assembly(assembly_id: str, gff_path: str) -> Optional[str]:
    """``GCF_000005845`` + ``GCF_000005845.1.gff`` -> ``GCF_000005845.1``."""
    if not assembly_id:
        return None
    base = os.path.basename(gff_path)
    for ext in (".gff3.gz", ".gff.gz", ".gff3", ".gff"):
        if base.endswith(ext):
            base = base[: -len(ext)]
            break
    return base if base.startswith(assembly_id) and base != assembly_id else None


def find_reference_spec(
    cfg: RunConfig, specs: Sequence[GenomeSpec]
) -> Optional[GenomeSpec]:
    """The analysed genome the reference GFF *is*, if it is one of them.

    Matched on the resolved file, never on names: the same assembly is spelled
    half a dozen ways across an ortholog table, a GFF map and a folder listing,
    and the file it resolves to is the one thing they agree on.
    """
    if not cfg.reference_gff:
        return None
    try:
        target = os.path.realpath(cfg.reference_gff)
    except OSError:
        return None
    for spec in specs:
        if not spec.gff_path:
            continue
        try:
            if os.path.realpath(spec.gff_path) == target:
                return spec
        except OSError:
            continue
    return None


def collect_seeds(rows) -> List[str]:
    """Every distinct seed in the ortholog table, in first-seen order."""
    seen: List[str] = []
    known = set()
    for row in rows:
        if row.seed_id not in known:
            known.add(row.seed_id)
            seen.append(row.seed_id)
    return seen


def build_regions(
    cfg: RunConfig, reference_genome, seeds_override: Optional[Sequence[str]] = None
) -> List[ReferenceRegion]:
    definitions: List[Tuple[str, List[str]]] = []
    if seeds_override is not None:
        definitions = [("region1", list(seeds_override))]
    elif cfg.regions_file:
        definitions = read_region_definitions(cfg.regions_file)
    elif cfg.reference_seeds:
        definitions = [("region1", list(cfg.reference_seeds))]
    else:
        raise ValueError("Provide --reference-seeds, --window-seed or --regions")

    labels = dict(cfg.inline_labels or {})
    if cfg.seed_labels:
        with open(cfg.seed_labels, "r", encoding="utf-8") as handle:
            for raw in handle:
                cols = raw.rstrip("\n").split("\t")
                if len(cols) >= 2 and cols[0].strip():
                    labels[cols[0].strip()] = cols[1].strip()

    regions = []
    for rid, seeds in definitions:
        region = build_reference_region(
            rid, seeds, reference_genome, infer_order=cfg.infer_seed_order
        )
        region.labels = {s: labels[s] for s in region.seeds if s in labels}
        regions.append(region)
    return regions


def run(cfg: RunConfig) -> RunResult:
    t0 = time.time()
    rows = read_orthologs(
        cfg.orthologs,
        columns=cfg.columns,
        score_column=cfg.score_column,
        assembly_prefix=cfg.assembly_prefix,
    )
    _log(cfg, f"[1/5] ortholog table: {len(rows)} rows")

    genomes = collect_genomes(rows)
    if cfg.gff_map:
        # taxa listed in the GFF map but absent from the ortholog table are still
        # analysed, so that a genome with no ortholog at all shows up as "missing"
        known = {g.genome_id for g in genomes}
        for taxon, _path, assembly in load_gff_map(cfg.gff_map):
            gid = f"{taxon}|{assembly}" if assembly else taxon
            if gid not in known:
                known.add(gid)
                genomes.append(GenomeSpec(genome_id=gid, taxon_id=taxon,
                                          assembly_id=assembly, from_table=False))
        genomes.sort(key=lambda g: g.genome_id)
    ok, bad = resolve_gff_paths(cfg, genomes)
    if cfg.limit_genomes:
        ok = ok[: cfg.limit_genomes]
    if cfg.progress:
        cfg.progress("resolve", len(ok), len(ok))
    _log(cfg, f"[2/5] genomes: {len(ok)} with a GFF, {len(bad)} unresolved")
    if not ok:
        raise RuntimeError(explain_no_match(cfg, bad))

    # A table and a map that spell the same assembly differently produce one
    # spec per spelling; the duplicate was dropped above, but the cause is
    # worth naming, because it is nearly always a forgotten prefix.
    kept = {os.path.realpath(spec.gff_path or ""): spec for spec in ok}
    duplicates = [spec for spec in bad
                  if spec.gff_path and os.path.realpath(spec.gff_path) in kept]
    if duplicates:
        gone = duplicates[0]
        survivor = kept[os.path.realpath(gone.gff_path)]
        message = (f"       ! {len(duplicates)} duplicate genome(s) collapsed: the ortholog "
                   f"table and the GFF source name the same assembly differently "
                   f"({survivor.assembly_id!r} and {gone.assembly_id!r}). Results use "
                   f"{survivor.assembly_id!r}")
        # the prefix is whichever spelling is the longer of the two
        long, short = sorted((survivor.assembly_id or "", gone.assembly_id or ""), key=len,
                             reverse=True)
        if not cfg.assembly_prefix and short and long.endswith(short) and long != short:
            message += (f"; --assembly-prefix {long[: -len(short)]!r} would make them "
                        f"match the GFF file names")
        _log(cfg, message + ".")

    # seed -> orthologs, per genome.  Built before the reference is anchored:
    # the reference is located through the very same ortholog table as everyone
    # else, because it almost never carries the seed ids itself.
    index: Dict[str, Dict[str, List[str]]] = {}
    scores: Dict[str, Dict[Tuple[str, str], float]] = {}
    n_scored = 0
    for row in rows:
        index.setdefault(row.genome_id, {}).setdefault(row.seed_id, []).append(row.ortholog_id)
        if row.score is not None:
            scores.setdefault(row.genome_id, {})[(row.seed_id, row.ortholog_id)] = row.score
            n_scored += 1

    reference_genome = None
    ref_spec = find_reference_spec(cfg, ok)
    if cfg.reference_gff:
        reference_genome = parse_gff(
            cfg.reference_gff,
            genome_id=cfg.reference_id,
            taxon_id=cfg.reference_id,
            assembly_id=(ref_spec.display_assembly or ref_spec.assembly_id) if ref_spec else "",
            id_attributes=cfg.id_attributes,
            feature_types=cfg.feature_types,
        )
        _log(cfg, f"[3/5] reference {cfg.reference_id}: "
                  f"{sum(len(v) for v in reference_genome.contigs.values())} genes "
                  f"on {len(reference_genome.contigs)} contigs")
    else:
        _log(cfg, "[3/5] no reference GFF supplied (strand comparison disabled)")

    # One seed plus a window: the seed list is read off the reference, which is
    # the only place where "upstream" and "downstream" mean anything.
    window = None
    if cfg.window_seed:
        if reference_genome is None:
            raise SeedWindowError(
                "--window-seed needs --reference-gff: upstream and downstream are "
                "positions in a genome, and without one there is nowhere to count."
            )
        window = seed_window(
            reference_genome,
            index.get(ref_spec.genome_id, {}) if ref_spec else {},
            collect_seeds(rows),
            cfg.window_seed,
            cfg.window_size,
            cfg.window_unit,
        )
        _log(cfg, f"       window: {cfg.window_seed} \u00b1 {cfg.window_size} "
                  f"{cfg.window_unit} on {window.contig} -> {len(window.seeds)} seeds "
                  f"over {window.n_genes_spanned} genes")
        if len(window.seeds) < 2:
            _log(cfg, "       ! fewer than 2 seeds in the window: there is no gene "
                      "order to judge. Widen it, or use --window-unit seeds.")

    regions = build_regions(cfg, reference_genome,
                            seeds_override=window.seeds if window else None)

    # The reference is a genome, not an idealised seed list: let it dictate the
    # seed order, the reading direction and the genes in between.
    anchored = False
    if reference_genome is not None and ref_spec is not None and cfg.anchor_on_reference:
        ref_seed_map = index.get(ref_spec.genome_id, {})
        for region in regions:
            if anchor_reference(region, reference_genome, ref_seed_map, cfg.params,
                                scores.get(ref_spec.genome_id)):
                anchored = True
        if anchored and not cfg.keep_reference_row:
            # comparing the reference with itself only restates the reference
            ok = [spec for spec in ok if spec is not ref_spec]

    for region in regions:
        _log(cfg, f"       region {region.region_id}: {region.n_seeds} seeds "
                  f"[{' '.join(region.seeds[:12])}{' …' if region.n_seeds > 12 else ''}]")
        if region.context_genes:
            _log(cfg, f"       order and orientation taken from the reference"
                      f"{' (reversed vs the seed list)' if region.reversed_vs_input else ''}"
                      f"; {len(region.context_genes)} genes on {region.contig}")
    if anchored and not cfg.keep_reference_row:
        _log(cfg, f"       {ref_spec.genome_id} is the reference: its own row is omitted")

    if cfg.score_column:
        _log(cfg, f"       ortholog scores from {cfg.score_column!r}: {n_scored}/{len(rows)} rows")

    results: Dict[str, List[GenomeResult]] = {r.region_id: [] for r in regions}
    failures = 0
    for n, spec in enumerate(ok, 1):
        assembly = spec.display_assembly or spec.assembly_id
        try:
            genome = None
            ckey = None
            if cfg.genome_cache is not None:
                ckey = cfg.genome_cache.key(spec.gff_path, cfg.id_attributes, cfg.feature_types)
                cached = cfg.genome_cache.get(ckey)
                if cached is not None:
                    genome = _rebind(cached, spec.genome_id, spec.taxon_id, assembly)
            if genome is None:
                genome = parse_gff(
                    spec.gff_path,
                    genome_id=spec.genome_id,
                    taxon_id=spec.taxon_id,
                    assembly_id=assembly,
                    id_attributes=cfg.id_attributes,
                    feature_types=cfg.feature_types,
                )
                if ckey is not None:
                    cfg.genome_cache.put(ckey, genome)
        except GffParseError as exc:
            failures += 1
            bad.append(spec)
            _log(cfg, f"       ! {spec.genome_id}: {exc}")
            continue
        seed_map = index.get(spec.genome_id, {})
        for region in regions:
            results[region.region_id].append(
                build_candidates(
                    region, genome, seed_map, cfg.params, scores.get(spec.genome_id)
                )
            )
        if cfg.progress:
            cfg.progress("analyse", n, len(ok))
        if not cfg.quiet and (n % 200 == 0 or n == len(ok)):
            _log(cfg, f"[4/5] analysed {n}/{len(ok)} genomes")

    _log(cfg, f"[5/5] done in {time.time()-t0:.1f}s"
              + (f" ({failures} GFF parse failures)" if failures else ""))

    return RunResult(
        regions=[(r, results[r.region_id]) for r in regions],
        unresolved=bad,
        reference_genome=reference_genome,
        n_genomes=len(ok),
    )


def write_unresolved(outdir: str, unresolved: Sequence[GenomeSpec]) -> None:
    if not unresolved:
        return
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "unresolved_genomes.tsv"), "w", encoding="utf-8") as handle:
        handle.write("genome_id\ttaxon_id\tassembly_id\treason\n")
        for spec in unresolved:
            handle.write(f"{spec.genome_id}\t{spec.taxon_id}\t{spec.assembly_id}\tno_gff_file\n")
