"""Command line interface.

    python -m synowl app                      # local GUI, no uploads
    python -m synowl run --orthologs ... --gff-dir ... --reference-seeds seeds.txt
    python -m synowl serve results/
"""

from __future__ import annotations

import argparse
import os
import sys
from typing import List, Optional, Sequence

from .gff_parser import DEFAULT_FEATURE_TYPES, DEFAULT_ID_ATTRIBUTES
from .output import build_json_payload, write_all
from .parser import OrthologParseError, read_seed_list
from .pipeline import RunConfig, run, write_unresolved
from .synteny import WINDOW_UNIT_SEEDS, WINDOW_UNITS, SeedWindowError, SyntenyParams
from .visualization import render_viewer, serve
from . import __version__


def _csv(value: str) -> List[str]:
    return [v.strip() for v in value.replace(",", " ").split() if v.strip()]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="synowl",
        description="SynOWL - Orthologous Window Locator: gene-level synteny of small seed "
                    "neighbourhoods across many taxa.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--version", action="version", version=f"synowl {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    run_p = sub.add_parser("run", help="analyse and build the viewer",
                           formatter_class=argparse.ArgumentDefaultsHelpFormatter)

    io_g = run_p.add_argument_group("input")
    io_g.add_argument("--orthologs", required=True,
                      help="tab-delimited seed_id/taxon_id/ortholog_id[/assembly_id] table")
    io_g.add_argument("--columns", type=_csv, default=None,
                      help="explicit column names, e.g. geneID,ncbiID,orthoID,assembly")
    io_g.add_argument("--assembly-prefix", default="",
                      help="prepended to assembly ids decomposed out of composite "
                           "PhyloProfile ortholog ids, e.g. GCF_ so ESCCO@562@000005845 "
                           "resolves to GCF_000005845*.gff")
    io_g.add_argument("--score-column", default=None,
                      help="numeric column with orthology confidence (e.g. fDOG's FAS_F); "
                           "used as a late tiebreak between candidate regions and to flag "
                           "dispersed copies scoring below the in-region copy")
    io_g.add_argument("--gff-map", default=None, help="taxon_id<TAB>gff_path[<TAB>assembly_id]")
    io_g.add_argument("--gff-dir", default=None, help="directory holding one GFF per assembly")
    io_g.add_argument("--gff-pattern", default="{assembly}.gff",
                      help="file name pattern inside --gff-dir; {assembly} and {taxon} expand")
    io_g.add_argument("--reference-gff", default=None, help="GFF of the reference species")
    io_g.add_argument("--reference-id", default="reference", help="label for the reference row")

    seed_g = run_p.add_argument_group("reference neighbourhood")
    seed_g.add_argument("--reference-seeds", default=None,
                        help="ordered seeds: either a FILE with one seed per line "
                             "(optional second column = short label) or an inline "
                             "comma/space separated list. The order is used verbatim "
                             "and is never inferred from the ortholog table.")
    seed_g.add_argument("--reference-seeds-file", default=None,
                        help="same as --reference-seeds but always read as a file")
    seed_g.add_argument("--window-seed", default=None, metavar="SEED",
                        help="instead of a seed list: one anchor seed, with "
                             "--window-size neighbours taken on each side of it "
                             "in the reference genome (needs --reference-gff)")
    seed_g.add_argument("--window-size", type=int, default=3, metavar="N",
                        help="how many neighbours --window-seed takes on each side")
    seed_g.add_argument("--window-unit", choices=list(WINDOW_UNITS),
                        default=WINDOW_UNIT_SEEDS,
                        help="what --window-size counts: 'seeds' = neighbouring genes "
                             "that have orthologs in the input ortholog table, so the "
                             "window always yields 2N+1 usable seeds; 'genes' = physical "
                             "neighbours on the reference contig, of which the ones in "
                             "the input ortholog table become seeds")
    seed_g.add_argument("--regions", default=None,
                        help="file with several neighbourhoods: region_id<TAB>A,B,C,D")
    seed_g.add_argument("--seed-labels", default=None,
                        help="seed_id<TAB>short_label file; short labels are drawn inside the "
                             "gene boxes (default: the seed id if <=4 chars, else its rank)")
    seed_g.add_argument("--infer-seed-order-from-reference", action="store_true",
                        help="re-order the given seeds by their position in --reference-gff "
                             "(only needed when the reference GFF carries the seed ids "
                             "themselves; otherwise this happens automatically)")
    seed_g.add_argument("--keep-seed-order", action="store_true",
                        help="keep the seed list order even when the reference is one of the "
                             "analysed assemblies (default: seed order, reading direction and "
                             "the genes in between all come from the reference genome)")
    seed_g.add_argument("--keep-reference-row", action="store_true",
                        help="also draw the reference genome as a comparison row "
                             "(default: omitted, it would only restate the reference line)")

    gff_g = run_p.add_argument_group("GFF interpretation")
    gff_g.add_argument("--id-attributes", type=_csv, default=list(DEFAULT_ID_ATTRIBUTES),
                       help="attribute keys carrying the gene identifier, highest priority first")
    gff_g.add_argument("--feature-types", type=_csv, default=list(DEFAULT_FEATURE_TYPES),
                       help="GFF column-3 types to use as genes")

    alg_g = run_p.add_argument_group("algorithm")
    alg_g.add_argument("--distance-cutoff", type=int, default=3,
                       help="max number of extra genes allowed between consecutive seed "
                            "orthologs, beyond the genes the reference has between the "
                            "same two seeds (see --absolute-gaps)")
    alg_g.add_argument("--absolute-gaps", action="store_true",
                       help="count every intervening gene against the cutoff and the "
                            "candidate gap, ignoring the spacing in the reference")
    alg_g.add_argument("--max-candidate-gap", type=int, default=None,
                       help="clustering gap that separates candidate regions: seeds "
                            "further apart than this start a new candidate "
                            "(default: auto = max(10, 3x cutoff)); also caps the "
                            "viewer's slider")
    alg_g.add_argument("--flank", type=int, default=0,
                       help="extra context genes drawn outside the two anchors")
    alg_g.add_argument("--max-interval-genes", type=int, default=400,
                       help="hard cap on genes kept per candidate interval")
    alg_g.add_argument("--paralog-score-margin", type=float, default=0.05,
                       help="a dispersed copy scoring this far below the in-region copy of the "
                            "same seed is flagged likely_paralog (needs --score-column)")
    alg_g.add_argument("--max-ghosts", type=int, default=12,
                       help="dispersed copies kept per candidate for the viewer's ghost lane")
    alg_g.add_argument("--max-candidates", type=int, default=8,
                       help="alternative candidate regions kept per genome in the JSON payload")

    out_g = run_p.add_argument_group("output")
    out_g.add_argument("--output", "-o", default="results", help="output directory")
    out_g.add_argument("--title", default=None, help="viewer title")
    out_g.add_argument("--viewer-mode", choices=("inline", "external", "none"), default="inline",
                       help="inline = single self-contained HTML; external = fetch synteny.json")
    out_g.add_argument("--parquet", action="store_true", help="also write Parquet (needs pyarrow)")
    out_g.add_argument("--limit-genomes", type=int, default=0, help="debug: stop after N genomes")
    out_g.add_argument("--quiet", "-q", action="store_true")

    link_g = run_p.add_argument_group(
        "external links (clickable in the viewer's gene info panel; {id} is substituted)")
    link_g.add_argument("--link-protein",
                        default="https://www.ncbi.nlm.nih.gov/protein/{id}",
                        help="gene / protein identifier")
    link_g.add_argument("--link-assembly",
                        default="https://www.ncbi.nlm.nih.gov/datasets/genome/{id}/",
                        help="assembly accession")
    link_g.add_argument("--link-contig",
                        default="https://www.ncbi.nlm.nih.gov/nuccore/{id}",
                        help="contig / replicon accession")
    link_g.add_argument("--link-taxon",
                        default="https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={id}",
                        help="taxon id (a leading non-numeric prefix such as 'ncbi' is stripped)")
    link_g.add_argument("--link-search",
                        default="https://www.ncbi.nlm.nih.gov/search/all/?term={id}",
                        help="catch-all search link, useful when an id is a locus tag")
    link_g.add_argument("--no-links", action="store_true",
                        help="disable every external link in the viewer")

    app_p = sub.add_parser(
        "app",
        help="local no-upload GUI: pick inputs, run, and view in one page",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    app_p.add_argument("--port", type=int, default=8770)
    app_p.add_argument("--host", default="127.0.0.1",
                       help="loopback only; the path fields read any file you can read")
    app_p.add_argument("--no-browser", action="store_true")
    app_p.add_argument("--root", default=None,
                       help="restrict the file browser to this directory")
    app_p.add_argument("--cache-genes", type=int, default=2_000_000,
                       help="gene budget for keeping parsed GFFs between runs")

    serve_p = sub.add_parser("serve", help="serve a results directory over HTTP")
    serve_p.add_argument("directory", nargs="?", default="results")
    serve_p.add_argument("--port", type=int, default=8765)
    serve_p.add_argument("--no-browser", action="store_true")

    return parser


def cmd_run(args: argparse.Namespace) -> int:
    seeds, inline_labels = None, {}
    seed_source = args.reference_seeds_file or args.reference_seeds
    if seed_source and (args.reference_seeds_file or os.path.exists(seed_source)):
        try:
            seeds, inline_labels = read_seed_list(seed_source)
        except OrthologParseError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        if not args.quiet:
            print(f"seed list: {len(seeds)} seeds from {seed_source}"
                  + (f" ({len(inline_labels)} labels)" if inline_labels else ""),
                  file=sys.stderr)
    elif seed_source:
        seeds = _csv(seed_source)

    if seeds and args.window_seed:
        print("error: --window-seed replaces a seed list; give one or the other",
              file=sys.stderr)
        return 2
    if not seeds and not args.regions and not args.window_seed:
        print("error: give --reference-seeds (file or list), --window-seed or --regions",
              file=sys.stderr)
        return 2
    if args.window_seed and not args.reference_gff:
        print("error: --window-seed needs --reference-gff to count neighbours in",
              file=sys.stderr)
        return 2
    if not args.gff_map and not args.gff_dir:
        print("error: give --gff-map or --gff-dir", file=sys.stderr)
        return 2
    if args.infer_seed_order_from_reference and not args.reference_gff:
        print("error: --infer-seed-order-from-reference needs --reference-gff", file=sys.stderr)
        return 2

    params = SyntenyParams.create(
        distance_cutoff=args.distance_cutoff,
        max_candidate_gap=args.max_candidate_gap,
        flank=args.flank,
        max_interval_genes=args.max_interval_genes,
        paralog_score_margin=args.paralog_score_margin,
        max_ghosts=args.max_ghosts,
        relative_gaps=not args.absolute_gaps,
    )
    cfg = RunConfig(
        orthologs=args.orthologs,
        outdir=args.output,
        reference_seeds=seeds,
        window_seed=args.window_seed,
        window_size=args.window_size,
        window_unit=args.window_unit,
        inline_labels=inline_labels,
        regions_file=args.regions,
        reference_gff=args.reference_gff,
        reference_id=args.reference_id,
        infer_seed_order=args.infer_seed_order_from_reference,
        anchor_on_reference=not args.keep_seed_order,
        keep_reference_row=args.keep_reference_row,
        gff_map=args.gff_map,
        gff_dir=args.gff_dir,
        gff_pattern=args.gff_pattern,
        id_attributes=args.id_attributes,
        feature_types=args.feature_types,
        columns=args.columns,
        seed_labels=args.seed_labels,
        score_column=args.score_column,
        assembly_prefix=args.assembly_prefix,
        params=params,
        max_candidates=args.max_candidates,
        quiet=args.quiet,
        limit_genomes=args.limit_genomes,
    )

    links = {} if args.no_links else {
        "protein": args.link_protein,
        "assembly": args.link_assembly,
        "contig": args.link_contig,
        "taxon": args.link_taxon,
        "search": args.link_search,
    }

    try:
        result = run(cfg)
    except SeedWindowError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    counts = write_all(args.output, result.regions, params,
                       max_candidates=args.max_candidates, links=links)
    write_unresolved(args.output, result.unresolved)

    if args.parquet:
        from .output import GENE_COLUMNS, LINK_COLUMNS, REGION_COLUMNS, gene_rows, link_rows, region_rows, write_parquet
        tables = {}
        for region, results in result.regions:
            tables["regions"] = (REGION_COLUMNS, region_rows(region, results, params.distance_cutoff))
            tables["genes"] = (GENE_COLUMNS, gene_rows(region, results, params.distance_cutoff))
            tables["links"] = (LINK_COLUMNS, link_rows(region, results, params.distance_cutoff))
        written = write_parquet(args.output, tables)
        if not written:
            print("note: pyarrow not installed, Parquet skipped", file=sys.stderr)

    viewer = None
    if args.viewer_mode != "none":
        payload = build_json_payload(result.regions, params,
                                     max_candidates=args.max_candidates, links=links)
        title = args.title or f"Synteny · {os.path.basename(args.orthologs)}"
        viewer = render_viewer(
            payload,
            os.path.join(args.output, "viewer.html"),
            title=title,
            mode=args.viewer_mode,
        )

    if not args.quiet:
        print("\nwrote:", file=sys.stderr)
        for name, n in counts.items():
            path = os.path.join(args.output, name)
            size = os.path.getsize(path) / 1e6
            print(f"  {path:<52} {n:>8} rows  {size:6.2f} MB", file=sys.stderr)
        if result.unresolved:
            print(f"  {os.path.join(args.output, 'unresolved_genomes.tsv'):<52} "
                  f"{len(result.unresolved):>8} genomes without a GFF", file=sys.stderr)
        if viewer:
            size = os.path.getsize(viewer) / 1e6
            print(f"  {viewer:<52} {'':>8}       {size:6.2f} MB", file=sys.stderr)
            if args.viewer_mode == "inline":
                print(f"\nopen it directly:  open {viewer}", file=sys.stderr)
            else:
                print(f"\nstart a server:    python -m synowl serve {args.output}", file=sys.stderr)
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "run":
        return cmd_run(args)
    if args.command == "app":
        from .webapp import serve_app

        serve_app(host=args.host, port=args.port, open_browser=not args.no_browser,
                  root=args.root, cache_budget=args.cache_genes)
        return 0
    if args.command == "serve":
        serve(args.directory, port=args.port, open_browser=not args.no_browser)
        return 0
    return 2


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
