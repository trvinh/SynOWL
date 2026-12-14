"""A local, no-upload web app.

``python -m synowl app`` starts a server on 127.0.0.1 and opens a browser.
You point it at files **where they already are** -- nothing is uploaded, nothing
is copied, and nothing is written to disk until you press *Save results*.

Design notes:

* No multipart, so no third-party web framework is needed: every endpoint is a
  JSON GET or POST over :mod:`http.server`.
* ``/api/scan`` parses the GFFs once and ranks the assemblies by how well each
  would serve as the reference (seeds found, contigs used, span in genes).  The
  parses are kept in a :class:`~synowl.pipeline.GenomeCache`, so the run
  that follows -- and every re-run with a different reference, cutoff or region
  -- skips the expensive step.
* Bound to loopback by default.  The path fields are arbitrary filesystem reads,
  which is fine when the server *is* you and unacceptable otherwise; exposing
  the app takes a deliberate flag.
"""

from __future__ import annotations

import json
import os
import threading
import traceback
import uuid
from dataclasses import dataclass, field
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from typing import Any, Dict, List, Optional, Tuple

from .gff_parser import DEFAULT_FEATURE_TYPES, DEFAULT_ID_ATTRIBUTES, GffParseError, parse_gff
from .output import DEFAULT_LINKS, build_json_payload, write_all
from .parser import OrthologParseError, read_orthologs, read_seed_list
from .pipeline import (
    GenomeCache,
    RunConfig,
    collect_genomes,
    collect_seeds,
    explain_no_match,
    resolve_gff_paths,
    run,
    suggest_assembly_prefix,
    write_unresolved,
)
from .synteny import WINDOW_UNIT_SEEDS, SyntenyParams
from .visualization import build_app_page, render_viewer

MAX_BODY = 4 << 20  # request bodies are small config blobs, never data
GFF_SUFFIXES = (".gff", ".gff3", ".gff.gz", ".gff3.gz")


# --------------------------------------------------------------------------
# jobs
# --------------------------------------------------------------------------


@dataclass
class Job:
    job_id: str
    state: str = "running"  # running | done | error
    stage: str = "starting"
    done: int = 0
    total: int = 0
    message: str = ""
    error: str = ""
    payload: Optional[dict] = None
    result: Any = None
    params: Optional[SyntenyParams] = None
    regions: Any = None
    cfg: Optional[RunConfig] = None
    links: Dict[str, str] = field(default_factory=dict)
    command: str = ""

    def as_status(self) -> dict:
        return {
            "id": self.job_id,
            "state": self.state,
            "stage": self.stage,
            "done": self.done,
            "total": self.total,
            "message": self.message,
            "error": self.error,
            "command": self.command,
        }


class AppState:
    """Everything the server holds between requests. One user, one process."""

    def __init__(self, cache_budget: int = 2_000_000):
        self.cache = GenomeCache(gene_budget=cache_budget)
        self.jobs: Dict[str, Job] = {}
        self.lock = threading.Lock()

    def new_job(self) -> Job:
        job = Job(job_id=uuid.uuid4().hex[:12])
        with self.lock:
            # only the newest few runs are worth keeping
            for old in list(self.jobs)[:-3]:
                self.jobs.pop(old, None)
            self.jobs[job.job_id] = job
        return job


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------


def _expand(path: str) -> str:
    """Absolute path, or "" for empty input (never silently the cwd)."""
    path = (path or "").strip()
    if not path:
        return ""
    return os.path.abspath(os.path.expanduser(os.path.expandvars(path)))


def _csv(value) -> List[str]:
    if isinstance(value, list):
        return [str(v).strip() for v in value if str(v).strip()]
    return [v.strip() for v in str(value or "").replace(",", " ").split() if v.strip()]


def browse(path: str, root: Optional[str] = None) -> dict:
    """Directory listing for the in-page file browser."""
    home = os.path.expanduser("~")
    target = _expand(path) or home
    # walk up until something that exists, then fall back home: a typed path that
    # does not exist should land somewhere useful, never raise
    while target and not os.path.isdir(target):
        parent = os.path.dirname(target)
        if parent == target:
            break
        target = parent
    if not os.path.isdir(target):
        target = home
    if root and not (target == root or target.startswith(root + os.sep)):
        target = root

    entries = []
    try:
        with os.scandir(target) as it:
            for entry in it:
                if entry.name.startswith("."):
                    continue
                try:
                    is_dir = entry.is_dir()
                    size = 0 if is_dir else entry.stat().st_size
                except OSError:
                    continue
                entries.append({"name": entry.name, "dir": is_dir, "size": size})
    except OSError as exc:
        return {"path": target, "parent": os.path.dirname(target), "entries": [],
                "error": f"{type(exc).__name__}: {exc.strerror or exc}"}

    entries.sort(key=lambda e: (not e["dir"], e["name"].lower()))
    parent = os.path.dirname(target)
    if root and not (parent == root or parent.startswith(root + os.sep)):
        parent = ""
    return {"path": target, "parent": parent if parent != target else "", "entries": entries[:4000]}


def _who(taxon: str, assembly: str) -> str:
    """Label an assembly by its taxon, disambiguated by accession.

    One NCBI taxon commonly has dozens of assemblies, so the taxon alone would
    produce forty identical entries in a dropdown.
    """
    taxon = (taxon or "").strip()
    assembly = (assembly or "").strip()
    if taxon and assembly and taxon != assembly:
        return f"{taxon} · {assembly}"
    return taxon or assembly or "?"


def _stats(cand: dict, n_expected: int) -> str:
    """Why this assembly would make a good reference, in one line."""
    return (f"{cand['n_seeds']}/{n_expected} seeds · "
            f"{cand['n_contigs']} contig{'s' if cand['n_contigs'] != 1 else ''} · "
            f"span {cand['span']} genes")


def _seed_input(cfg: dict) -> Tuple[List[str], Dict[str, str]]:
    """Seeds from a file path, or from a textarea, or from a comma list."""
    raw = (cfg.get("seeds") or "").strip()
    if not raw:
        return [], {}
    if os.path.exists(_expand(raw)):
        return read_seed_list(_expand(raw))
    seeds, labels, seen = [], {}, set()
    for line in raw.replace(",", "\n").splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        cols = line.split("\t") if "\t" in line else line.split()
        seed = cols[0].strip()
        if not seed or seed in seen:
            continue
        seen.add(seed)
        seeds.append(seed)
        if len(cols) > 1:
            labels[seed] = cols[1].strip()
    return seeds, labels


def _truthy(value) -> bool:
    return str(value).strip().lower() in ("1", "true", "yes", "on")


def _base_config(cfg: dict) -> RunConfig:
    params = SyntenyParams.create(
        distance_cutoff=int(cfg.get("distance_cutoff") or 3),
        max_candidate_gap=(int(cfg["max_candidate_gap"])
                           if str(cfg.get("max_candidate_gap") or "").strip() else None),
        flank=int(cfg.get("flank") or 0),
        relative_gaps=not _truthy(cfg.get("absolute_gaps")),
    )
    seeds, labels = _seed_input(cfg)
    if (cfg.get("window_seed") or "").strip():
        seeds = []          # the window supplies the seed list instead
    return RunConfig(
        orthologs=_expand(cfg.get("orthologs", "")),
        outdir="",
        reference_seeds=seeds or None,
        inline_labels=labels,
        regions_file=_expand(cfg["regions"]) if cfg.get("regions") else None,
        reference_gff=_expand(cfg["reference_gff"]) if cfg.get("reference_gff") else None,
        reference_id=cfg.get("reference_id") or "reference",
        gff_map=_expand(cfg["gff_map"]) if cfg.get("gff_map") else None,
        gff_dir=_expand(cfg["gff_dir"]) if cfg.get("gff_dir") else None,
        gff_pattern=cfg.get("gff_pattern") or "{assembly}.gff",
        id_attributes=_csv(cfg.get("id_attributes")) or list(DEFAULT_ID_ATTRIBUTES),
        feature_types=_csv(cfg.get("feature_types")) or list(DEFAULT_FEATURE_TYPES),
        score_column=(cfg.get("score_column") or "").strip() or None,
        assembly_prefix=(cfg.get("assembly_prefix") or "").strip(),
        seed_labels=_expand(cfg["seed_labels"]) if cfg.get("seed_labels") else None,
        window_seed=(cfg.get("window_seed") or "").strip() or None,
        window_size=int(cfg.get("window_size") or 3),
        window_unit=(cfg.get("window_unit") or WINDOW_UNIT_SEEDS).strip(),
        params=params,
        quiet=True,
    )


# --------------------------------------------------------------------------
# scan: rank the assemblies as reference candidates
# --------------------------------------------------------------------------


def scan(cfg: dict, state: AppState, limit: int = 80) -> dict:
    """Parse every GFF once, then report which assemblies make good references.

    An assembly is a good reference when it carries *all* the seeds, on *one*
    contig, over the *smallest* span -- exactly the criteria you would apply by
    hand.  Ranking them removes the guesswork from the dropdown.
    """
    run_cfg = _base_config(cfg)
    seeds, _labels = _seed_input(cfg)
    if not run_cfg.orthologs or not os.path.isfile(run_cfg.orthologs):
        raise OrthologParseError("Pick an ortholog table first.")
    if not run_cfg.gff_dir and not run_cfg.gff_map:
        raise OrthologParseError("Pick a GFF folder or a GFF map file.")

    rows = read_orthologs(
        run_cfg.orthologs,
        columns=run_cfg.columns,
        score_column=run_cfg.score_column,
        assembly_prefix=run_cfg.assembly_prefix,
    )
    genomes = collect_genomes(rows)
    ok, bad = resolve_gff_paths(run_cfg, genomes)

    # seed -> this genome's ortholog ids.  An assembly almost never carries the
    # seed ids themselves, so scoring reference candidates by seed id alone
    # would report "no seed found" for every genome except the one the seeds
    # were named after.
    ortho: Dict[str, Dict[str, List[str]]] = {}
    for row in rows:
        ortho.setdefault(row.genome_id, {}).setdefault(row.seed_id, []).append(row.ortholog_id)

    # Nothing resolved is nearly always a prefix or pattern mismatch; say so here,
    # while the fields are still on screen, rather than after a failed run.
    diagnosis, suggested_prefix, prefix_matches_all = "", "", False
    if not ok and bad:
        diagnosis = explain_no_match(run_cfg, bad)
        if run_cfg.gff_dir:
            prefix, matched = suggest_assembly_prefix(bad, run_cfg.gff_dir)
            if prefix and matched:
                suggested_prefix = prefix
                # a prefix that joins up every genome is not a guess: the app
                # applies it by itself instead of stopping with an error
                prefix_matches_all = matched >= len(bad)

    seed_set = list(dict.fromkeys(seeds))
    ranked_on_table = False
    if not seed_set:
        # Window mode has no seed list yet -- the list comes *out of* the
        # reference. Rank the assemblies on the table's own seeds instead, which
        # asks the same question: which assembly carries this profile compactly?
        seed_set = collect_seeds(rows)[:500]
        ranked_on_table = bool(seed_set)

    # Every seed the ortholog table knows about, labelled where a labels file or
    # the seed file's second column gives a name.  This is what the window mode
    # offers as anchors: a seed absent from the table can never be compared.
    _ws, window_labels = _seed_input(cfg)
    if run_cfg.seed_labels:
        try:
            with open(run_cfg.seed_labels, "r", encoding="utf-8") as handle:
                for raw in handle:
                    cols = raw.rstrip("\n").split("\t")
                    if len(cols) >= 2 and cols[0].strip():
                        window_labels[cols[0].strip()] = cols[1].strip()
        except OSError:
            pass
    table_seeds = []
    for seed in collect_seeds(rows):
        label = window_labels.get(seed, "")
        table_seeds.append({"id": seed, "label": label,
                            "text": f"{label} \u00b7 {seed}" if label else seed})
    # sorted by what the dropdown shows: the table's first-seen order is an
    # accident of the file, and a list you cannot scan is a list you retype
    table_seeds.sort(key=lambda s: (s["label"] or s["id"]).lower())

    # The reference is matched by the seed ids themselves, so it need not be one
    # of the assemblies in the ortholog table -- scan loose GFFs next to the data
    # as well, otherwise a reference kept beside the folder is invisible here.
    # (path, assembly, taxon, from_table): assemblies named by the GFF map / the
    # ortholog table are the real candidates; loose files found beside the data
    # are a fallback and must never outrank them.
    scan_list: List[Tuple[str, str, str, bool, str]] = [
        (spec.gff_path, spec.display_assembly or spec.assembly_id or spec.taxon_id,
         spec.taxon_id, True, spec.genome_id)
        for spec in ok
    ]
    seen_paths = {os.path.abspath(p) for p, _a, _t, _f, _g in scan_list}
    for extra_dir in filter(None, [run_cfg.gff_dir,
                                   os.path.dirname(run_cfg.gff_map) if run_cfg.gff_map else None,
                                   os.path.dirname(run_cfg.orthologs)]):
        try:
            names = sorted(os.listdir(extra_dir))
        except OSError:
            continue
        for name in names[:2000]:
            if not name.endswith(GFF_SUFFIXES):
                continue
            full = os.path.abspath(os.path.join(extra_dir, name))
            if full in seen_paths:
                continue
            seen_paths.add(full)
            stem = name
            for suf in GFF_SUFFIXES:
                if stem.endswith(suf):
                    stem = stem[: -len(suf)]
                    break
            scan_list.append((full, stem, "", False, ""))

    candidates: List[dict] = []
    failures = 0
    for gff_path, assembly_label, taxon_label, from_table, genome_id in scan_list:
        key = state.cache.key(gff_path, run_cfg.id_attributes, run_cfg.feature_types)
        genome = state.cache.get(key)
        if genome is None:
            try:
                genome = parse_gff(
                    gff_path,
                    genome_id=assembly_label,
                    taxon_id=taxon_label or assembly_label,
                    assembly_id=assembly_label,
                    id_attributes=run_cfg.id_attributes,
                    feature_types=run_cfg.feature_types,
                )
            except GffParseError:
                failures += 1
                continue
            state.cache.put(key, genome)

        if not seed_set:
            continue
        gmap = ortho.get(genome_id, {})
        by_contig: Dict[str, List[int]] = {}
        for seed in seed_set:
            hits = genome.lookup(seed)
            for oid in ([] if hits else gmap.get(seed, ())):
                hits = genome.lookup(oid)
                if hits:
                    break
            if hits:
                by_contig.setdefault(hits[0].contig, []).append(hits[0].index)
        if not by_contig:
            continue
        n_found = sum(len(v) for v in by_contig.values())
        best_contig = max(by_contig, key=lambda c: (len(by_contig[c]), -(max(by_contig[c]) - min(by_contig[c]))))
        idx = by_contig[best_contig]
        candidates.append({
            "path": gff_path,
            "assembly": assembly_label,
            "taxon": taxon_label,
            "n_seeds": n_found,
            "n_contigs": len(by_contig),
            "span": max(idx) - min(idx) + 1,
            "contig": best_contig,
            "from_table": from_table,
        })

    candidates.sort(key=lambda c: (-c["n_seeds"], not c["from_table"],
                                   c["n_contigs"], c["span"], c["assembly"]))
    for c in candidates:
        c["label"] = _who(c["taxon"], c["assembly"])
        c["stats"] = _stats(c, len(seed_set))

    # Every assembly stays selectable, ranked or not: the automatic pick is a
    # suggestion, and a user who knows their data may want a different reference.
    by_path = {c["path"]: c for c in candidates}
    assemblies = []
    for path, assembly, taxon, from_table, _gid in scan_list:
        hit = by_path.get(path)
        assemblies.append({
            "path": path, "assembly": assembly, "taxon": taxon,
            "from_table": from_table,
            "label": _who(taxon, assembly),
            "stats": hit["stats"] if hit else "no seed found",
        })
    assemblies.sort(key=lambda a: (not a["from_table"], a["taxon"], a["assembly"]))

    return {
        "n_ortholog_rows": len(rows),
        "n_genomes": len(ok),
        "n_unresolved": len(bad),
        "unresolved": [g.genome_id for g in bad[:20]],
        "n_parse_failures": failures,
        "n_seeds": len(seed_set),
        "seeds": seed_set[:40],
        "table_seeds": table_seeds,
        "ranked_on_table_seeds": ranked_on_table,
        "n_scanned": len(scan_list),
        "diagnosis": diagnosis,
        "suggested_prefix": suggested_prefix,
        "prefix_matches_all": prefix_matches_all,
        "candidates": candidates[:limit],
        "assemblies": assemblies,
        "cached_genes": state.cache.n_genes,
    }


# --------------------------------------------------------------------------
# run
# --------------------------------------------------------------------------


def _command_for(cfg: dict) -> str:
    """The equivalent CLI invocation, so a GUI run stays reproducible."""
    parts = ["python3 -m synowl run"]

    def add(flag, value):
        if value not in (None, "", False):
            parts.append(f"  {flag} {value}")

    add("--orthologs", cfg.get("orthologs"))
    add("--assembly-prefix", cfg.get("assembly_prefix"))
    add("--score-column", cfg.get("score_column"))
    add("--gff-dir", cfg.get("gff_dir"))
    if cfg.get("gff_dir") and (cfg.get("gff_pattern") or "{assembly}.gff") != "{assembly}.gff":
        add("--gff-pattern", '"%s"' % cfg["gff_pattern"])
    add("--gff-map", cfg.get("gff_map"))
    add("--reference-gff", cfg.get("reference_gff"))
    if cfg.get("reference_id"):
        add("--reference-id", '"%s"' % cfg["reference_id"])
    window = (cfg.get("window_seed") or "").strip()
    seeds = (cfg.get("seeds") or "").strip()
    if window:
        add("--window-seed", window)
        add("--window-size", cfg.get("window_size") or 3)
        add("--window-unit", cfg.get("window_unit") or WINDOW_UNIT_SEEDS)
    elif seeds and os.path.exists(_expand(seeds)):
        add("--reference-seeds", seeds)
    elif seeds:
        add("--reference-seeds", ",".join(_csv(seeds.replace("\n", ","))))
    if not window:
        add("--regions", cfg.get("regions"))
    add("--seed-labels", cfg.get("seed_labels"))
    add("--distance-cutoff", cfg.get("distance_cutoff") or 3)
    add("--max-candidate-gap", cfg.get("max_candidate_gap"))
    if _truthy(cfg.get("absolute_gaps")):
        parts.append("  --absolute-gaps")
    add("--flank", cfg.get("flank") or 0)
    parts.append("  --output results/")
    return " \\\n".join(parts)


def start_run(cfg: dict, state: AppState) -> Job:
    job = state.new_job()
    job.command = _command_for(cfg)

    def work():
        try:
            run_cfg = _base_config(cfg)
            if (not run_cfg.reference_seeds and not run_cfg.regions_file
                    and not run_cfg.window_seed):
                raise OrthologParseError(
                    "Give a seed list, a regions file, or one seed gene with a window."
                )
            if run_cfg.window_seed and not run_cfg.reference_gff:
                raise OrthologParseError(
                    "A window needs a reference: upstream and downstream are positions "
                    "in a genome, and without one there is nowhere to count."
                )
            run_cfg.genome_cache = state.cache

            def progress(stage, done, total):
                job.stage, job.done, job.total = stage, done, total

            run_cfg.progress = progress
            job.stage = "parsing"
            result = run(run_cfg)

            job.stage = "payload"
            links = {} if cfg.get("no_links") else dict(DEFAULT_LINKS)
            payload = build_json_payload(result.regions, run_cfg.params, links=links)
            job.payload = payload
            job.result = result
            job.params = run_cfg.params
            job.regions = result.regions
            job.cfg = run_cfg
            job.links = links
            job.message = (f"{result.n_genomes} genomes · "
                           f"{len(result.regions)} region(s) · "
                           f"{payload['meta']['n_rows']} rows")
            job.state = "done"
            job.stage = "done"
        except Exception as exc:  # surfaced verbatim in the UI
            job.state = "error"
            job.error = f"{type(exc).__name__}: {exc}"
            job.message = traceback.format_exc(limit=3)

    threading.Thread(target=work, daemon=True).start()
    return job


def save_results(job: Job, outdir: str, title: str = "Synteny") -> dict:
    if job.state != "done" or job.regions is None:
        raise RuntimeError("Nothing to save yet.")
    target = _expand(outdir)
    os.makedirs(target, exist_ok=True)
    counts = write_all(target, job.regions, job.params, links=job.links)
    write_unresolved(target, job.result.unresolved)
    viewer = render_viewer(job.payload, os.path.join(target, "viewer.html"), title=title)
    files = sorted(os.listdir(target))
    return {"outdir": target, "files": files, "counts": counts, "viewer": viewer}


# --------------------------------------------------------------------------
# HTTP
# --------------------------------------------------------------------------


def make_handler(state: AppState, root: Optional[str], page: str):
    class Handler(BaseHTTPRequestHandler):
        server_version = "synowl"

        def log_message(self, fmt, *args):  # quiet by default
            pass

        # -- plumbing ---------------------------------------------------
        def _send(self, code: int, body: bytes, ctype: str):
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            try:
                self.wfile.write(body)
            except BrokenPipeError:
                pass

        def _json(self, obj, code: int = 200):
            self._send(code, json.dumps(obj).encode("utf-8"), "application/json; charset=utf-8")

        def _fail(self, exc, code: int = 400):
            self._json({"error": f"{type(exc).__name__}: {exc}"}, code)

        def _body(self) -> dict:
            n = int(self.headers.get("Content-Length") or 0)
            if n <= 0 or n > MAX_BODY:
                return {}
            return json.loads(self.rfile.read(n).decode("utf-8") or "{}")

        def _query(self) -> Dict[str, str]:
            from urllib.parse import parse_qs, urlparse

            return {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}

        # -- routes -----------------------------------------------------
        def do_GET(self):
            path = self.path.split("?", 1)[0]
            try:
                if path in ("/", "/index.html"):
                    return self._send(200, page.encode("utf-8"), "text/html; charset=utf-8")
                if path == "/api/browse":
                    q = self._query()
                    return self._json(browse(q.get("path", ""), root))
                if path == "/api/start":
                    return self._json({
                        "home": os.path.expanduser("~"),
                        "cwd": os.getcwd(),
                        "root": root or "",
                        "defaults": {
                            "id_attributes": ",".join(DEFAULT_ID_ATTRIBUTES),
                            "feature_types": ",".join(DEFAULT_FEATURE_TYPES),
                        },
                    })
                if path == "/api/job":
                    job = state.jobs.get(self._query().get("id", ""))
                    if not job:
                        return self._json({"error": "no such job"}, 404)
                    return self._json(job.as_status())
                if path == "/api/payload":
                    job = state.jobs.get(self._query().get("id", ""))
                    if not job or job.payload is None:
                        return self._json({"error": "not ready"}, 404)
                    return self._json(job.payload)
                return self._json({"error": "not found"}, 404)
            except Exception as exc:
                return self._fail(exc, 500)

        def do_POST(self):
            path = self.path.split("?", 1)[0]
            try:
                body = self._body()
                if path == "/api/scan":
                    return self._json(scan(body, state))
                if path == "/api/run":
                    job = start_run(body, state)
                    return self._json(job.as_status())
                if path == "/api/save":
                    job = state.jobs.get(body.get("id", ""))
                    if not job:
                        return self._json({"error": "no such job"}, 404)
                    return self._json(save_results(job, body.get("outdir", ""),
                                                   body.get("title") or "Synteny"))
                return self._json({"error": "not found"}, 404)
            except Exception as exc:
                return self._fail(exc)

    return Handler


def serve_app(
    host: str = "127.0.0.1",
    port: int = 8770,
    open_browser: bool = True,
    root: Optional[str] = None,
    cache_budget: int = 2_000_000,
) -> None:
    loopback = host in ("127.0.0.1", "localhost", "::1")
    if not loopback:
        raise SystemExit(
            "Refusing to bind to a non-loopback address: the path fields read any file "
            "the user running this process can read.  Use an SSH tunnel instead."
        )

    state = AppState(cache_budget=cache_budget)
    page = build_app_page()
    handler = make_handler(state, _expand(root) if root else None, page)

    ThreadingHTTPServer.allow_reuse_address = True
    with ThreadingHTTPServer((host, port), handler) as httpd:
        url = f"http://{host}:{port}/"
        print(f"synowl app on {url}")
        print("  files are read where they are — nothing is uploaded or copied")
        print("  Ctrl-C to stop")
        if open_browser:
            import webbrowser

            threading.Timer(0.7, lambda: webbrowser.open(url)).start()
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print("\nstopped")
