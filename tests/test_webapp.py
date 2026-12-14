"""The local no-upload app: browsing, scanning, running, saving."""

import json
import os
import tempfile
import threading
import time
import unittest
import urllib.request
from http.server import ThreadingHTTPServer

from conftest_paths import synthetic_fixture

from synowl import webapp
from synowl.parser import OrthologParseError
from synowl.visualization import build_app_page, viewer_parts

FIX = None


def setUpModule():
    global FIX
    FIX = synthetic_fixture()


def base_cfg(**over):
    cfg = {
        "orthologs": FIX["orthologs"],
        "gff_map": FIX["gff_map"],
        "seeds": FIX["seeds"],
        "score_column": "FAS_F",
        "distance_cutoff": 3,
        "flank": 1,
    }
    cfg.update(over)
    return cfg


def wait_for(job, timeout=60):
    deadline = time.time() + timeout
    while job.state == "running" and time.time() < deadline:
        time.sleep(0.02)
    return job


class TestViewerSplice(unittest.TestCase):
    """The app reuses the viewer verbatim rather than keeping a second copy."""

    def test_parts_are_extractable(self):
        style, body, js = viewer_parts()
        self.assertIn("#scroller", style)
        self.assertIn('id="cv"', body)
        self.assertIn("function bootViewer", js)
        self.assertIn("function wireOnce", js)

    def test_app_page_has_no_leftover_placeholders(self):
        page = build_app_page()
        for marker in ("__VIEWER_STYLE__", "__VIEWER_BODY__", "__VIEWER_JS__",
                       "__SYNTENY_DATA__", "__TITLE__"):
            self.assertNotIn(marker, page, marker)
        self.assertIn('id="setup"', page)
        self.assertIn('id="viewerWrap"', page)
        self.assertIn("bootViewer(payload)", page)

    def test_the_two_top_level_scripts_do_not_collide(self):
        """A `const x` in the app script beside a `function x` in the viewer is a
        parse-time redeclaration that silently kills the whole script."""
        import re
        import shutil
        import subprocess
        import tempfile

        page = build_app_page()
        blocks = re.findall(r"<script>(.*?)</script>", page, re.S)
        self.assertGreaterEqual(len(blocks), 2)
        joined = "\n;\n".join(blocks)

        node = shutil.which("node")
        if node:
            with tempfile.NamedTemporaryFile("w", suffix=".js", delete=False) as fh:
                fh.write(joined)
                path = fh.name
            proc = subprocess.run([node, "--check", path], capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
        else:  # no node: at least catch the duplicate-name case by hand
            names = re.findall(r"^(?:const|let|function)\s+([A-Za-z_$][\w$]*)", joined, re.M)
            dupes = {n for n in names if names.count(n) > 1}
            self.assertFalse(dupes, f"redeclared at top level: {sorted(dupes)}")

    def test_app_page_has_no_external_assets(self):
        page = build_app_page()
        self.assertNotIn("https://", page.split("<script")[0])


class TestBrowse(unittest.TestCase):
    def test_lists_a_directory(self):
        d = webapp.browse(FIX["root"])
        names = {e["name"] for e in d["entries"]}
        self.assertIn("orthologs.tsv", names)
        self.assertIn("gff", names)
        self.assertTrue(d["parent"])
        self.assertTrue(all(e["dir"] for e in d["entries"][: sum(e["dir"] for e in d["entries"])]))

    def test_a_file_path_lands_in_its_folder(self):
        d = webapp.browse(FIX["orthologs"])
        self.assertEqual(d["path"], os.path.dirname(FIX["orthologs"]))

    def test_a_missing_path_walks_up_instead_of_failing(self):
        d = webapp.browse(os.path.join(FIX["root"], "nope", "deeper", "still.tsv"))
        self.assertEqual(d["path"], FIX["root"])
        self.assertNotIn("error", d)

    def test_a_completely_bogus_path_falls_back_home(self):
        d = webapp.browse("/definitely/not/here")
        self.assertTrue(os.path.isdir(d["path"]))

    def test_root_confines_the_browser(self):
        d = webapp.browse("/", root=FIX["root"])
        self.assertEqual(d["path"], FIX["root"])
        self.assertEqual(d["parent"], "")   # cannot climb out


class TestSeedInput(unittest.TestCase):
    def test_from_a_file_path(self):
        seeds, labels = webapp._seed_input({"seeds": FIX["seeds"]})
        self.assertEqual(seeds, ["A", "B", "C", "D"])
        self.assertEqual(labels["A"], "traA")

    def test_from_pasted_text(self):
        seeds, labels = webapp._seed_input({"seeds": "# note\nA\tal\nB\n\nA\nC"})
        self.assertEqual(seeds, ["A", "B", "C"])       # deduped, comments dropped
        self.assertEqual(labels, {"A": "al"})

    def test_from_a_comma_list(self):
        seeds, _ = webapp._seed_input({"seeds": "A, B ,C"})
        self.assertEqual(seeds, ["A", "B", "C"])


class TestScan(unittest.TestCase):
    def setUp(self):
        self.state = webapp.AppState()

    def test_ranks_reference_candidates(self):
        d = webapp.scan(base_cfg(), self.state)
        self.assertEqual(d["n_seeds"], 4)
        self.assertGreater(d["n_genomes"], 10)
        self.assertTrue(d["candidates"])
        best = d["candidates"][0]
        # candidates are scored through the ortholog table, so a real assembly
        # wins -- an assembly carrying the seed *ids* themselves is the exception
        self.assertTrue(best["from_table"])
        self.assertEqual((best["n_seeds"], best["n_contigs"]), (4, 1))
        # the label is the identity only; the reason lives in `stats`, which the
        # app shows under the dropdown rather than inside every option
        self.assertRegex(best["label"], r"^tax\d+\w* · ASM\d+$")
        self.assertIn("4/4 seeds", best["stats"])

    def test_an_assembly_is_scored_through_its_own_orthologs(self):
        """ASM14 carries the whole locus under its own gene ids, spread out."""
        d = webapp.scan(base_cfg(), self.state)
        by_asm = {a["assembly"]: a for a in d["assemblies"]}
        self.assertIn("4/4 seeds", by_asm["ASM14"]["stats"])
        self.assertNotIn("no seed found", by_asm["ASM14"]["stats"])

    def test_every_assembly_is_selectable_and_labelled_by_taxon(self):
        d = webapp.scan(base_cfg(), self.state)
        labels = [a["label"] for a in d["assemblies"]]
        self.assertIn("tax01_conserved · ASM01", labels)      # taxon · assembly
        self.assertEqual(len(labels), d["n_scanned"])
        # assemblies named by the GFF map come first, loose files after
        flags = [a["from_table"] for a in d["assemblies"]]
        self.assertEqual(flags, sorted(flags, reverse=True))
        self.assertTrue(all(a["stats"] for a in d["assemblies"]))

    def test_a_mapped_assembly_outranks_a_loose_file_on_equal_seeds(self):
        d = webapp.scan(base_cfg(), self.state)
        by_seeds = {}
        for c in d["candidates"]:
            by_seeds.setdefault(c["n_seeds"], []).append(c["from_table"])
        for flags in by_seeds.values():
            self.assertEqual(flags, sorted(flags, reverse=True), "loose file ranked too high")

    def test_scans_beyond_the_ortholog_table(self):
        # reference.gff3 is not in the GFF map at all; it is still offered
        d = webapp.scan(base_cfg(), self.state)
        self.assertGreater(d["n_scanned"], d["n_genomes"])

    def test_populates_the_parse_cache(self):
        self.assertEqual(self.state.cache.n_genes, 0)
        webapp.scan(base_cfg(), self.state)
        self.assertGreater(self.state.cache.n_genes, 0)

    def test_a_phyloprofile_without_prefix_still_lists_anchor_seeds(self):
        """The bare-number phyloprofile matches no GFF until the prefix is set.
        The anchor list must not wait for that, and a prefix that matches every
        genome is flagged so the app can apply it by itself."""
        cfg = {"orthologs": FIX["phyloprofile"], "gff_dir": FIX["gff_dir"],
               "seed_mode": "window"}
        d = webapp.scan(cfg, self.state)
        self.assertTrue(d["diagnosis"])
        self.assertEqual(d["suggested_prefix"], "ASM")
        self.assertTrue(d["prefix_matches_all"])
        self.assertTrue(d["table_seeds"])
        fixed = webapp.scan(dict(cfg, assembly_prefix="ASM"), self.state)
        self.assertFalse(fixed["diagnosis"])
        self.assertFalse(fixed["prefix_matches_all"])
        self.assertGreater(fixed["n_genomes"], 10)

    def test_needs_an_ortholog_table(self):
        with self.assertRaises(OrthologParseError):
            webapp.scan({"seeds": "A,B"}, self.state)

    def test_needs_a_gff_source(self):
        with self.assertRaises(OrthologParseError):
            webapp.scan({"orthologs": FIX["orthologs"], "seeds": "A,B"}, self.state)


class TestRunAndSave(unittest.TestCase):
    def setUp(self):
        self.state = webapp.AppState()

    def test_run_produces_a_payload(self):
        job = wait_for(webapp.start_run(base_cfg(), self.state))
        self.assertEqual(job.state, "done", job.error)
        self.assertEqual(job.payload["meta"]["default_cutoff"], 3)
        self.assertEqual(len(job.payload["regions"][0]["seeds"]), 4)
        self.assertIn("genomes", job.message)

    def test_second_run_reuses_the_parsed_gffs(self):
        wait_for(webapp.start_run(base_cfg(), self.state))
        before = self.state.cache.hits
        wait_for(webapp.start_run(base_cfg(distance_cutoff=1), self.state))
        self.assertGreater(self.state.cache.hits, before)

    def test_cutoff_changes_the_classification(self):
        a = wait_for(webapp.start_run(base_cfg(distance_cutoff=3), self.state))
        b = wait_for(webapp.start_run(base_cfg(distance_cutoff=1), self.state))
        self.assertNotEqual(json.dumps(a.payload["meta"]), json.dumps(b.payload["meta"]))
        self.assertEqual(b.payload["meta"]["default_cutoff"], 1)

    def test_errors_surface_on_the_job(self):
        job = wait_for(webapp.start_run(base_cfg(seeds=""), self.state))
        self.assertEqual(job.state, "error")
        self.assertTrue(job.error)

    def test_save_writes_the_same_files_as_the_cli(self):
        job = wait_for(webapp.start_run(base_cfg(), self.state))
        out = tempfile.mkdtemp(prefix="synowl_appsave_")
        d = webapp.save_results(job, out, title="demo")
        for name in ("regions.tsv", "regions_all_candidates.tsv", "genes.tsv",
                     "links.tsv", "synteny.json", "viewer.html"):
            self.assertIn(name, d["files"], name)
        html = open(os.path.join(out, "viewer.html"), encoding="utf-8").read()
        self.assertIn("demo", html)
        self.assertNotIn("__SYNTENY_DATA__", html)

    def test_nothing_is_written_before_save(self):
        out = tempfile.mkdtemp(prefix="synowl_nowrite_")
        wait_for(webapp.start_run(base_cfg(), self.state))
        self.assertEqual(os.listdir(out), [])


class TestCommandEcho(unittest.TestCase):
    def test_the_gui_run_is_reproducible(self):
        cmd = webapp._command_for(base_cfg(assembly_prefix="GCF_", max_candidate_gap=45))
        self.assertIn("python3 -m synowl run", cmd)
        self.assertIn("--orthologs", cmd)
        self.assertIn("--score-column FAS_F", cmd)
        self.assertIn("--assembly-prefix GCF_", cmd)
        self.assertIn("--max-candidate-gap 45", cmd)
        self.assertIn("--reference-seeds", cmd)


class TestHttp(unittest.TestCase):
    """One end-to-end pass over the real request handler."""

    @classmethod
    def setUpClass(cls):
        cls.state = webapp.AppState()
        handler = webapp.make_handler(cls.state, None, build_app_page())
        cls.httpd = ThreadingHTTPServer(("127.0.0.1", 0), handler)
        cls.port = cls.httpd.server_address[1]
        threading.Thread(target=cls.httpd.serve_forever, daemon=True).start()

    @classmethod
    def tearDownClass(cls):
        cls.httpd.shutdown()

    def url(self, path):
        return f"http://127.0.0.1:{self.port}{path}"

    def get(self, path):
        with urllib.request.urlopen(self.url(path), timeout=30) as r:
            return r.read(), r.headers.get("Content-Type", "")

    def post(self, path, obj):
        req = urllib.request.Request(
            self.url(path), data=json.dumps(obj).encode(),
            headers={"Content-Type": "application/json"}, method="POST")
        with urllib.request.urlopen(req, timeout=120) as r:
            return json.loads(r.read())

    def test_index_serves_the_app(self):
        body, ctype = self.get("/")
        self.assertIn("text/html", ctype)
        self.assertIn(b'id="setup"', body)

    def test_browse_endpoint(self):
        body, _ = self.get("/api/browse?path=" + FIX["root"])
        self.assertIn("orthologs.tsv", [e["name"] for e in json.loads(body)["entries"]])

    def test_run_poll_payload_cycle(self):
        job = self.post("/api/run", base_cfg())
        for _ in range(600):
            status = json.loads(self.get("/api/job?id=" + job["id"])[0])
            if status["state"] != "running":
                break
            time.sleep(0.02)
        self.assertEqual(status["state"], "done", status.get("error"))
        payload = json.loads(self.get("/api/payload?id=" + job["id"])[0])
        self.assertEqual(len(payload["regions"]), 1)
        self.assertTrue(status["command"].startswith("python3 -m synowl run"))

    def test_unknown_job(self):
        import urllib.error

        with self.assertRaises(urllib.error.HTTPError) as ctx:
            self.get("/api/job?id=nope")
        self.assertEqual(ctx.exception.code, 404)
        self.assertIn("error", json.loads(ctx.exception.read()))


class TestBinding(unittest.TestCase):
    def test_refuses_a_non_loopback_host(self):
        with self.assertRaises(SystemExit):
            webapp.serve_app(host="0.0.0.0", open_browser=False)


if __name__ == "__main__":
    unittest.main()


class TestWindowInTheApp(unittest.TestCase):
    """The app's window mode: anchors come from the table, not from a file."""

    def setUp(self):
        self.state = webapp.AppState()

    def test_scan_lists_every_seed_in_the_table_as_a_possible_anchor(self):
        d = webapp.scan(base_cfg(), self.state)
        ids = [s["id"] for s in d["table_seeds"]]
        self.assertEqual(sorted(ids),
                         ["A", "B", "C", "D"] + [f"w{i}" for i in range(1, 9)])
        # sorted by what the dropdown shows: A..D carry labels (traA ...), the
        # window cluster does not, so it sorts on the ids and comes last
        self.assertEqual(ids[-8:], [f"w{i}" for i in range(1, 9)])
        labelled = {s["id"]: s["text"] for s in d["table_seeds"]}
        self.assertEqual(labelled["A"], "traA · A")   # seed file's second column

    def test_scan_ranks_references_on_the_table_when_no_seed_list_is_given(self):
        cfg = base_cfg()
        cfg["seeds"] = ""
        d = webapp.scan(cfg, self.state)
        self.assertTrue(d["ranked_on_table_seeds"])
        self.assertTrue(d["candidates"], "window mode still needs a reference suggestion")

    def test_a_window_run_produces_the_window_seeds(self):
        cfg = base_cfg()
        cfg["seeds"] = ""
        cfg["window_seed"] = "B"
        cfg["window_size"] = "1"
        cfg["window_unit"] = "seeds"
        cfg["reference_gff"] = os.path.join(FIX["gff_dir"], "ASM02.gff3")
        job = wait_for(webapp.start_run(cfg, self.state))
        self.assertEqual(job.error, "")
        self.assertEqual(job.payload["regions"][0]["seeds"], ["A", "B", "C"])

    def test_the_command_line_shown_reproduces_the_window(self):
        cfg = base_cfg()
        cfg["seeds"] = ""
        cfg["window_seed"] = "B"
        cfg["window_size"] = "2"
        cfg["window_unit"] = "genes"
        cmd = webapp._command_for(cfg)
        self.assertIn("--window-seed B", cmd)
        self.assertIn("--window-size 2", cmd)
        self.assertIn("--window-unit genes", cmd)
        self.assertNotIn("--reference-seeds", cmd)
