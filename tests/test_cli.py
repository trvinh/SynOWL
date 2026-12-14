"""End-to-end CLI runs against the synthetic dataset."""

import csv
import json
import os
import tempfile
import unittest

from conftest_paths import synthetic_fixture

from synowl.app import main


class TestCli(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fix = synthetic_fixture()
        cls.out = tempfile.mkdtemp(prefix="synowl_cli_")
        rc = main([
            "run",
            "--orthologs", cls.fix["orthologs"],
            "--gff-map", cls.fix["gff_map"],
            "--reference-gff", cls.fix["reference_gff"],
            "--reference-id", "ref_species",
            "--reference-seeds", "A,B,C,D",
            "--distance-cutoff", "3",
            "--output", cls.out,
            "--quiet",
        ])
        assert rc == 0, rc

    def _regions(self):
        with open(os.path.join(self.out, "regions.tsv")) as fh:
            return {r["taxon_id"]: r for r in csv.DictReader(fh, delimiter="\t")}

    def test_expected_status_per_case(self):
        expected = {
            "tax01_conserved": "conserved",
            "tax02_inserted": "conserved",
            "tax03_cutoff": "not_syntenic",
            "tax04_rearranged": "rearranged",
            "tax05_reversed": "conserved_reversed",
            "tax06_diff_contigs": "different_contigs",
            "tax07_missing_seed": "partially_conserved",
            "tax08_multi_ortholog": "conserved",
            "tax09_contig_end": "contig_boundary",
            "tax10_dup_contigs": "different_contigs",
            "tax11_reversed_nostrand": "conserved_reversed",
            "tax12_no_orthologs": "missing",
            "tax13_tandem_dup": "conserved",
            "tax14_reversed_gaps": "conserved_reversed",
        }
        got = self._regions()
        for taxon, status in expected.items():
            self.assertEqual(got[taxon]["status"], status, taxon)

    def test_gff_dir_mode_gives_the_same_answer(self):
        out2 = tempfile.mkdtemp(prefix="synowl_cli2_")
        rc = main([
            "run",
            "--orthologs", self.fix["orthologs"],
            "--gff-dir", self.fix["gff_dir"],
            "--gff-pattern", "{assembly}.gff3",
            "--reference-gff", self.fix["reference_gff"],
            "--reference-seeds", "A,B,C,D",
            "--output", out2,
            "--quiet",
        ])
        self.assertEqual(rc, 0)
        with open(os.path.join(out2, "regions.tsv")) as fh:
            other = {r["taxon_id"]: r["status"] for r in csv.DictReader(fh, delimiter="\t")}
        mine = {k: v["status"] for k, v in self._regions().items()}
        # tax12 has no ortholog row, so it only appears in --gff-map mode
        for taxon, status in other.items():
            self.assertEqual(mine[taxon], status, taxon)

    def test_seed_file_matches_the_inline_list(self):
        out = tempfile.mkdtemp(prefix="synowl_seedfile_")
        rc = main([
            "run",
            "--orthologs", self.fix["orthologs"],
            "--gff-map", self.fix["gff_map"],
            "--reference-gff", self.fix["reference_gff"],
            "--reference-seeds", self.fix["seeds"],       # a FILE, not a list
            "--output", out, "--quiet",
        ])
        self.assertEqual(rc, 0)
        with open(os.path.join(out, "regions.tsv")) as fh:
            got = {r["taxon_id"]: r["status"] for r in csv.DictReader(fh, delimiter="\t")}
        mine = {k: v["status"] for k, v in self._regions().items()}
        for taxon, status in got.items():
            self.assertEqual(mine[taxon], status, taxon)
        # the second column of the seed file supplies the box labels
        payload = json.load(open(os.path.join(out, "synteny.json")))
        self.assertEqual(payload["regions"][0]["labels"], ["traA", "traB", "traC", "traD"])

    def test_reference_seeds_file_flag(self):
        out = tempfile.mkdtemp(prefix="synowl_seedfile2_")
        rc = main([
            "run",
            "--orthologs", self.fix["orthologs"],
            "--gff-map", self.fix["gff_map"],
            "--reference-seeds-file", self.fix["seeds"],
            "--output", out, "--quiet", "--viewer-mode", "none",
        ])
        self.assertEqual(rc, 0)

    def test_link_templates_reach_the_payload(self):
        payload = json.load(open(os.path.join(self.out, "synteny.json")))
        links = payload["meta"]["links"]
        self.assertIn("{id}", links["protein"])
        self.assertIn("ncbi.nlm.nih.gov", links["assembly"])

    def test_no_links_empties_them(self):
        out = tempfile.mkdtemp(prefix="synowl_nolinks_")
        main([
            "run",
            "--orthologs", self.fix["orthologs"],
            "--gff-map", self.fix["gff_map"],
            "--reference-seeds", "A,B,C,D",
            "--no-links", "--output", out, "--quiet",
        ])
        payload = json.load(open(os.path.join(out, "synteny.json")))
        self.assertEqual(payload["meta"]["links"], {})

    def test_viewer_and_json_exist(self):
        self.assertTrue(os.path.getsize(os.path.join(self.out, "viewer.html")) > 10000)
        payload = json.load(open(os.path.join(self.out, "synteny.json")))
        self.assertEqual(payload["meta"]["default_cutoff"], 3)
        self.assertEqual(len(payload["regions"][0]["seeds"]), 4)

    def test_multi_region_file(self):
        regions_file = os.path.join(self.out, "regions_def.tsv")
        with open(regions_file, "w") as fh:
            fh.write("region_id\tseeds\nfull\tA,B,C,D\nshort\tA,B\n")
        out3 = tempfile.mkdtemp(prefix="synowl_cli3_")
        rc = main([
            "run",
            "--orthologs", self.fix["orthologs"],
            "--gff-map", self.fix["gff_map"],
            "--reference-gff", self.fix["reference_gff"],
            "--regions", regions_file,
            "--output", out3,
            "--quiet",
        ])
        self.assertEqual(rc, 0)
        payload = json.load(open(os.path.join(out3, "synteny.json")))
        self.assertEqual([r["region_id"] for r in payload["regions"]], ["full", "short"])

    def test_missing_arguments_are_rejected(self):
        self.assertEqual(main(["run", "--orthologs", self.fix["orthologs"], "--gff-dir", "/tmp"]), 2)


if __name__ == "__main__":
    unittest.main()


class TestReferenceIsAGenome(unittest.TestCase):
    """Picking one of the analysed assemblies as reference re-frames the run."""

    @classmethod
    def setUpClass(cls):
        cls.fix = synthetic_fixture()
        cls.out = tempfile.mkdtemp(prefix="synowl_ref14_")
        rc = main([
            "run",
            "--orthologs", cls.fix["orthologs"],
            "--gff-map", cls.fix["gff_map"],
            "--reference-gff", os.path.join(cls.fix["gff_dir"], "ASM14.gff3"),
            "--reference-id", "tax14_reversed_gaps",
            "--reference-seeds", "A,B,C,D",
            "--flank", "2",
            "--output", cls.out,
            "--quiet",
        ])
        assert rc == 0, rc
        with open(os.path.join(cls.out, "synteny.json")) as fh:
            cls.payload = json.load(fh)

    def _regions(self):
        with open(os.path.join(self.out, "regions.tsv")) as fh:
            return {r["taxon_id"]: r for r in csv.DictReader(fh, delimiter="\t")}

    def test_seed_order_comes_from_the_reference(self):
        self.assertEqual(self.payload["regions"][0]["seeds"], ["D", "C", "B", "A"])
        self.assertEqual(self.payload["regions"][0]["reference"]["reversed"], 1)

    def test_reference_line_carries_the_genes_in_between(self):
        genes = self.payload["regions"][0]["reference"]["genes"]
        self.assertEqual(self.payload["regions"][0]["reference"]["anchored"], 1)
        self.assertEqual(sum(1 for g in genes if g[0] >= 0), 4)
        self.assertTrue(any(g[0] < 0 for g in genes), "no context genes on the reference line")

    def test_the_reference_is_not_also_a_row(self):
        taxa = self._regions()
        self.assertNotIn("tax14_reversed_gaps", taxa)
        self.assertIn("tax01_conserved", taxa)

    def test_every_other_genome_is_read_against_the_reference(self):
        taxa = self._regions()
        self.assertEqual(taxa["tax05_reversed"]["status"], "conserved")
        self.assertEqual(taxa["tax01_conserved"]["status"], "conserved_reversed")

    def test_keep_reference_row_puts_it_back(self):
        out = tempfile.mkdtemp(prefix="synowl_ref14b_")
        rc = main([
            "run",
            "--orthologs", self.fix["orthologs"],
            "--gff-map", self.fix["gff_map"],
            "--reference-gff", os.path.join(self.fix["gff_dir"], "ASM14.gff3"),
            "--reference-seeds", "A,B,C,D",
            "--keep-reference-row", "--output", out, "--quiet",
        ])
        self.assertEqual(rc, 0)
        with open(os.path.join(out, "regions.tsv")) as fh:
            taxa = {r["taxon_id"] for r in csv.DictReader(fh, delimiter="\t")}
        self.assertIn("tax14_reversed_gaps", taxa)

    def test_keep_seed_order_leaves_the_frame_alone(self):
        out = tempfile.mkdtemp(prefix="synowl_ref14c_")
        rc = main([
            "run",
            "--orthologs", self.fix["orthologs"],
            "--gff-map", self.fix["gff_map"],
            "--reference-gff", os.path.join(self.fix["gff_dir"], "ASM14.gff3"),
            "--reference-seeds", "A,B,C,D",
            "--keep-seed-order", "--output", out, "--quiet",
        ])
        self.assertEqual(rc, 0)
        with open(os.path.join(out, "synteny.json")) as fh:
            payload = json.load(fh)
        self.assertEqual(payload["regions"][0]["seeds"], ["A", "B", "C", "D"])
        self.assertEqual(payload["regions"][0]["reference"]["anchored"], 0)


class TestWindowMode(unittest.TestCase):
    """--window-seed derives the seed list from the reference."""

    @classmethod
    def setUpClass(cls):
        cls.fix = synthetic_fixture()

    def _run(self, *extra):
        out = tempfile.mkdtemp(prefix="synowl_win_")
        rc = main([
            "run",
            "--orthologs", self.fix["orthologs"],
            "--gff-map", self.fix["gff_map"],
            "--reference-gff", os.path.join(self.fix["gff_dir"], "ASM02.gff3"),
            "--reference-id", "tax02_inserted",
            "--output", out, "--quiet", *extra,
        ])
        return rc, out

    def _seeds(self, out):
        with open(os.path.join(out, "synteny.json")) as fh:
            return json.load(fh)["regions"][0]["seeds"]

    def test_window_replaces_the_seed_list(self):
        rc, out = self._run("--window-seed", "B", "--window-size", "1")
        self.assertEqual(rc, 0)
        self.assertEqual(self._seeds(out), ["A", "B", "C"])

    def test_gene_unit_is_a_different_question(self):
        rc, out = self._run("--window-seed", "B", "--window-size", "1",
                            "--window-unit", "genes")
        self.assertEqual(rc, 0)
        self.assertEqual(self._seeds(out), ["B", "C"])

    def test_a_window_without_a_reference_is_refused(self):
        out = tempfile.mkdtemp(prefix="synowl_win_")
        rc = main(["run", "--orthologs", self.fix["orthologs"],
                   "--gff-map", self.fix["gff_map"],
                   "--window-seed", "B", "--output", out, "--quiet"])
        self.assertEqual(rc, 2)

    def test_a_window_and_a_seed_list_together_are_refused(self):
        rc, _ = self._run("--window-seed", "B", "--reference-seeds", "A,B,C,D")
        self.assertEqual(rc, 2)

    def test_an_unknown_anchor_exits_cleanly(self):
        rc, _ = self._run("--window-seed", "NOPE")
        self.assertEqual(rc, 2)

    def test_the_window_still_gets_the_full_treatment(self):
        """Whatever supplied the seeds, the rest of the pipeline is unchanged."""
        rc, out = self._run("--window-seed", "C", "--window-size", "1", "--flank", "1")
        self.assertEqual(rc, 0)
        with open(os.path.join(out, "regions.tsv")) as fh:
            taxa = {r["taxon_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
        self.assertNotIn("tax02_inserted", taxa)            # it is the reference
        self.assertEqual(taxa["tax01_conserved"]["n_expected_seeds"], "3")


class TestPhyloProfileInput(unittest.TestCase):
    """A .phyloprofile has no assembly column: it is inside the ortholog id."""

    @classmethod
    def setUpClass(cls):
        cls.fix = synthetic_fixture()

    def _run(self, orthologs, out, *extra):
        return main([
            "run", "--orthologs", orthologs,
            "--gff-map", self.fix["gff_map"],
            "--reference-gff", os.path.join(self.fix["gff_dir"], "ASM01.gff3"),
            "--reference-id", "tax01_conserved",
            "--reference-seeds-file", self.fix["seeds"],
            "--score-column", "FAS_F",
            "--output", out, "--quiet", *extra,
        ])

    def test_it_gives_exactly_the_same_result_as_the_tsv(self):
        a = tempfile.mkdtemp(prefix="synowl_tsv_")
        b = tempfile.mkdtemp(prefix="synowl_pp_")
        self.assertEqual(self._run(self.fix["orthologs"], a), 0)
        self.assertEqual(self._run(self.fix["phyloprofile"], b, "--assembly-prefix", "ASM"), 0)
        for name in ("regions.tsv", "links.tsv", "genes.tsv"):
            with open(os.path.join(a, name)) as fh1, open(os.path.join(b, name)) as fh2:
                self.assertEqual(fh1.read(), fh2.read(), name)

    def test_the_assembly_is_decomposed_out_of_the_ortholog_id(self):
        from synowl.parser import read_orthologs

        rows = read_orthologs(self.fix["phyloprofile"], assembly_prefix="ASM")
        row = next(r for r in rows if r.taxon_id == "tax01_conserved" and r.seed_id == "A")
        self.assertEqual(row.ortholog_id, "tax01_conserved_A1")   # not the composite
        self.assertEqual(row.assembly_id, "ASM01")                # from @...@01
        self.assertEqual(row.genome_id, "tax01_conserved|ASM01")

    def test_without_the_prefix_the_duplicate_spellings_are_collapsed(self):
        """The map says ASM01, the profile says 01: one assembly, not two.

        The survivor must be the spec the *table* produced -- it is the one the
        orthologs are indexed under. Keeping the map's spec instead leaves 17
        tidy rows that are all `missing`.
        """
        out = tempfile.mkdtemp(prefix="synowl_noprefix_")
        self.assertEqual(self._run(self.fix["phyloprofile"], out), 0)
        with open(os.path.join(out, "regions.tsv")) as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        # 17 genomes less the reference, whose own row is omitted
        self.assertEqual(len(rows), 16)
        self.assertEqual(len({r["genome_id"] for r in rows}), 16, "duplicated genomes")
        self.assertNotEqual({r["status"] for r in rows}, {"missing"},
                            "the spec carrying the orthologs was discarded")


class TestPhyloProfileWithoutThePrefix(unittest.TestCase):
    """A forgotten --assembly-prefix must cost labels, not results.

    The table spells the assembly `01` and the GFF map spells it `ASM01`, so
    one assembly arrives as two specs. Collapsing them the wrong way round --
    keeping the map's spec, which has no ortholog rows behind it -- turns every
    genome `missing` and writes an empty run that still exits 0.
    """

    @classmethod
    def setUpClass(cls):
        cls.fix = synthetic_fixture()

    def _run(self, out, *extra):
        return main(["run",
                     "--orthologs", self.fix["phyloprofile"],
                     "--gff-map", self.fix["gff_map"],
                     "--reference-seeds-file", self.fix["seeds"],
                     "--output", out, "--quiet", *extra])

    def test_the_run_still_finds_the_orthologs(self):
        out = tempfile.mkdtemp(prefix="synowl_noprefix_")
        self.assertEqual(self._run(out), 0)
        with open(os.path.join(out, "regions.tsv")) as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual(len(rows), 17, "every genome exactly once")
        statuses = {r["status"] for r in rows}
        self.assertIn("conserved", statuses)
        self.assertNotEqual(statuses, {"missing"},
                            "the spec carrying the orthologs was discarded")
        with open(os.path.join(out, "genes.tsv")) as fh:
            self.assertGreater(len(fh.readlines()), 1, "genes.tsv is empty")

    def test_only_the_assembly_labels_differ_from_the_prefixed_run(self):
        bare = tempfile.mkdtemp(prefix="synowl_bare_")
        full = tempfile.mkdtemp(prefix="synowl_full_")
        self.assertEqual(self._run(bare), 0)
        self.assertEqual(self._run(full, "--assembly-prefix", "ASM"), 0)

        def normalise(path):
            with open(os.path.join(path, "regions.tsv")) as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            for r in rows:
                r.pop("assembly_id"), r.pop("genome_id")
            return rows

        self.assertEqual(normalise(bare), normalise(full))

    def test_the_prefixed_run_matches_the_plain_table(self):
        a = tempfile.mkdtemp(prefix="synowl_pp_")
        b = tempfile.mkdtemp(prefix="synowl_tsv_")
        self.assertEqual(self._run(a, "--assembly-prefix", "ASM"), 0)
        self.assertEqual(main(["run", "--orthologs", self.fix["orthologs"],
                               "--gff-map", self.fix["gff_map"],
                               "--reference-seeds-file", self.fix["seeds"],
                               "--output", b, "--quiet"]), 0)
        with open(os.path.join(a, "regions.tsv")) as f1, open(os.path.join(b, "regions.tsv")) as f2:
            self.assertEqual(f1.read(), f2.read())
