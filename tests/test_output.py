"""Output tables, the JSON payload, and the Python/JS classifier mirror."""

import csv
import json
import os
import tempfile
import unittest
from typing import Dict, List

from conftest_paths import synthetic_fixture, taxa

from synowl.gff_parser import parse_gff
from synowl.output import build_json_payload, write_all
from synowl.parser import build_reference_region, read_orthologs
from synowl.synteny import (
    SyntenyParams,
    build_candidates,
    classify,
    dispersion,
    rank_key,
)
from synowl.visualization import render_viewer

FIX = None
REGION = None
RESULTS: List = []
PARAMS = SyntenyParams.create(distance_cutoff=3)


def setUpModule():
    global FIX, REGION, RESULTS
    FIX = synthetic_fixture()
    rows = read_orthologs(FIX["orthologs"], score_column="FAS_F")
    reference = parse_gff(FIX["reference_gff"], genome_id="ref_species")
    REGION = build_reference_region("region1", ["A", "B", "C", "D"], reference)

    index: Dict[str, Dict[str, list]] = {}
    scores: Dict[str, Dict[tuple, float]] = {}
    for row in rows:
        index.setdefault(row.taxon_id, {}).setdefault(row.seed_id, []).append(row.ortholog_id)
        if row.score is not None:
            scores.setdefault(row.taxon_id, {})[(row.seed_id, row.ortholog_id)] = row.score

    for taxon in taxa():
        assembly = taxon.split("_")[0].replace("tax", "ASM")
        genome = parse_gff(
            f"{FIX['gff_dir']}/{assembly}.gff3",
            genome_id=taxon,
            taxon_id=taxon,
            assembly_id=assembly,
        )
        RESULTS.append(
            build_candidates(REGION, genome, index.get(taxon, {}), PARAMS, scores.get(taxon))
        )


# ---------------------------------------------------------------- JS mirror
def js_classify(cand: dict, n_expected: int, cutoff: int) -> str:
    """Transcription of the classifier that ships inside viewer_template.html."""
    if not cand["occ"]:
        return "missing"
    if cand["mx"] > cutoff:
        return "not_syntenic"
    if cand["ooo"] > 0:
        return "rearranged"
    if len({o[0] for o in cand["occ"]}) >= n_expected:
        return "conserved_reversed" if cand["ori"] else "conserved"
    if cand["elsew"]:
        return "different_contigs"
    if cand["ts"] or cand["te"]:
        return "contig_boundary"
    return "partially_conserved"


def js_rank_key(cand: dict, strings: List[str], cutoff: int):
    n_found = len({o[0] for o in cand["occ"]})
    return (
        -n_found,
        1 if cand["ooo"] > 0 else 0,
        0 if cand["mx"] <= cutoff else 1,
        cand["mx"],
        cand["ti"],
        cand["dup"],
        -cand.get("ms", 0),
        strings[cand["c"]],
        cand["occ"][0][1] if cand["occ"] else 0,
    )


def js_dispersion(row: dict, best: dict, jaccard: float = 0.5) -> str:
    """Transcription of dispersionOf() from viewer_template.html."""
    if not best or not best["occ"]:
        return "none"
    if not best.get("gh"):
        return "single_locus"
    bs = {o[0] for o in best["occ"]}
    others = [c for c in row["cands"]
              if c is not best and len({o[0] for o in c["occ"]}) >= 2]
    for other in others:
        os_ = {o[0] for o in other["occ"]}
        union = bs | os_
        if union and len(bs & os_) / len(union) >= jaccard:
            return "duplicated_locus"
    for other in others:
        if not ({o[0] for o in other["occ"]} & bs):
            return "complementary_loci"
    if {g[0] for g in best["gh"]} - bs:
        return "split_locus"
    return "dispersed_copies"


class TestJsonPayloadMirrorsPython(unittest.TestCase):
    def setUp(self):
        self.payload = build_json_payload([(REGION, RESULTS)], PARAMS, max_candidates=99)
        self.strings = self.payload["strings"]
        self.by_gid = {row["gid"]: row for row in self.payload["regions"][0]["rows"]}

    def test_every_genome_present(self):
        self.assertEqual(len(self.by_gid), len(RESULTS))

    def test_classification_identical_at_every_cutoff(self):
        n_exp = REGION.n_seeds
        for cutoff in range(0, 11):
            for result in RESULTS:
                json_row = self.by_gid[result.genome_id]
                for cand, jc in zip(
                    sorted(result.candidates, key=lambda c: c.candidate_index),
                    sorted(json_row["cands"], key=lambda c: c["ci"]),
                ):
                    self.assertEqual(
                        classify(cand, n_exp, cutoff),
                        js_classify(jc, n_exp, cutoff),
                        f"{result.genome_id} cand {cand.candidate_index} @ cutoff {cutoff}",
                    )

    def test_ranking_identical_at_every_cutoff(self):
        for cutoff in range(0, 11):
            for result in RESULTS:
                if not result.candidates:
                    continue
                json_row = self.by_gid[result.genome_id]
                py = min(result.candidates, key=lambda c: rank_key(c, cutoff)).candidate_index
                js = min(json_row["cands"], key=lambda c: js_rank_key(c, self.strings, cutoff))["ci"]
                self.assertEqual(py, js, f"{result.genome_id} @ cutoff {cutoff}")

    def test_dispersion_identical_at_every_cutoff(self):
        for cutoff in range(0, 11):
            for result in RESULTS:
                json_row = self.by_gid[result.genome_id]
                py_best = (
                    min(result.candidates, key=lambda c: rank_key(c, cutoff))
                    if result.candidates else None
                )
                js_best = (
                    min(json_row["cands"], key=lambda c: js_rank_key(c, self.strings, cutoff))
                    if json_row["cands"] else None
                )
                self.assertEqual(
                    dispersion(result, py_best),
                    js_dispersion(json_row, js_best),
                    f"{result.genome_id} @ cutoff {cutoff}",
                )

    def test_ghosts_are_exported(self):
        row = self.by_gid["tax15_dispersed_copy"]
        best = min(row["cands"], key=lambda c: js_rank_key(c, self.strings, 3))
        self.assertEqual(len(best["gh"]), 1)
        self.assertEqual(best["gh"][0][7], 1)  # flagged likely paralog

    def test_payload_is_json_serialisable_and_compact(self):
        blob = json.dumps(self.payload, separators=(",", ":"))
        self.assertLess(len(blob) / max(1, len(RESULTS)), 8000)  # bytes per genome


class TestTables(unittest.TestCase):
    def setUp(self):
        self.out = tempfile.mkdtemp(prefix="synowl_out_")
        self.counts = write_all(self.out, [(REGION, RESULTS)], PARAMS)

    def _read(self, name):
        with open(os.path.join(self.out, name)) as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    def test_files_written(self):
        for name in ("regions.tsv", "regions_all_candidates.tsv", "genes.tsv", "links.tsv", "synteny.json"):
            self.assertTrue(os.path.exists(os.path.join(self.out, name)), name)

    def test_one_best_region_row_per_genome(self):
        rows = self._read("regions.tsv")
        self.assertEqual(len(rows), len(RESULTS))
        self.assertTrue(all(r["is_best_candidate"] == "TRUE" for r in rows))

    def test_region_columns_cover_the_spec(self):
        required = {
            "taxon_id", "reference_region_id", "anchor_start_seed", "anchor_start_ortholog",
            "anchor_end_seed", "anchor_end_ortholog", "contig", "n_expected_seeds",
            "n_found_seeds", "observed_order", "expected_order", "orientation", "max_gap",
            "total_intervening_genes", "n_intervening_genes", "same_contig", "syntenic", "status",
        }
        self.assertTrue(required.issubset(set(self._read("regions.tsv")[0].keys())))

    def test_gene_rows_preserve_observed_order(self):
        rows = [r for r in self._read("genes.tsv") if r["taxon_id"] == "tax04_rearranged"]
        seeds = [r["seed_id"] for r in rows if r["is_seed_ortholog"] == "TRUE"]
        self.assertEqual(seeds, ["A", "C", "B", "D"])

    def test_context_genes_flagged(self):
        rows = [r for r in self._read("genes.tsv") if r["taxon_id"] == "tax02_inserted"]
        ctx = [r for r in rows if r["is_context_gene"] == "TRUE"]
        self.assertEqual(len(ctx), 3)
        self.assertTrue(all(r["seed_id"] == "NA" for r in ctx))
        self.assertTrue(all(r["is_seed_ortholog"] == "FALSE" for r in ctx))

    def test_links_only_for_seed_orthologs(self):
        rows = self._read("links.tsv")
        self.assertTrue(all(r["seed_id"] in ("A", "B", "C", "D") for r in rows))
        best = [r for r in rows if r["in_best_candidate"] == "TRUE"]
        self.assertTrue(len(best) < len(rows))  # alternatives kept too

    def test_dispersion_columns(self):
        by_taxon = {r["taxon_id"]: r for r in self._read("regions.tsv")}
        expected = {
            "tax01_conserved": "single_locus",
            "tax06_diff_contigs": "split_locus",
            "tax10_dup_contigs": "complementary_loci",
            "tax12_no_orthologs": "none",
            "tax15_dispersed_copy": "dispersed_copies",
            "tax16_duplicated_locus": "duplicated_locus",
        }
        for taxon, disp in expected.items():
            self.assertEqual(by_taxon[taxon]["dispersion"], disp, taxon)

    def test_seed_copy_accounting(self):
        by_taxon = {r["taxon_id"]: r for r in self._read("regions.tsv")}
        row = by_taxon["tax15_dispersed_copy"]
        self.assertEqual(row["seed_copies"], "A:1/1,B:2/1,C:1/1,D:1/1")
        self.assertEqual(row["dispersed_seeds"], "B")
        self.assertEqual(row["n_copies_elsewhere"], "1")
        self.assertEqual(row["contig_seed_partition"], "c1:{A,B,C,D}|c2:{B}")
        # a seed that is inside the region AND duplicated elsewhere is now visible
        self.assertEqual(by_taxon["tax01_conserved"]["dispersed_seeds"], "")

    def test_links_copy_class_and_paralog_flag(self):
        rows = [r for r in self._read("links.tsv") if r["taxon_id"] == "tax15_dispersed_copy"]
        by_class = {r["copy_class"] for r in rows}
        self.assertEqual(by_class, {"in_region", "dispersed_other_contig"})
        stray = [r for r in rows if r["copy_class"] == "dispersed_other_contig"][0]
        self.assertEqual(stray["seed_id"], "B")
        self.assertEqual(stray["likely_paralog"], "TRUE")
        self.assertTrue(float(stray["score_delta_vs_region_best"]) < 0)
        self.assertTrue(all(r["likely_paralog"] == "FALSE"
                            for r in self._read("links.tsv")
                            if r["taxon_id"] == "tax16_duplicated_locus"))

    def test_syntenic_flag_is_strict(self):
        by_taxon = {r["taxon_id"]: r for r in self._read("regions.tsv")}
        self.assertEqual(by_taxon["tax01_conserved"]["syntenic"], "TRUE")
        self.assertEqual(by_taxon["tax05_reversed"]["syntenic"], "TRUE")
        for taxon in ("tax04_rearranged", "tax06_diff_contigs", "tax07_missing_seed",
                      "tax03_cutoff", "tax12_no_orthologs"):
            self.assertEqual(by_taxon[taxon]["syntenic"], "FALSE", taxon)


class TestViewer(unittest.TestCase):
    def test_inline_viewer_is_self_contained(self):
        payload = build_json_payload([(REGION, RESULTS)], PARAMS)
        path = os.path.join(tempfile.mkdtemp(), "viewer.html")
        render_viewer(payload, path, title="t")
        html = open(path, encoding="utf-8").read()
        self.assertNotIn("__SYNTENY_DATA__", html)
        self.assertNotIn("__TITLE__", html)
        self.assertNotIn("https://", html.split("<script")[0])  # no external assets
        self.assertIn('id="synteny-data"', html)
        start = html.index('id="synteny-data"')
        blob = html[html.index(">", start) + 1 : html.index("</script>", start)]
        json.loads(blob)  # the embedded payload must round-trip


if __name__ == "__main__":
    unittest.main()
