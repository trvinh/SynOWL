"""Gaps are judged against the reference, not in absolute genes.

A seed neighbourhood is rarely a row of adjacent genes: in a real cluster the
seeds sit among genes the ortholog table does not cover.  A genome that keeps
exactly the reference's spacing must therefore come out ``conserved`` -- only
the genes it carries *beyond* the reference may count against the cutoff.
"""

import unittest
from typing import Dict, List

from synowl.models import Gene, Genome, ReferenceRegion
from synowl.synteny import (
    SyntenyParams,
    build_candidates,
    genome_status,
    reference_gap,
)


def make_genome(name: str, layout: Dict[str, List[str]]) -> Genome:
    """``{"c1": [".", "A", ".", "B"]}`` -> a genome; ``.`` is a gene with no ortholog.

    A seed token becomes the gene id ``<name>_<token>``.
    """
    genome = Genome(genome_id=name, taxon_id=name, assembly_id=name)
    for contig, tokens in layout.items():
        genes = []
        for i, token in enumerate(tokens):
            gid = f"{name}_{contig}_{i}" if token == "." else f"{name}_{token}"
            gene = Gene(gene_id=gid, contig=contig, start=i * 1000 + 1,
                        end=i * 1000 + 900, strand="+", index=i)
            genes.append(gene)
            genome.by_id.setdefault(gid, []).append(gene)
        genome.contigs[contig] = genes
    return genome


#: A . . . . . B C . . . . . . . D   -> reference gaps 5, 0, 6
REF_LAYOUT = {"r1": ["A", ".", ".", ".", ".", ".", "B", "C",
                     ".", ".", ".", ".", ".", ".", "D"]}
SEEDS = ["A", "B", "C", "D"]


def make_region() -> ReferenceRegion:
    ref = make_genome("ref", REF_LAYOUT)
    region = ReferenceRegion(region_id="r", seeds=list(SEEDS))
    region.genes = {s: ref.lookup(f"ref_{s}")[0] for s in SEEDS}
    return region


def run(layout, relative=True, cutoff=3, max_candidate_gap=None):
    region = make_region()
    genome = make_genome("g", layout)
    seed_map = {s: [f"g_{s}"] for s in SEEDS}
    params = SyntenyParams.create(distance_cutoff=cutoff, max_candidate_gap=max_candidate_gap,
                                  relative_gaps=relative)
    result = build_candidates(region, genome, seed_map, params)
    return result, genome_status(result, region.n_seeds, cutoff)


class TestReferenceGap(unittest.TestCase):
    def setUp(self):
        self.region = make_region()

    def test_counts_genes_between_the_two_reference_seeds(self):
        self.assertEqual(reference_gap(self.region, "A", "B"), 5)
        self.assertEqual(reference_gap(self.region, "B", "C"), 0)
        self.assertEqual(reference_gap(self.region, "C", "D"), 6)

    def test_is_symmetric(self):
        self.assertEqual(reference_gap(self.region, "D", "C"), 6)

    def test_spans_a_missing_seed(self):
        # B absent from a genome: A -> C spans B itself plus both gaps
        self.assertEqual(reference_gap(self.region, "A", "C"), 6)

    def test_unknown_is_zero(self):
        self.assertEqual(reference_gap(self.region, "A", "X"), 0)
        self.assertEqual(reference_gap(self.region, "A", "A"), 0)
        self.assertEqual(reference_gap(ReferenceRegion("r", SEEDS), "A", "B"), 0)


class TestRelativeGaps(unittest.TestCase):
    def test_genome_identical_to_the_reference_is_conserved(self):
        result, (cand, status) = run({"c": list(REF_LAYOUT["r1"])})
        self.assertEqual(status, "conserved")
        self.assertEqual(cand.gaps, [5, 0, 6])
        self.assertEqual(cand.ref_gaps, [5, 0, 6])
        self.assertEqual(cand.gap_excess, [0, 0, 0])
        self.assertEqual(cand.max_excess, 0)
        self.assertEqual(len(result.candidates), 1)

    def test_absolute_mode_keeps_the_old_reading(self):
        _result, (cand, status) = run({"c": list(REF_LAYOUT["r1"])}, relative=False)
        self.assertEqual(status, "not_syntenic")
        self.assertEqual(cand.ref_gaps, [0, 0, 0])
        self.assertEqual(cand.max_excess, 6)

    def test_only_genes_beyond_the_reference_count(self):
        # four extra genes between B and C: excess 4 > cutoff 3
        layout = ["A"] + ["."] * 5 + ["B", ".", ".", ".", ".", "C"] + ["."] * 6 + ["D"]
        _result, (cand, status) = run({"c": layout})
        self.assertEqual(cand.gap_excess, [0, 4, 0])
        self.assertEqual(status, "not_syntenic")
        _result, (_cand, status) = run({"c": layout}, cutoff=4)
        self.assertEqual(status, "conserved")

    def test_a_tighter_genome_is_not_penalised(self):
        _result, (cand, status) = run({"c": ["A", "B", "C", "D"]})
        self.assertEqual(cand.gap_excess, [0, 0, 0])
        self.assertEqual(status, "conserved")

    def test_reversed_block_uses_the_same_spacing(self):
        layout = list(reversed(["A"] + ["."] * 5 + ["B", "C"] + ["."] * 6 + ["D"]))
        _result, (cand, status) = run({"c": layout})
        self.assertEqual(cand.ref_gaps, [6, 0, 5])
        self.assertEqual(status, "conserved_reversed")

    def test_clustering_follows_the_reference_spacing(self):
        # with the candidate gap at 4, the reference gaps of 5 and 6 would split
        # an absolute reading into three loci; relative to the reference it is one
        layout = {"c": list(REF_LAYOUT["r1"])}
        result, (_cand, status) = run(layout, max_candidate_gap=4)
        self.assertEqual(len(result.candidates), 1)
        self.assertEqual(status, "conserved")
        result, _ = run(layout, relative=False, max_candidate_gap=4)
        self.assertEqual(len(result.candidates), 3)

    def test_a_distant_locus_still_splits_off(self):
        # D 30 genes beyond its reference position: excess 30 > candidate gap 10
        layout = [".", "A"] + ["."] * 5 + ["B", "C"] + ["."] * 36 + ["D", "."]
        result, (cand, status) = run({"c": layout})
        self.assertEqual(len(result.candidates), 2)
        self.assertEqual(cand.found_seeds, ["A", "B", "C"])
        self.assertEqual(status, "partially_conserved")


if __name__ == "__main__":
    unittest.main()


class TestSwitches(unittest.TestCase):
    def test_cli_flag(self):
        from synowl.app import build_parser
        args = build_parser().parse_args(["run", "--orthologs", "x", "--gff-dir", "d",
                                          "--reference-seeds", "A,B", "--absolute-gaps"])
        self.assertTrue(args.absolute_gaps)

    def test_app_config_and_command(self):
        from synowl import webapp
        on = webapp._base_config({"orthologs": "x", "gff_dir": "d", "seeds": "A,B"})
        off = webapp._base_config({"orthologs": "x", "gff_dir": "d", "seeds": "A,B",
                                   "absolute_gaps": True})
        self.assertTrue(on.params.relative_gaps)
        self.assertFalse(off.params.relative_gaps)
        self.assertIn("--absolute-gaps", webapp._command_for({"absolute_gaps": True}))
        self.assertNotIn("--absolute-gaps", webapp._command_for({"absolute_gaps": False}))

    def test_app_page_offers_the_switch(self):
        from synowl.visualization import build_app_page
        page = build_app_page()
        self.assertIn('id="relative_gaps"', page)
        self.assertIn("o.absolute_gaps", page)
