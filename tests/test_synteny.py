"""Edge-case suite: the ten scenarios from the specification, end to end."""

import unittest
from typing import Dict

from conftest_paths import synthetic_fixture, taxa

from synowl.gff_parser import parse_gff
from synowl.parser import build_reference_region, read_orthologs
from synowl.synteny import (
    SyntenyParams,
    build_candidates,
    classify,
    dispersion,
    genome_status,
    longest_decreasing_indices,
    longest_increasing_indices,
    rank_candidates,
)

FIX = None
RESULTS: Dict[str, object] = {}
REGION = None


def setUpModule():
    global FIX, REGION
    FIX = synthetic_fixture()
    rows = read_orthologs(FIX["orthologs"], score_column="FAS_F")
    reference = parse_gff(FIX["reference_gff"], genome_id="ref")
    REGION = build_reference_region("region1", ["A", "B", "C", "D"], reference)

    index: Dict[str, Dict[str, list]] = {}
    scores: Dict[str, Dict[tuple, float]] = {}
    for row in rows:
        index.setdefault(row.taxon_id, {}).setdefault(row.seed_id, []).append(row.ortholog_id)
        if row.score is not None:
            scores.setdefault(row.taxon_id, {})[(row.seed_id, row.ortholog_id)] = row.score

    params = SyntenyParams.create(distance_cutoff=3)
    for taxon in taxa():
        assembly = taxon.split("_")[0].replace("tax", "ASM")
        genome = parse_gff(
            f"{FIX['gff_dir']}/{assembly}.gff3",
            genome_id=taxon,
            taxon_id=taxon,
            assembly_id=assembly,
        )
        RESULTS[taxon] = build_candidates(
            REGION, genome, index.get(taxon, {}), params, scores.get(taxon)
        )


def best(taxon, cutoff=3):
    return genome_status(RESULTS[taxon], REGION.n_seeds, cutoff)


class TestMonotoneSubsequences(unittest.TestCase):
    def test_increasing(self):
        self.assertEqual(longest_increasing_indices([0, 1, 2, 3]), [0, 1, 2, 3])
        self.assertEqual(longest_increasing_indices([]), [])
        self.assertEqual(len(longest_increasing_indices([0, 2, 1, 3])), 3)

    def test_decreasing(self):
        self.assertEqual(longest_decreasing_indices([3, 2, 1, 0]), [0, 1, 2, 3])

    def test_deterministic(self):
        seq = [2, 0, 3, 1, 4, 1, 5]
        self.assertEqual(longest_increasing_indices(seq), longest_increasing_indices(seq))


class TestCase01Conserved(unittest.TestCase):
    def test(self):
        cand, status = best("tax01_conserved")
        self.assertEqual(status, "conserved")
        self.assertEqual(cand.max_gap, 0)
        self.assertEqual(cand.observed_order, ["A", "B", "C", "D"])
        self.assertEqual(cand.orientation, "forward")


class TestCase02InsertedGenes(unittest.TestCase):
    def test(self):
        cand, status = best("tax02_inserted", cutoff=3)
        self.assertEqual(cand.gaps, [2, 0, 1])
        self.assertEqual(cand.max_gap, 2)
        self.assertEqual(cand.total_intervening_genes, 3)
        self.assertEqual(status, "conserved")

    def test_tight_cutoff_flips_it(self):
        self.assertEqual(best("tax02_inserted", cutoff=1)[1], "not_syntenic")


class TestCase03CutoffExceeded(unittest.TestCase):
    def test(self):
        cand, status = best("tax03_cutoff", cutoff=3)
        self.assertEqual(cand.max_gap, 5)
        self.assertEqual(status, "not_syntenic")

    def test_relaxing_cutoff_rescues_it(self):
        self.assertEqual(best("tax03_cutoff", cutoff=5)[1], "conserved")


class TestCase04Rearranged(unittest.TestCase):
    def test(self):
        cand, status = best("tax04_rearranged")
        self.assertEqual(status, "rearranged")
        self.assertEqual(cand.observed_order, ["A", "C", "B", "D"])  # order is preserved verbatim
        self.assertGreater(cand.n_out_of_order, 0)
        self.assertEqual(cand.max_gap, 0)  # adjacency alone is not conservation


class TestCase05ReversedBlock(unittest.TestCase):
    def test(self):
        cand, status = best("tax05_reversed")
        self.assertEqual(status, "conserved_reversed")
        self.assertEqual(cand.orientation, "reverse")
        self.assertEqual(cand.observed_order, ["D", "C", "B", "A"])
        self.assertEqual(cand.n_out_of_order, 0)
        self.assertEqual(cand.strand_concordance, 0.0)
        self.assertEqual(cand.inversion_support, "strand_consistent")

    def test_reverse_order_without_strand_flip_is_flagged(self):
        cand, status = best("tax11_reversed_nostrand")
        self.assertEqual(status, "conserved_reversed")  # order decides the class
        self.assertEqual(cand.inversion_support, "strand_inconsistent")  # strand qualifies it

    def test_reversed_with_insertions(self):
        cand, status = best("tax14_reversed_gaps")
        self.assertEqual(status, "conserved_reversed")
        self.assertEqual(cand.max_gap, 2)


class TestCase06DifferentContigs(unittest.TestCase):
    def test(self):
        cand, status = best("tax06_diff_contigs")
        self.assertEqual(status, "different_contigs")
        self.assertEqual(cand.n_found_seeds, 3)
        self.assertEqual(cand.seeds_on_other_contigs, ["D"])
        self.assertFalse(status in ("conserved", "conserved_reversed"))

    def test_no_candidate_ever_spans_two_contigs(self):
        for taxon, result in RESULTS.items():
            for cand in result.candidates:
                contigs = {occ.gene.contig for occ in cand.occurrences}
                self.assertLessEqual(len(contigs), 1, taxon)


class TestCase07MissingSeed(unittest.TestCase):
    def test(self):
        cand, status = best("tax07_missing_seed")
        self.assertEqual(cand.n_found_seeds, 3)
        self.assertEqual(REGION.n_seeds, 4)
        self.assertEqual(status, "partially_conserved")
        self.assertEqual(cand.observed_order, ["A", "B", "D"])
        # the partial region is still fully materialised for the viewer
        self.assertGreaterEqual(len(cand.interval_genes), 3)


class TestCase08MultipleOrthologs(unittest.TestCase):
    def test_best_block_wins_not_the_first_copy(self):
        cand, status = best("tax08_multi_ortholog")
        self.assertEqual(status, "conserved")
        self.assertEqual(cand.anchor_start.gene.gene_id, "tax08_multi_ortholog_A2")
        self.assertEqual(cand.anchor_end.gene.gene_id, "tax08_multi_ortholog_D1")

    def test_alternative_is_retained(self):
        ranked = rank_candidates(RESULTS["tax08_multi_ortholog"], 3)
        self.assertEqual(len(ranked), 2)
        self.assertEqual(ranked[1].n_found_seeds, 2)  # the A1/B1 decoy is not discarded


class TestCase09ContigEnds(unittest.TestCase):
    def test(self):
        cand, status = best("tax09_contig_end")
        self.assertTrue(cand.truncated_start)
        self.assertTrue(cand.truncated_end)
        self.assertEqual(status, "contig_boundary")

    def test_complete_region_at_a_contig_end_is_still_conserved(self):
        # tax01 has flanking context, tax09 does not; truncation only matters
        # when seeds are missing
        cand, status = best("tax01_conserved")
        self.assertEqual(status, "conserved")


class TestCase10DuplicatesAcrossContigs(unittest.TestCase):
    def test(self):
        cand, status = best("tax10_dup_contigs")
        self.assertEqual(status, "different_contigs")
        self.assertEqual(cand.n_found_seeds, 2)
        self.assertEqual(len(RESULTS["tax10_dup_contigs"].candidates), 2)


class TestMissingAndDuplicates(unittest.TestCase):
    def test_no_orthologs_at_all(self):
        cand, status = best("tax12_no_orthologs")
        self.assertIsNone(cand)
        self.assertEqual(status, "missing")

    def test_tandem_duplicate_is_not_a_rearrangement(self):
        cand, status = best("tax13_tandem_dup")
        self.assertEqual(status, "conserved")
        self.assertEqual(cand.n_duplicate_occurrences, 1)
        self.assertEqual(cand.n_out_of_order, 0)
        self.assertEqual(cand.observed_order, ["A", "B", "B", "C", "D"])


class TestClusteringSeparatesDistantCopies(unittest.TestCase):
    def test_far_apart_copies_never_merge(self):
        params = SyntenyParams.create(distance_cutoff=3)  # max_candidate_gap = 10
        result = RESULTS["tax08_multi_ortholog"]
        self.assertEqual(len(result.candidates), 2)
        gaps = [g for c in result.candidates for g in c.gaps]
        self.assertTrue(all(g <= params.max_candidate_gap for g in gaps))


def disp(taxon, cutoff=3):
    result = RESULTS[taxon]
    best, _status = best_and_status(taxon, cutoff)
    return dispersion(result, best)


def best_and_status(taxon, cutoff=3):
    return genome_status(RESULTS[taxon], REGION.n_seeds, cutoff)


class TestDispersionAxis(unittest.TestCase):
    """Second, orthogonal axis: where the genome's seed orthologs actually live."""

    def test_single_locus(self):
        self.assertEqual(disp("tax01_conserved"), "single_locus")
        self.assertEqual(disp("tax13_tandem_dup"), "single_locus")  # tandem copy is in-region

    def test_dispersed_copy_does_not_change_the_status(self):
        cand, status = best("tax15_dispersed_copy")
        self.assertEqual(status, "conserved")            # axis 1 unchanged
        self.assertEqual(disp("tax15_dispersed_copy"), "dispersed_copies")  # axis 2 carries it
        self.assertEqual(cand.dispersed_seeds, ["B"])
        self.assertEqual(len(cand.ghosts), 1)
        self.assertEqual(cand.ghosts[0].seed_id, "B")
        self.assertNotEqual(cand.ghosts[0].gene.contig, cand.contig)

    def test_split_locus(self):
        self.assertEqual(disp("tax06_diff_contigs"), "split_locus")

    def test_complementary_loci(self):
        self.assertEqual(disp("tax10_dup_contigs"), "complementary_loci")

    def test_duplicated_locus(self):
        self.assertEqual(disp("tax16_duplicated_locus"), "duplicated_locus")

    def test_none_when_no_orthologs(self):
        self.assertEqual(disp("tax12_no_orthologs"), "none")

    def test_axis_is_total_at_every_cutoff(self):
        from synowl.models import ALL_DISPERSIONS

        for cutoff in range(0, 11):
            for taxon in RESULTS:
                self.assertIn(disp(taxon, cutoff), ALL_DISPERSIONS, f"{taxon} @ {cutoff}")


class TestSeedCopyAccounting(unittest.TestCase):
    def test_genome_wide_copy_counts(self):
        cand, _ = best("tax15_dispersed_copy")
        self.assertEqual(cand.seed_copy_counts["B"], 2)
        self.assertEqual(cand.in_region_copy_counts["B"], 1)

    def test_contig_partition(self):
        cand, _ = best("tax10_dup_contigs")
        self.assertEqual(cand.contig_seed_partition, "c1:{A,B}|c2:{C,D}")

    def test_n_loci_and_union_coverage(self):
        result = RESULTS["tax10_dup_contigs"]
        self.assertEqual(result.n_loci, 2)
        self.assertEqual(len(result.union_seeds), 4)


class TestOrthologScores(unittest.TestCase):
    def test_score_breaks_a_tie_geometry_cannot(self):
        # two identical loci on c1 and c2; without scores the contig name decides
        cand, status = best("tax17_score_pick")
        self.assertEqual(status, "conserved")
        self.assertEqual(cand.contig, "c2")
        self.assertEqual(cand.anchor_start.gene.gene_id, "tax17_score_pick_A2")
        self.assertAlmostEqual(cand.mean_score, 0.99, places=6)

    def test_equal_scores_fall_back_to_the_stable_tiebreak(self):
        cand, _ = best("tax16_duplicated_locus")
        self.assertEqual(cand.contig, "c1")

    def test_low_scoring_stray_copy_is_flagged(self):
        cand, _ = best("tax15_dispersed_copy")
        self.assertEqual(cand.ghost_is_paralog, [True])

    def test_equal_scoring_copies_are_not_flagged(self):
        cand, _ = best("tax16_duplicated_locus")
        self.assertTrue(not any(cand.ghost_is_paralog))

    def test_score_is_a_late_tiebreak_not_an_override(self):
        # tax17's c1 copies score 0.40 vs c2's 0.99, but if c1 held MORE seeds it
        # would still win: seed count outranks score.
        key_c2 = None
        for cand in RESULTS["tax17_score_pick"].candidates:
            if cand.contig == "c2":
                key_c2 = cand
        self.assertIsNotNone(key_c2)
        self.assertEqual(key_c2.n_found_seeds, 4)


class TestClassificationLadderIsTotal(unittest.TestCase):
    def test_every_genome_gets_a_known_status_at_every_cutoff(self):
        from synowl.models import ALL_STATUSES

        for cutoff in range(0, 11):
            for taxon in RESULTS:
                _c, status = best(taxon, cutoff)
                self.assertIn(status, ALL_STATUSES, f"{taxon} @ {cutoff}")


if __name__ == "__main__":
    unittest.main()


class TestReferenceAnchoring(unittest.TestCase):
    """Choosing a genome as the reference re-frames the whole comparison."""

    def _anchor(self, taxon="tax14_reversed_gaps", assembly="ASM14"):
        from synowl.parser import read_orthologs
        from synowl.synteny import anchor_reference

        rows = read_orthologs(FIX["orthologs"])
        seed_map: Dict[str, list] = {}
        for row in rows:
            if row.taxon_id == taxon:
                seed_map.setdefault(row.seed_id, []).append(row.ortholog_id)
        genome = parse_gff(f"{FIX['gff_dir']}/{assembly}.gff3", genome_id=taxon,
                           taxon_id=taxon, assembly_id=assembly)
        region = build_reference_region("region1", ["A", "B", "C", "D"])
        ok = anchor_reference(region, genome, seed_map, SyntenyParams.create(distance_cutoff=3))
        return ok, region, genome

    def test_seed_order_follows_the_reference_genome(self):
        ok, region, _ = self._anchor()
        self.assertTrue(ok)
        # tax14 carries the locus the other way round: the reference says so
        self.assertEqual(region.seeds, ["D", "C", "B", "A"])
        self.assertTrue(region.reversed_vs_input)

    def test_reference_keeps_the_genes_between_the_seeds(self):
        _, region, _ = self._anchor()
        self.assertGreater(len(region.context_genes), region.n_seeds)
        anchors = [g for g in region.context_genes if g.gene_id in region.seed_of_gene]
        self.assertEqual(len(anchors), region.n_seeds)
        # contig order, not seed order
        indices = [g.index for g in region.context_genes]
        self.assertEqual(indices, sorted(indices))

    def test_a_forward_reference_leaves_the_order_alone(self):
        _, region, _ = self._anchor("tax01_conserved", "ASM01")
        self.assertEqual(region.seeds, ["A", "B", "C", "D"])
        self.assertFalse(region.reversed_vs_input)

    def test_reference_orientation_flips_every_other_genome(self):
        """The point of the exercise: statuses are relative to the reference."""
        from synowl.synteny import anchor_reference

        rows = read_orthologs(FIX["orthologs"])
        index: Dict[str, Dict[str, list]] = {}
        for row in rows:
            index.setdefault(row.taxon_id, {}).setdefault(row.seed_id, []).append(row.ortholog_id)
        params = SyntenyParams.create(distance_cutoff=3)
        _, region, ref_genome = self._anchor()

        def status(taxon, assembly):
            genome = parse_gff(f"{FIX['gff_dir']}/{assembly}.gff3", genome_id=taxon,
                               taxon_id=taxon, assembly_id=assembly)
            result = build_candidates(region, genome, index.get(taxon, {}), params)
            return genome_status(result, region.n_seeds, 3)[1]

        self.assertEqual(status("tax05_reversed", "ASM05"), "conserved")
        self.assertEqual(status("tax01_conserved", "ASM01"), "conserved_reversed")

    def test_a_genome_without_the_locus_cannot_anchor(self):
        ok, region, _ = self._anchor("tax12_no_orthologs", "ASM12")
        self.assertFalse(ok)
        self.assertEqual(region.seeds, ["A", "B", "C", "D"])
        self.assertEqual(region.context_genes, [])


class TestSeedWindow(unittest.TestCase):
    """One seed plus a window, instead of a seed list."""

    def _genome(self, taxon="tax02_inserted", assembly="ASM02"):
        from synowl.parser import read_orthologs

        rows = read_orthologs(FIX["orthologs"])
        seed_map: Dict[str, list] = {}
        for row in rows:
            if row.taxon_id == taxon:
                seed_map.setdefault(row.seed_id, []).append(row.ortholog_id)
        genome = parse_gff(f"{FIX['gff_dir']}/{assembly}.gff3", genome_id=taxon,
                           taxon_id=taxon, assembly_id=assembly)
        return genome, seed_map, ["A", "B", "C", "D"]

    def test_seed_unit_counts_neighbours_that_have_orthologs(self):
        from synowl.synteny import seed_window

        genome, seed_map, seeds = self._genome()
        w = seed_window(genome, seed_map, seeds, "B", 1, "seeds")
        self.assertEqual(w.seeds, ["A", "B", "C"])

    def test_gene_unit_counts_positions_on_the_contig(self):
        """ASM02 has A, three genes of filler, then B C, filler, D."""
        from synowl.synteny import seed_window

        genome, seed_map, seeds = self._genome()
        w = seed_window(genome, seed_map, seeds, "B", 1, "genes")
        self.assertEqual(w.seeds, ["B", "C"])          # A is too far to reach
        self.assertEqual(w.n_genes_spanned, 2)

    def test_a_wide_enough_gene_window_catches_up(self):
        from synowl.synteny import seed_window

        genome, seed_map, seeds = self._genome()
        # B sits at index 3 with A at 0 and D at 6, so +-3 reaches both ends
        self.assertEqual(seed_window(genome, seed_map, seeds, "B", 3, "genes").seeds,
                         ["A", "B", "C", "D"])
        self.assertEqual(seed_window(genome, seed_map, seeds, "B", 2, "genes").seeds,
                         ["B", "C"])

    def test_window_is_clipped_at_the_ends_not_wrapped(self):
        from synowl.synteny import seed_window

        genome, seed_map, seeds = self._genome("tax01_conserved", "ASM01")
        w = seed_window(genome, seed_map, seeds, "A", 2, "seeds")
        self.assertEqual(w.seeds, ["A", "B", "C"])     # nothing upstream of A

    def test_seed_order_follows_the_reference_not_the_argument(self):
        """ASM05 carries the locus the other way round."""
        from synowl.synteny import seed_window

        genome, seed_map, seeds = self._genome("tax05_reversed", "ASM05")
        w = seed_window(genome, seed_map, seeds, "C", 1, "seeds")
        self.assertEqual(w.seeds, ["D", "C", "B"])
        self.assertEqual(w.anchor, "C")

    def test_an_unknown_anchor_says_so(self):
        from synowl.synteny import SeedWindowError, seed_window

        genome, seed_map, seeds = self._genome()
        with self.assertRaises(SeedWindowError) as ctx:
            seed_window(genome, seed_map, seeds, "NOT_A_SEED", 1, "seeds")
        self.assertIn("not in the ortholog table", str(ctx.exception))

    def test_a_bad_unit_is_refused(self):
        from synowl.synteny import SeedWindowError, seed_window

        genome, seed_map, seeds = self._genome()
        with self.assertRaises(SeedWindowError):
            seed_window(genome, seed_map, seeds, "B", 1, "kilobases")

    def test_the_anchor_copy_with_the_most_company_wins(self):
        """ASM16 has the whole locus twice; the window must not straddle them."""
        from synowl.synteny import seed_window

        genome, seed_map, seeds = self._genome("tax16_duplicated_locus", "ASM16")
        w = seed_window(genome, seed_map, seeds, "B", 1, "seeds")
        self.assertEqual(w.seeds, ["A", "B", "C"])
        self.assertEqual(w.n_genes_spanned, 3)


class TestWindowDemoData(unittest.TestCase):
    """The sparse `cw` cluster exists so the two units are visibly different.

    These pin the numbers CASES.md advertises: a demo that quietly stopped
    demonstrating anything would be worse than no demo.
    """

    @classmethod
    def setUpClass(cls):
        from synowl.parser import read_orthologs

        rows = read_orthologs(FIX["orthologs"])
        cls.seed_map = {}
        for row in rows:
            if row.taxon_id == "tax01_conserved":
                cls.seed_map.setdefault(row.seed_id, []).append(row.ortholog_id)
        cls.all_seeds = sorted({row.seed_id for row in rows})
        cls.genome = parse_gff(f"{FIX['gff_dir']}/ASM01.gff3",
                               genome_id="tax01_conserved", taxon_id="tax01_conserved",
                               assembly_id="ASM01")

    def _window(self, size, unit):
        from synowl.synteny import seed_window

        return seed_window(self.genome, self.seed_map, self.all_seeds, "w4", size, unit)

    def test_the_two_units_disagree_on_the_demo_data(self):
        by_seeds = self._window(2, "seeds")
        by_genes = self._window(2, "genes")
        self.assertEqual(by_seeds.seeds, ["w2", "w3", "w4", "w5", "w6"])
        self.assertEqual(by_genes.seeds, ["w3", "w4"])
        self.assertNotEqual(by_seeds.seeds, by_genes.seeds)

    def test_a_seed_window_always_fills_up(self):
        self.assertEqual(len(self._window(1, "seeds").seeds), 3)
        self.assertEqual(len(self._window(3, "seeds").seeds), 7)

    def test_a_gene_window_can_come_back_with_one_seed(self):
        w = self._window(1, "genes")
        self.assertEqual(w.seeds, ["w4"])       # w4's neighbours have no orthologs

    def test_a_window_never_leaves_the_anchors_contig(self):
        """The question behind the naming: no window around D reaches w1."""
        from synowl.synteny import seed_window

        w = seed_window(self.genome, self.seed_map, self.all_seeds, "D", 99, "genes")
        self.assertEqual(w.contig, "c1")
        self.assertEqual(w.seeds, ["A", "B", "C", "D"])
        self.assertNotIn("w1", w.seeds)

    def test_the_tight_cluster_is_untouched_by_the_sparse_one(self):
        """A B C D must still behave exactly as the other cases assert."""
        self.assertEqual(best("tax01_conserved")[1], "conserved")
        self.assertEqual(best("tax05_reversed")[1], "conserved_reversed")
        self.assertEqual(REGION.seeds, ["A", "B", "C", "D"])
