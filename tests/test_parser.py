import tempfile
import unittest

from conftest_paths import synthetic_fixture  # noqa: F401

from synowl.parser import (
    OrthologParseError,
    build_reference_region,
    read_orthologs,
    read_region_definitions,
    read_seed_list,
    split_phyloprofile_id,
)
from synowl.gff_parser import parse_gff


def _tmp(text, suffix=".tsv"):
    path = tempfile.mktemp(suffix=suffix)
    with open(path, "w") as fh:
        fh.write(text)
    return path


PHYLO = (
    "geneID\tncbiID\torthoID\tFAS_F\tFAS_B\n"
    "WP_1.1\tncbi562\tWP_1.1|ESCCO@562@000005845|WP_1.1|1\t1.0\t1.0\n"
    "WP_1.1\tncbi562\tfdogMA\tNA\tNA\n"
    "WP_2.1\tncbi28090\tWP_2.1|ACILW@28090@050703235|WP_2.1|1\t1.0\t1.0\n"
)

PLAIN = "A\ttax1\tA1\tass1\nB\ttax1\tB1\tass1\n"

CHECKED = (
    "geneID\tncbiID\torthoID\tassembly\n"
    "A\tncbi562\tA1\tGCF_1.1\n"
    "B\tncbi562\tB1\tGCF_1.1\n"
)


class TestPhyloProfileId(unittest.TestCase):
    def test_split(self):
        self.assertEqual(
            split_phyloprofile_id("WP_000718002.1|ESCCO@562@000005845|WP_000718002.1|1"),
            ("WP_000718002.1", "000005845"),
        )

    def test_not_composite(self):
        self.assertIsNone(split_phyloprofile_id("WP_000718002.1"))


class TestReadOrthologs(unittest.TestCase):
    def test_phyloprofile_is_decomposed_and_masked_rows_dropped(self):
        rows = read_orthologs(_tmp(PHYLO))
        self.assertEqual(len(rows), 2)  # the fdogMA placeholder is skipped
        self.assertEqual(rows[0].ortholog_id, "WP_1.1")
        self.assertEqual(rows[0].assembly_id, "000005845")
        self.assertEqual(rows[0].genome_id, "ncbi562|000005845")

    def test_headerless_positional(self):
        rows = read_orthologs(_tmp(PLAIN))
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0].assembly_id, "ass1")

    def test_header_autodetect(self):
        rows = read_orthologs(_tmp(CHECKED))
        self.assertEqual(rows[0].seed_id, "A")
        self.assertEqual(rows[0].taxon_id, "ncbi562")
        self.assertEqual(rows[0].assembly_id, "GCF_1.1")

    def test_explicit_columns(self):
        rows = read_orthologs(_tmp(CHECKED), columns=["geneID", "ncbiID", "orthoID", "assembly"])
        self.assertEqual(len(rows), 2)

    def test_empty(self):
        with self.assertRaises(OrthologParseError):
            read_orthologs(_tmp("\n"))


class TestSeedList(unittest.TestCase):
    def test_one_seed_per_line_order_preserved(self):
        seeds, labels = read_seed_list(_tmp("D\nB\nA\nC\n", ".txt"))
        self.assertEqual(seeds, ["D", "B", "A", "C"])   # verbatim, never sorted
        self.assertEqual(labels, {})

    def test_comments_blanks_and_duplicates(self):
        seeds, _ = read_seed_list(_tmp("# core\n\nA\nB   # trailing\n\nA\nC\n", ".txt"))
        self.assertEqual(seeds, ["A", "B", "C"])

    def test_optional_label_column(self):
        seeds, labels = read_seed_list(
            _tmp("WP_1.1\tpilA\nWP_2.1\tpilB\nWP_3.1\n", ".txt"))
        self.assertEqual(seeds, ["WP_1.1", "WP_2.1", "WP_3.1"])
        self.assertEqual(labels, {"WP_1.1": "pilA", "WP_2.1": "pilB"})

    def test_header_line_tolerated(self):
        seeds, _ = read_seed_list(_tmp("seed_id\tlabel\nA\tx\nB\ty\n", ".txt"))
        self.assertEqual(seeds, ["A", "B"])

    def test_whitespace_separated(self):
        seeds, labels = read_seed_list(_tmp("A  alpha\nB  beta\n", ".txt"))
        self.assertEqual((seeds, labels), (["A", "B"], {"A": "alpha", "B": "beta"}))

    def test_missing_and_empty(self):
        with self.assertRaises(OrthologParseError):
            read_seed_list("/no/such/seeds.txt")
        with self.assertRaises(OrthologParseError):
            read_seed_list(_tmp("# only a comment\n", ".txt"))


class TestRegionDefinitions(unittest.TestCase):
    def test_comma_and_tab_forms(self):
        regions = read_region_definitions(_tmp("region_id\tseeds\nr1\tA,B,C\nr2\tD\tE\tF\n"))
        self.assertEqual(regions, [("r1", ["A", "B", "C"]), ("r2", ["D", "E", "F"])])


class TestReferenceRegion(unittest.TestCase):
    def setUp(self):
        self.fix = synthetic_fixture()
        self.ref = parse_gff(self.fix["reference_gff"], genome_id="ref")

    def test_supplied_order_is_respected_verbatim(self):
        region = build_reference_region("r", ["D", "C", "B", "A"], self.ref)
        self.assertEqual(region.seeds, ["D", "C", "B", "A"])  # NOT re-sorted

    def test_inferred_order_comes_from_the_reference_gff(self):
        region = build_reference_region("r", ["D", "C", "B", "A"], self.ref, infer_order=True)
        self.assertEqual(region.seeds, ["A", "B", "C", "D"])

    def test_inference_requires_every_seed(self):
        with self.assertRaises(OrthologParseError):
            build_reference_region("r", ["A", "B", "ZZ"], self.ref, infer_order=True)

    def test_coordinates_attached(self):
        region = build_reference_region("r", ["A", "B", "C", "D"], self.ref)
        self.assertEqual(region.contig, "cref")
        self.assertEqual(region.strand_of("A"), "+")


if __name__ == "__main__":
    unittest.main()
