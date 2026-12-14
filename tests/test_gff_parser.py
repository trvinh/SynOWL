import gzip
import os
import tempfile
import unittest

from conftest_paths import synthetic_fixture  # noqa: F401  (path setup side effect)

from synowl.gff_parser import (
    load_gff_map,
    GffParseError,
    parse_attributes,
    parse_gff,
    resolve_gff_path,
)

GFF = """##gff-version 3
c1\tx\tgene\t100\t200\t.\t+\t.\tID=gene-g1;locus_tag=LT1
c1\tx\tCDS\t100\t200\t.\t+\t0\tID=cds-P1.1;Parent=gene-g1;protein_id=P1.1;product=thing one
c1\tx\tCDS\t500\t600\t.\t-\t0\tID=cds-P2.1;Parent=gene-g2;protein_id=P2.1;product=thing two
c1\tx\tCDS\t300\t400\t.\t+\t0\tID=cds-P3.1;Parent=gene-g3;protein_id=P3.1
c2\tx\tCDS\t100\t200\t.\t+\t0\tID=cds-P4.1;Parent=gene-g4;protein_id=P4.1
"""

# one gene, two exons, shared identifier -> must merge into a single gene
SPLIT = """##gff-version 3
c1\tx\tCDS\t100\t200\t.\t+\t0\tID=cds-M1;protein_id=M1
c1\tx\tCDS\t400\t500\t.\t+\t0\tID=cds-M1;protein_id=M1
c1\tx\tCDS\t900\t950\t.\t+\t0\tID=cds-M2;protein_id=M2
"""

GENE_ONLY = """##gff-version 3
c1\tx\tgene\t100\t200\t.\t+\t.\tID=gene-a;gene_id=AA
c1\tx\tgene\t300\t400\t.\t-\t.\tID=gene-b;gene_id=BB
"""


def _tmp(text, suffix=".gff3", compress=False):
    path = tempfile.mktemp(suffix=suffix + (".gz" if compress else ""))
    if compress:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        with open(path, "w") as fh:
            fh.write(text)
    return path


class TestAttributes(unittest.TestCase):
    def test_basic(self):
        a = parse_attributes("ID=cds-x;product=a%20b;Note=n")
        self.assertEqual(a["ID"], "cds-x")
        self.assertEqual(a["product"], "a b")  # URL-decoded

    def test_gtf_style(self):
        a = parse_attributes('gene_id "ABC"; transcript_id "T1"')
        self.assertEqual(a["gene_id"], "ABC")


class TestParseGff(unittest.TestCase):
    def setUp(self):
        self.path = _tmp(GFF)

    def test_order_index_is_positional_per_contig(self):
        g = parse_gff(self.path, genome_id="t")
        ids = [x.gene_id for x in g.contigs["c1"]]
        self.assertEqual(ids, ["P1.1", "P3.1", "P2.1"])  # sorted by start, not by file order
        self.assertEqual([x.index for x in g.contigs["c1"]], [0, 1, 2])
        self.assertEqual(g.contigs["c2"][0].index, 0)  # index restarts per contig

    def test_aliases_allow_lookup_by_any_configured_attribute(self):
        g = parse_gff(self.path, genome_id="t")
        self.assertTrue(g.lookup("P1.1"))
        self.assertTrue(g.lookup("cds-P1.1"))  # raw ID= value
        self.assertTrue(g.lookup("g1"))  # Parent= with prefix stripped
        self.assertFalse(g.lookup("nope"))

    def test_primary_id_follows_attribute_priority(self):
        g = parse_gff(self.path, genome_id="t", id_attributes=("locus_tag", "protein_id", "ID"))
        # the first CDS has no locus_tag, so protein_id wins there
        self.assertEqual(g.contigs["c1"][0].gene_id, "P1.1")
        # ID=cds-P1.1 -> the NCBI prefix is stripped for display, but both the
        # bare and the prefixed form remain resolvable
        g2 = parse_gff(self.path, genome_id="t", id_attributes=("ID",))
        self.assertEqual(g2.contigs["c1"][0].gene_id, "P1.1")
        self.assertTrue(g2.lookup("cds-P1.1"))
        self.assertTrue(g2.lookup("P1.1"))

    def test_strand_and_product(self):
        g = parse_gff(self.path, genome_id="t")
        gene = g.lookup("P2.1")[0]
        self.assertEqual(gene.strand, "-")
        self.assertEqual(gene.product, "thing two")

    def test_gzip(self):
        g = parse_gff(_tmp(GFF, compress=True), genome_id="t")
        self.assertEqual(len(g.contigs["c1"]), 3)

    def test_multi_line_feature_is_merged(self):
        g = parse_gff(_tmp(SPLIT), genome_id="t")
        self.assertEqual(len(g.contigs["c1"]), 2)
        m1 = g.lookup("M1")[0]
        self.assertEqual((m1.start, m1.end), (100, 500))

    def test_fallback_feature_type(self):
        g = parse_gff(_tmp(GENE_ONLY), genome_id="t", feature_types=("CDS",))
        self.assertEqual([x.gene_id for x in g.contigs["c1"]], ["a", "b"])  # ID=gene-a -> a

    def test_missing_file(self):
        with self.assertRaises(GffParseError):
            parse_gff("/no/such/file.gff", genome_id="t")

    def test_no_usable_features(self):
        with self.assertRaises(GffParseError):
            parse_gff(_tmp("##gff-version 3\n"), genome_id="t")


class TestResolvePath(unittest.TestCase):
    def test_version_agnostic_lookup(self):
        d = tempfile.mkdtemp()
        open(os.path.join(d, "GCF_000005845.2.gff"), "w").close()
        hit = resolve_gff_path(d, "{assembly}.gff", assembly_id="GCF_000005845.1")
        self.assertTrue(hit.endswith("GCF_000005845.2.gff"))


if __name__ == "__main__":
    unittest.main()


class TestMapPathsAreRelativeToTheMap(unittest.TestCase):
    """A map should be readable from anywhere, not only from where it was written."""

    def test_a_relative_entry_resolves_beside_the_map(self):
        d = tempfile.mkdtemp()
        os.makedirs(os.path.join(d, "gff"))
        target = os.path.join(d, "gff", "ASM01.gff3")
        open(target, "w").close()
        map_path = os.path.join(d, "taxa_gff.tsv")
        with open(map_path, "w") as fh:
            fh.write("taxon_id\tgff_file\tassembly_id\ntax1\tgff/ASM01.gff3\tASM01\n")

        cwd = os.getcwd()
        os.chdir(tempfile.mkdtemp())          # somewhere the path cannot resolve
        try:
            rows = load_gff_map(map_path)
        finally:
            os.chdir(cwd)
        self.assertEqual(os.path.realpath(rows[0][1]), os.path.realpath(target))

    def test_a_cwd_relative_map_still_works(self):
        """The old behaviour is a fallback, not a casualty."""
        d = tempfile.mkdtemp()
        here = tempfile.mkdtemp()
        open(os.path.join(here, "only_here.gff3"), "w").close()
        map_path = os.path.join(d, "m.tsv")
        with open(map_path, "w") as fh:
            fh.write("tax1\tonly_here.gff3\tASM01\n")

        cwd = os.getcwd()
        os.chdir(here)
        try:
            rows = load_gff_map(map_path)
        finally:
            os.chdir(cwd)
        self.assertEqual(rows[0][1], "only_here.gff3")   # left for the caller to resolve

    def test_an_absolute_entry_is_untouched(self):
        d = tempfile.mkdtemp()
        map_path = os.path.join(d, "m.tsv")
        with open(map_path, "w") as fh:
            fh.write("tax1\t/absolute/path.gff3\tASM01\n")
        self.assertEqual(load_gff_map(map_path)[0][1], "/absolute/path.gff3")
