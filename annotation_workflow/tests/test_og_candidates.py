import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import og_candidates as oc  # noqa: E402

# level2species: top-most level, organism, hops, levels
L2S = ("2759\t1_0\t1\t{2759,4751}\n2759\t2_0\t1\t{2759,4751}\n2759\t3_0\t1\t{2759,4751,4890}\n2759\t4_0\t1\t{2759,3041}\n"
       "2\t9_0\t1\t{2,9}\n")
CLADES = "#name\ttaxid\nEuk\t2759\nFungi\t4751\nGreen\t3041\n"
# OG2genes, grouped by OG: 10at2759 in all fungi single-copy + the alga; 20at2759 duplicated in fungus 1; 30at2759 only in 1 fungus
OG2GENES = ("10at2759\t1_0:a\n10at2759\t2_0:a\n10at2759\t3_0:a\n10at2759\t4_0:a\n"
            "20at2759\t1_0:a\n20at2759\t1_0:b\n20at2759\t2_0:a\n20at2759\t3_0:a\n"
            "30at2759\t1_0:a\n")


class TestCandidates(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)
        for name, text in (("og.gz", OG2GENES), ("l2s.gz", L2S)):
            with gzip.open(self.d / name, "wt") as h:
                h.write(text)
        (self.d / "clades.tsv").write_text(CLADES)

    def test_clade_membership(self):
        members, sizes = oc.organism_clades(self.d / "l2s.gz", oc.read_clades(self.d / "clades.tsv"))
        self.assertEqual(sizes, [4, 3, 1])                       # bacteria (top level 2) are ignored
        self.assertEqual(members["3_0"], (0, 1))
        self.assertEqual(members["4_0"], (0, 2))

    def test_stats_and_selection(self):
        n, _, _ = oc.write_stats(self.d / "og.gz", self.d / "l2s.gz", self.d / "clades.tsv", self.d / "s.tsv")
        self.assertEqual(n, 3)
        names, sizes, rows = oc.read_stats(self.d / "s.tsv")
        self.assertEqual(names, ["Euk", "Fungi", "Green"])
        self.assertEqual(sizes, [4, 3, 1])
        by = {r[0]: r for r in rows}
        self.assertEqual((by["10at2759"][2], by["10at2759"][3]), ([4, 3, 1], [4, 3, 1]))
        self.assertEqual((by["20at2759"][2], by["20at2759"][3]), ([3, 3, 0], [2, 2, 0]))   # duplicated in organism 1: not single
        chosen = oc.select_candidates(names, sizes, rows, min_presence=0.8, min_single=0.8, per_clade=10, min_species=2)
        self.assertEqual(chosen, {"10at2759": ["Euk", "Fungi"]})        # Green has 1 species (< min_species); 20 is only 67% single
        loose = oc.select_candidates(names, sizes, rows, min_presence=0.5, min_single=0.5, per_clade=10, min_species=2)
        self.assertIn("20at2759", loose)
        self.assertNotIn("30at2759", loose)
        top = oc.select_candidates(names, sizes, rows, 0.5, 0.5, per_clade=1, min_species=2)
        self.assertEqual(top, {"10at2759": ["Euk", "Fungi"]})            # per_clade keeps only the best

    def test_ungrouped_table_is_an_error(self):
        with gzip.open(self.d / "bad.gz", "wt") as h:
            h.write("10at2759\t1_0:a\n20at2759\t1_0:a\n10at2759\t2_0:a\n")
        members, _ = oc.organism_clades(self.d / "l2s.gz", oc.read_clades(self.d / "clades.tsv"))
        with self.assertRaisesRegex(ValueError, "grouped by OG"):
            list(oc.og_stats(self.d / "bad.gz", members, 3))

    def test_reference_sequences_spread_over_clades(self):
        members, _ = oc.organism_clades(self.d / "l2s.gz", oc.read_clades(self.d / "clades.tsv"))
        fasta = self.d / "refs.faa"
        fasta.write_text(">1_0:a|10at2759\nAAAA\n>1_0:b|10at2759\nCCCC\n>2_0:a|10at2759\nGGGG\n>4_0:a|10at2759\nTTTT\n>1_0:z|99at2759\nNNNN\n")
        got = list(oc.reference_sequences(["10at2759"], fasta, members, 3, per_clade=1, max_per_og=3))
        headers = [h for h, _ in got]
        self.assertEqual(len(got), 3)
        self.assertIn("4_0:a|10at2759", headers)                 # the alga is represented, not only the fungi
        self.assertNotIn("1_0:z|99at2759", headers)              # not a candidate
        self.assertEqual(dict(got)["4_0:a|10at2759"], "TTTT")


if __name__ == "__main__":
    unittest.main()
