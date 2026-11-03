import csv
import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import compare_models as cm  # noqa: E402
import gff_models as gm  # noqa: E402
import reference_truth as rt  # noqa: E402

REF = """##gff-version 3
c1\tG\tgene\t100\t1000\t.\t+\t.\tID=gA
c1\tG\tmRNA\t100\t1000\t.\t+\t.\tID=rA1;Parent=gA
c1\tG\tCDS\t100\t200\t.\t+\t0\tID=cds-PA1;Parent=rA1
c1\tG\tCDS\t300\t400\t.\t+\t0\tID=cds-PA1;Parent=rA1
c1\tG\tCDS\t600\t700\t.\t+\t0\tID=cds-PA1;Parent=rA1
c1\tG\tmRNA\t100\t1000\t.\t+\t.\tID=rA2;Parent=gA
c1\tG\tCDS\t100\t200\t.\t+\t0\tID=cds-PA2;Parent=rA2
c1\tG\tgene\t2000\t2500\t.\t-\t.\tID=gB
c1\tG\tmRNA\t2000\t2500\t.\t-\t.\tID=rB;Parent=gB
c1\tG\tCDS\t2000\t2200\t.\t-\t0\tID=cds-PB;Parent=rB
c1\tG\tCDS\t2300\t2500\t.\t-\t0\tID=cds-PB;Parent=rB
c1\tG\tgene\t4000\t4300\t.\t+\t.\tID=gC
c1\tG\tmRNA\t4000\t4300\t.\t+\t.\tID=rC;Parent=gC
c1\tG\tCDS\t4000\t4300\t.\t+\t0\tID=cds-PC;Parent=rC
"""
# a predictor: gene A exactly right; gene B with the second exon shifted and an extra intron; gene C missed; wrong-strand hit on C
PRED = """c1\tT\tmRNA\t100\t700\t1\t+\t.\tID=p1
c1\tT\tCDS\t100\t200\t1\t+\t0\tParent=p1
c1\tT\tCDS\t300\t400\t1\t+\t0\tParent=p1
c1\tT\tCDS\t600\t700\t1\t+\t0\tParent=p1
c1\tT\tmRNA\t2000\t2500\t1\t-\t.\tID=p2
c1\tT\tCDS\t2000\t2150\t1\t-\t0\tParent=p2
c1\tT\tCDS\t2200\t2250\t1\t-\t0\tParent=p2
c1\tT\tCDS\t2310\t2500\t1\t-\t0\tParent=p2
c1\tT\tmRNA\t4000\t4300\t1\t-\t.\tID=p3
c1\tT\tCDS\t4000\t4300\t1\t-\t0\tParent=p3
"""
TRUTH = [("OG1", "PA1"), ("OG2", "PB"), ("OG3", "PC"), ("OG4", "NOPE")]


def models(text):
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "x.gff"
        p.write_text(text)
        return gm.read_models(p)


class TestCompare(unittest.TestCase):
    def setUp(self):
        self.rows = {r["og"]: r for r in cm.evaluate(TRUTH, models(REF), models(PRED), "toy")}

    def test_perfect_gene(self):
        r = self.rows["OG1"]
        self.assertEqual((r["found"], r["identical"], r["exon_sensitivity"], r["exon_precision"], r["same_intron_count"]), (1, 1, 1.0, 1.0, 1))
        self.assertEqual(r["ref_introns_recovered"], 2)

    def test_partly_right_gene(self):
        r = self.rows["OG2"]
        self.assertEqual(r["found"], 1)
        self.assertEqual(r["identical"], 0)
        self.assertEqual(r["exons_exact"], 0)                 # (2000,2150) vs (2000,2200), (2310,2500) vs (2300,2500)
        self.assertEqual((r["pred_exons"], r["ref_introns"], r["pred_introns"], r["same_intron_count"]), (3, 1, 2, 0))
        self.assertGreater(r["shared_fraction"], 0.5)

    def test_wrong_strand_is_not_a_match(self):
        r = self.rows["OG3"]
        self.assertEqual((r["found"], r["pred_model"]), (0, ""))

    def test_unknown_protein_is_skipped(self):
        self.assertNotIn("OG4", self.rows)

    def test_summary(self):
        s = cm.summarise(list(self.rows.values()), "toy", models(PRED))
        self.assertEqual((s["reference_markers"], s["found"], s["predicted_models"]), (3, 2, 3))
        self.assertAlmostEqual(s["recall"], 2 / 3, places=3)
        self.assertEqual(s["identical_structure"], 0.5)
        self.assertAlmostEqual(s["intron_sensitivity"], 2 / 3, places=3)       # gene A: 2 of 2, gene B: the single intron (2201-2299) is not exact
        self.assertAlmostEqual(s["intron_precision"], 2 / 4, places=3)         # predicted introns: A 2 correct, B 2 both wrong
        self.assertEqual(s["same_intron_count"], 0.5)
        self.assertEqual(s["internal_exon_sensitivity"], 1.0)                  # A's one internal exon is exact; B has no internal exon in the reference
        self.assertAlmostEqual(s["mean_cds_overlap"], (1.0 + self.rows["OG2"]["shared_fraction"] + 0.0) / 3, places=3)

    def test_shared_bases(self):
        a = gm.Model("a", "c", "+", exons=[(1, 10), (20, 30)])
        b = gm.Model("b", "c", "+", exons=[(5, 25)])
        self.assertEqual(cm.shared_bases(a, b), 6 + 6)

    def test_cli_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "ref.gff").write_text(REF)
            (tmp / "pred.gff").write_text(PRED)
            (tmp / "truth.tsv").write_text("og\tprotein\tgene\tstatus\tscore\n" + "".join(f"{o}\t{p}\tg\tsingle\t1\n" for o, p in TRUTH) + "OG5\tPA2\tg\tmulti\t1\n")
            cm.main([str(tmp / "ref.gff"), str(tmp / "truth.tsv"), str(tmp / "pred.gff"), "--tool", "toy",
                     "--out-per-og", str(tmp / "o.tsv"), "--out-summary", str(tmp / "s.tsv")])
            summary = list(csv.DictReader(open(tmp / "s.tsv"), delimiter="\t"))[0]
            self.assertEqual((summary["found"], summary["reference_markers"]), ("2", "3"))     # the multi OG is not truth


class TestTruth(unittest.TestCase):
    GENES = {"PA1": "gA", "PA2": "gA", "PB": "gB", "PC": "gC", "PD": "gD"}

    def test_decisions(self):
        hits = [("r1|OG1", "PA1", 100, 1, 100, 200), ("r2|OG1", "PA2", 100, 1, 90, 150),        # two isoforms of one gene: single
                ("r1|OG2", "PB", 100, 1, 100, 200), ("r1|OG2", "PC", 100, 1, 100, 190),         # two genes alike: multi
                ("r1|OG3", "PB", 100, 1, 100, 200), ("r1|OG3", "PD", 100, 1, 100, 60),          # distant paralog: single
                ("r1|OG4", "PA1", 100, 1, 40, 100)]                                              # covers 40%: missing
        rows = rt.decide(hits, self.GENES, ogs=["OG1", "OG2", "OG3", "OG4", "OG5"])
        self.assertEqual({k: v["status"] for k, v in rows.items()},
                         {"OG1": "single", "OG2": "multi", "OG3": "single", "OG4": "missing", "OG5": "missing"})
        self.assertEqual((rows["OG1"]["gene"], rows["OG1"]["protein"]), ("gA", "PA1"))
        self.assertEqual(rows["OG3"]["protein"], "PB")

    def test_hsps_of_one_pair_are_combined(self):
        hits = [("r|OG1", "PA1", 100, 1, 30, 50), ("r|OG1", "PA1", 100, 25, 70, 80), ("r|OG1", "PA1", 100, 75, 100, 30)]   # union 100/100
        rows = rt.decide(hits, self.GENES, min_coverage=0.9)
        self.assertEqual(rows["OG1"]["status"], "single")
        self.assertEqual(rows["OG1"]["score"], 160)
        self.assertEqual(rt.union_length([(1, 10), (5, 12), (20, 25)]), 18)
        self.assertEqual(rt.decide(hits[:1], self.GENES, ogs=["OG1"], min_coverage=0.9)["OG1"]["status"], "missing")

    def test_file_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "ref.gff").write_text(REF)
            (tmp / "h.tsv").write_text("r|OG1\tPA1\t100\t1\t100\t200\nr|OG2\tPB\t100\t1\t100\t200\n")
            rt.main([str(tmp / "h.tsv"), str(tmp / "ref.gff"), str(tmp / "t.tsv")])
            rows = {r["og"]: r for r in csv.DictReader(open(tmp / "t.tsv"), delimiter="\t")}
            self.assertEqual((rows["OG1"]["gene"], rows["OG2"]["protein"]), ("gA", "PB"))
            # and the truth feeds the comparison
            truth = cm.read_truth(tmp / "t.tsv")
            self.assertEqual(sorted(truth), [("OG1", "PA1"), ("OG2", "PB")])


if __name__ == "__main__":
    unittest.main()
