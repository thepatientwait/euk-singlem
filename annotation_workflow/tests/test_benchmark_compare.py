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
import rnaseq_truth as rna  # noqa: E402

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
            tiers = {"OG1": "strong", "OG2": "weak", "OG3": "strong", "OG4": "strong"}
            (tmp / "truth.tsv").write_text("og\tprotein\tgene\tstatus\tscore\ttier\n" + "".join(f"{o}\t{p}\tg\tsingle\t1\t{tiers[o]}\n" for o, p in TRUTH)
                                           + "OG5\tPA2\tg\tmulti\t1\tstrong\n")
            args = [str(tmp / "ref.gff"), str(tmp / "truth.tsv"), str(tmp / "pred.gff"), "--tool", "toy",
                    "--out-per-og", str(tmp / "o.tsv"), "--out-summary", str(tmp / "s.tsv")]
            cm.main(args + ["--truth-tier", "any", "--out-per-model", str(tmp / "m.tsv")])
            summary = list(csv.DictReader(open(tmp / "s.tsv"), delimiter="\t"))[0]
            self.assertEqual((summary["found"], summary["reference_markers"]), ("2", "3"))     # the multi OG is not truth
            self.assertEqual((summary["truth_ogs_single"], summary["truth_ogs_used"]), ("4", "4"))
            self.assertEqual(len(list(csv.DictReader(open(tmp / "m.tsv"), delimiter="\t"))), 3)
            cm.main(args)                                                                       # default: strong tier only
            summary = list(csv.DictReader(open(tmp / "s.tsv"), delimiter="\t"))[0]
            self.assertEqual((summary["found"], summary["reference_markers"], summary["truth_ogs_used"]), ("1", "2", "3"))     # OG2 is weak

    def test_strong_tier_needs_the_column(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "t.tsv"
            path.write_text("og\tprotein\tgene\tstatus\tscore\nOG1\tPA1\tg\tsingle\t1\n")
            self.assertEqual(cm.read_truth(path, "any"), [("OG1", "PA1")])
            with self.assertRaises(ValueError):
                cm.read_truth(path, "strong")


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


# a homology-based tool that names the reference protein it placed (miniprot Target / MetaEuk Target_ID)
LABELLED = """c1\tT\tmRNA\t100\t700\t1\t+\t.\tID=p1;Target=x|OG1 1 100
c1\tT\tCDS\t100\t200\t1\t+\t0\tParent=p1
c1\tT\tCDS\t300\t400\t1\t+\t0\tParent=p1
c1\tT\tCDS\t600\t700\t1\t+\t0\tParent=p1
c1\tT\tmRNA\t2000\t2500\t1\t-\t.\tID=p2;Target=OG2_7 1 100
c1\tT\tCDS\t2000\t2150\t1\t-\t0\tParent=p2
c1\tT\tCDS\t2310\t2500\t1\t-\t0\tParent=p2
c1\tT\tmRNA\t4000\t4300\t1\t-\t.\tID=p3;Target=x|OG3 1 100
c1\tT\tCDS\t4000\t4300\t1\t-\t0\tParent=p3
c1\tT\tmRNA\t9000\t9300\t1\t+\t.\tID=p4;Target=y|OG1 1 100
c1\tT\tCDS\t9000\t9300\t1\t+\t0\tParent=p4
c1\tT\tmRNA\t100\t200\t1\t+\t.\tID=p5;Target=z|OG9 1 100
c1\tT\tCDS\t100\t200\t1\t+\t0\tParent=p5
c1\tT\tmRNA\t300\t400\t1\t+\t.\tID=p6;Target=w|OG2 1 100
c1\tT\tCDS\t300\t400\t1\t+\t0\tParent=p6
"""


class TestGenePrecision(unittest.TestCase):
    def test_labels(self):
        m = models(LABELLED)
        self.assertEqual([m[k].og for k in ("p1", "p2", "p3")], ["OG1", "OG2", "OG3"])      # "<gene>|<og>" and "<og>_<suffix>"
        self.assertEqual(models(PRED)["p1"].og, "")

    def test_classes(self):
        rows, prec = cm.classify_models(TRUTH, models(REF), models(LABELLED), "toy")
        kind = {r["model"]: r["class"] for r in rows}
        self.assertEqual(kind, {"p1": "correct", "p2": "correct", "p3": "no_reference_gene",       # p3: wrong strand
                                "p4": "no_reference_gene", "p5": "unjudged", "p6": "wrong_gene"})   # p6: OG2's gene is B, it sits at A
        self.assertEqual((prec["labelled_models"], prec["gene_judged"], prec["gene_correct"]), (6, 5, 2))
        self.assertEqual((prec["pred_wrong_gene"], prec["pred_no_reference_gene"], prec["pred_unjudged"]), (1, 2, 1))
        self.assertAlmostEqual(prec["locus_precision"], 4 / 6, places=3)
        # judged = every model of an OG in the truth (p1, p2, p3, p4, p6); p5 (OG9) is not
        self.assertAlmostEqual(prec["gene_precision"], 2 / 5, places=3)

    def test_truth_decides_what_is_correct(self):
        rows, prec = cm.classify_models([("OG1", "PA1")], models(REF), models(LABELLED), "toy")     # OG2 not in the truth any more
        kind = {r["model"]: r["class"] for r in rows}
        self.assertEqual((kind["p2"], kind["p6"]), ("unjudged", "unjudged"))
        self.assertEqual((prec["gene_judged"], prec["gene_correct"], prec["gene_precision"]), (2, 1, 0.5))    # OG1: p1 correct, p4 a second copy at no gene

    def test_unlabelled_tool_has_locus_precision_only(self):
        rows, prec = cm.classify_models(TRUTH, models(REF), models(PRED), "aug")
        self.assertEqual((prec["labelled_models"], prec["gene_judged"], prec["gene_precision"]), (0, 0, None))
        self.assertAlmostEqual(prec["locus_precision"], 2 / 3, places=3)             # genome-wide: p3 is on the wrong strand
        self.assertEqual({r["class"] for r in rows}, {"at_gene", "no_reference_gene"})

    def test_isoforms_count_once(self):
        text = LABELLED + "c1\tT\tmRNA\t100\t200\t1\t+\t.\tID=p1b;Parent=gx;Target=x|OG1 1 100\nc1\tT\tCDS\t100\t200\t1\t+\t0\tParent=p1b\n"
        rows, _ = cm.classify_models(TRUTH, models(REF), models(text), "toy")
        self.assertEqual(len(rows), 6 + 1)                                           # a separate gene (different Parent) is a separate model


class TestRnaTruth(unittest.TestCase):
    JUNCTIONS = [{"contig": "c1", "start": 201, "end": 299, "strand": "+"}, {"contig": "c1", "start": 401, "end": 599, "strand": "+"},
                 {"contig": "c1", "start": 2201, "end": 2299, "strand": "-"}]

    def rows(self):
        index = rna.JunctionIndex(self.JUNCTIONS)
        return {r["og"]: r for r in cm.evaluate(TRUTH, models(REF), models(PRED), "toy", junctions=index)}

    def test_per_og_columns(self):
        r = self.rows()
        self.assertEqual((r["OG1"]["expressed"], r["OG1"]["pred_introns_rna"], r["OG1"]["rna_junctions_missed"], r["OG1"]["ref_introns_rna"]), (1, 2, 0, 2))
        self.assertEqual((r["OG2"]["pred_introns_rna"], r["OG2"]["rna_junctions_missed"], r["OG2"]["ref_introns_rna"]), (0, 1, 1))     # the tool's introns have no RNA, the junction is missed
        self.assertEqual(r["OG3"]["expressed"], 0)                                                                                  # gene C has no junction inside: no evidence either way
        self.assertNotIn("pred_introns_rna", r["OG3"])                                                                              # not found: no predicted model

    def test_summary(self):
        s = cm.summarise(list(self.rows().values()), "toy", models(PRED))
        self.assertEqual(s["rna_expressed_loci"], 2)
        self.assertAlmostEqual(s["rna_intron_precision"], 2 / 4, places=3)                    # OG1 2 of 2, OG2 0 of 2
        self.assertAlmostEqual(s["rna_junction_sensitivity"], 2 / 3, places=3)
        self.assertEqual((s["ref_rna_intron_precision"], s["ref_rna_junction_sensitivity"]), (1.0, 1.0))      # the published models fit the RNA-seq

    def test_genome_wide_columns_in_the_cli_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "ref.gff").write_text(REF); (tmp / "pred.gff").write_text(PRED)
            (tmp / "truth.tsv").write_text("og\tprotein\tgene\tstatus\tscore\ttier\n" + "".join(f"{o}\t{p}\tg\tsingle\t1\tstrong\n" for o, p in TRUTH))
            rna.write_tsv([{**j, "reads": 5, "runs": 2} for j in self.JUNCTIONS], tmp / "j.tsv", rna.JUNCTION_COLUMNS)
            cm.main([str(tmp / "ref.gff"), str(tmp / "truth.tsv"), str(tmp / "pred.gff"), "--tool", "toy", "--out-per-og", str(tmp / "o.tsv"),
                     "--out-summary", str(tmp / "s.tsv"), "--junctions", str(tmp / "j.tsv")])
            with open(tmp / "s.tsv") as handle:
                s = list(csv.DictReader(handle, delimiter="\t"))[0]
            # PRED: gene A exact (2 introns, both in the truth), gene B with 2 wrong introns, gene C one exon: 4 introns, 2 confirmed
            self.assertEqual((s["gw_pred_introns"], s["gw_intron_precision"], s["gw_truth_junctions"], s["gw_junction_recall"]), ("4", "0.5", "3", "0.6667"))
            self.assertEqual((s["gw_truth_in_loci"], s["gw_junction_recall_in_loci"]), ("3", "0.6667"))
            # the published annotation has all three truth junctions as introns of its genes
            self.assertEqual((s["ref_gw_pred_introns"], s["ref_gw_intron_precision"], s["ref_gw_junction_recall"]), ("3", "1.0", "1.0"))
            self.assertEqual(s["gw_junction_recall_in_loci_3_9"], "0.6667")                 # all three junctions have 5 reads

    def test_contig_check_goes_into_the_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "ref.gff").write_text(REF); (tmp / "pred.gff").write_text(PRED)
            (tmp / "truth.tsv").write_text("og\tprotein\tgene\tstatus\tscore\ttier\n" + "".join(f"{o}\t{p}\tg\tsingle\t1\tstrong\n" for o, p in TRUTH))
            (tmp / "c.tsv").write_text("gff_contigs\tgenome_contigs\tshared\tshare\n10\t10\t2\t0.2\n")
            cm.main([str(tmp / "ref.gff"), str(tmp / "truth.tsv"), str(tmp / "pred.gff"), "--tool", "toy", "--out-per-og", str(tmp / "o.tsv"),
                     "--out-summary", str(tmp / "s.tsv"), "--contig-check", str(tmp / "c.tsv")])
            with open(tmp / "s.tsv") as handle:
                self.assertEqual(list(csv.DictReader(handle, delimiter="\t"))[0]["reference_contig_share"], "0.2")

    def test_without_junctions_there_are_no_rna_columns(self):
        rows = cm.evaluate(TRUTH, models(REF), models(PRED), "toy")
        self.assertNotIn("rna_intron_precision", cm.summarise(rows, "toy", models(PRED)))

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "ref.gff").write_text(REF); (tmp / "pred.gff").write_text(PRED)
            (tmp / "truth.tsv").write_text("og\tprotein\tgene\tstatus\tscore\ttier\n" + "".join(f"{o}\t{p}\tg\tsingle\t1\tstrong\n" for o, p in TRUTH))
            rna.write_tsv([{**j, "reads": 5, "runs": 2} for j in self.JUNCTIONS], tmp / "j.tsv", rna.JUNCTION_COLUMNS)
            cm.main([str(tmp / "ref.gff"), str(tmp / "truth.tsv"), str(tmp / "pred.gff"), "--tool", "toy", "--out-per-og", str(tmp / "o.tsv"),
                     "--out-summary", str(tmp / "s.tsv"), "--junctions", str(tmp / "j.tsv")])
            with open(tmp / "s.tsv") as handle:
                summary = list(csv.DictReader(handle, delimiter="\t"))[0]
            self.assertEqual(summary["rna_expressed_loci"], "2")


class TestCollectPrecision(unittest.TestCase):
    def test_per_model_and_strong_counts(self):
        import collect_benchmark as cb
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            folder = tmp / "results" / "G1"
            folder.mkdir(parents=True)
            (folder / "truth.tsv").write_text("og\tprotein\tgene\tstatus\tscore\ttier\nOG1\tPA1\tg\tsingle\t1\tstrong\nOG2\tPB\tg\tsingle\t1\tweak\nOG3\t\t\tmissing\t0\t\n")
            rows, prec = cm.classify_models(TRUTH, models(REF), models(LABELLED), "toy")
            cm.write_tsv(rows, folder / "toy.per_model.tsv", cm.PER_MODEL_COLUMNS)
            summary = cm.summarise([], "toy", None, prec, {"truth_tier": "strong", "truth_ogs_single": 2, "truth_ogs_used": 1})
            cm.write_tsv([summary], folder / "toy.summary.tsv", list(summary))
            genomes = [{"genome_acc": "G1", "refset": "fungi", "name": "x", "genome_mb": "10"}]
            collected, _, _ = cb.collect(genomes, tmp / "results")
            self.assertEqual((collected[0]["truth_single"], collected[0]["truth_single_strong"], collected[0]["gene_judged"]), (2, 1, "5"))
            models_table = cb.collect_models(genomes, tmp / "results")
            self.assertEqual((len(models_table), models_table[0]["genome_acc"]), (6, "G1"))


class TestTruthTiers(unittest.TestCase):
    GENES = {"PA": "gA", "PB": "gB", "PC": "gC"}

    def hits(self, **over):
        base = dict(q="r1|OG1", s="PA", qlen=100, qs=1, qe=100, bits=300, slen=110, ss=1, se=100)
        base.update(over)
        return (base["q"], base["s"], base["qlen"], base["qs"], base["qe"], base["bits"], base["slen"], base["ss"], base["se"])

    def tier(self, hits, og="OG1", **kw):
        row = rt.decide(hits, self.GENES, **kw)[og]
        return row["tier"], row["weak_reason"]

    def test_strong(self):
        self.assertEqual(self.tier([self.hits()]), ("strong", ""))

    def test_each_criterion(self):
        self.assertEqual(self.tier([self.hits(qe=70)]), ("weak", "qcov"))                 # 70% of the reference protein
        self.assertEqual(self.tier([self.hits(slen=400)]), ("weak", "scov"))              # a domain of a much longer published protein
        self.assertEqual(self.tier([self.hits(bits=85)]), ("weak", "score"))              # the bitscore-85 look-alike
        self.assertEqual(self.tier([self.hits(), self.hits(q="r2|OG2", bits=290)], og="OG1"), ("weak", "rbh"))   # another OG's gene is as good
        self.assertEqual(self.tier([self.hits(qe=70, bits=85)]), ("weak", "qcov,score"))

    def test_subject_columns_are_optional(self):
        self.assertEqual(self.tier([("r1|OG1", "PA", 100, 1, 100, 300)]), ("strong", ""))

    def test_reciprocal_best_hit(self):
        # PA also hits another OG's gene, clearly worse: still reciprocal
        self.assertEqual(self.tier([self.hits(), self.hits(q="r2|OG2", bits=150)]), ("strong", ""))
        # the other OG's gene wins: not reciprocal for OG1 (and OG2 is strong, it is the best hit)
        both = [self.hits(bits=150), self.hits(q="r2|OG2", bits=300)]
        self.assertEqual(self.tier(both, og="OG1"), ("weak", "rbh"))
        self.assertEqual(self.tier(both, og="OG2"), ("strong", ""))

    def test_nested_ogs_share_a_gene(self):
        # the same reference gene is a member of two OGs (OrthoDB levels): neither is penalised by the other
        hits = [self.hits(q="r1|OG1"), self.hits(q="r1|OG1b")]
        rows = rt.decide(hits, self.GENES)
        self.assertEqual((rows["OG1"]["tier"], rows["OG1b"]["tier"]), ("strong", "strong"))

    def test_multi_is_independent_of_tier(self):
        hits = [self.hits(), self.hits(s="PB", bits=290)]
        row = rt.decide(hits, self.GENES)["OG1"]
        self.assertEqual(row["status"], "multi")


if __name__ == "__main__":
    unittest.main()
