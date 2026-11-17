import csv
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import gff_models as gm  # noqa: E402
import rnaseq_truth as rt  # noqa: E402


def ena(run, study, sample, gbp, platform="ILLUMINA", layout="PAIRED"):
    return {"run_accession": run, "study_accession": study, "sample_accession": sample, "instrument_platform": platform, "library_layout": layout,
            "library_source": "TRANSCRIPTOMIC", "base_count": str(int(gbp * 1e9)), "fastq_ftp": f"ftp.x/{run}_1.fastq.gz;ftp.x/{run}_2.fastq.gz",
            "fastq_md5": "a;b", "fastq_bytes": "1;2"}


def sam(name, flag, contig, pos, mapq, cigar, *tags):
    return "\t".join([name, str(flag), contig, str(pos), str(mapq), cigar, "*", "0", "0", "A" * 10, "I" * 10, *tags])


class TestCigar(unittest.TestCase):
    def test_single_intron(self):
        self.assertEqual(rt.junctions_from_cigar(100, "30M500N40M"), [(130, 629)])

    def test_overhang_on_both_sides(self):
        self.assertEqual(rt.junctions_from_cigar(100, "5M500N40M", 8), [])
        self.assertEqual(rt.junctions_from_cigar(100, "40M500N5M", 8), [])
        self.assertEqual(rt.junctions_from_cigar(100, "5M500N40M", 5), [(105, 604)])

    def test_two_introns_share_the_middle_block(self):
        self.assertEqual(rt.junctions_from_cigar(1, "20M100N20M200N20M", 8), [(21, 120), (141, 340)])
        self.assertEqual(rt.junctions_from_cigar(1, "20M100N5M200N20M", 8), [])            # the 5-base middle block is too short for both
        self.assertEqual(rt.junctions_from_cigar(1, "20M100N5M200N20M", 5), [(21, 120), (126, 325)])

    def test_deletions_move_the_reference_but_inserts_do_not(self):
        self.assertEqual(rt.junctions_from_cigar(1, "10M5D10M100N20M", 8), [(26, 125)])
        self.assertEqual(rt.junctions_from_cigar(1, "10M5I10M100N20M", 8), [(21, 120)])
        self.assertEqual(rt.junctions_from_cigar(1, "50M"), [])


class TestSam(unittest.TestCase):
    LINES = [
        "@HD\tVN:1.6",
        sam("r1", 0, "c1", 100, 60, "30M500N40M", "NH:i:1", "XS:A:+"),
        sam("r2", 16, "c1", 100, 60, "30M500N40M", "NH:i:1", "XS:A:+"),
        sam("r3", 0, "c1", 100, 1, "30M500N40M", "NH:i:3", "XS:A:+"),           # multi-mapped
        sam("r4", 256, "c1", 100, 60, "30M500N40M", "NH:i:1"),                    # secondary
        sam("r5", 4, "*", 0, 0, "*"),                                             # unmapped
        sam("r6", 0, "c1", 100, 60, "30M10N40M", "NH:i:1"),                       # intron shorter than min_intron
        sam("r7", 0, "c2", 50, 60, "25M300N25M"),                                 # no NH: MAPQ decides, no XS: unstranded
        sam("r8", 0, "c2", 50, 0, "25M300N25M"),                                  # MAPQ 0, no NH: dropped
        sam("r9", 0, "c1", 100, 60, "50M"),                                       # no intron
    ]

    def test_counts(self):
        c = rt.junctions_from_sam(self.LINES)
        self.assertEqual(dict(c), {("c1", 130, 629, "+"): 2, ("c2", 75, 374, "."): 1})

    def test_max_intron(self):
        c = rt.junctions_from_sam(self.LINES, max_intron=400)
        self.assertEqual(list(c), [("c2", 75, 374, ".")])

    def test_star(self):
        rows = ["c1\t130\t629\t1\t1\t1\t7\t2\t30", "c1\t700\t900\t0\t0\t0\t3\t0\t20", "c1\t10\t90\t2\t2\t0\t0\t4\t10"]
        self.assertEqual(dict(rt.read_star_sj(rows)), {("c1", 130, 629, "+"): 7, ("c1", 700, 900, "."): 3, ("c1", 10, 90, "-"): 0})


class TestMerge(unittest.TestCase):
    def test_sums_reads_and_counts_runs(self):
        a = rt.junction_rows({("c1", 10, 100, "+"): 3, ("c1", 200, 300, "+"): 1})
        b = rt.junction_rows({("c1", 10, 100, "+"): 4, ("c2", 5, 50, "-"): 2})
        m = {(r["contig"], r["start"], r["end"], r["strand"]): (r["reads"], r["runs"]) for r in rt.merge_junctions([a, b])}
        self.assertEqual(m, {("c1", 10, 100, "+"): (7, 2), ("c1", 200, 300, "+"): (1, 1), ("c2", 5, 50, "-"): (2, 1)})

    def test_unstranded_joins_the_stranded_junction(self):
        a = rt.junction_rows({("c1", 10, 100, "+"): 3})
        b = rt.junction_rows({("c1", 10, 100, "."): 5})
        m = rt.merge_junctions([a, b])
        self.assertEqual(len(m), 1)
        self.assertEqual((m[0]["strand"], m[0]["reads"]), ("+", 8))


class TestPlan(unittest.TestCase):
    RUNS = ([ena(f"R{i}", "S1", f"M{i}", 2.0) for i in range(4)] + [ena(f"T{i}", "S2", f"N{i}", 3.0) for i in range(3)]
            + [ena("U1", "S3", "O1", 1.0), ena("TINY", "S4", "P1", 0.1), ena("LONG", "S5", "Q1", 5.0, platform="OXFORD_NANOPORE")])

    def plan(self, **kw):
        return rt.split_runs(rt.usable_runs(self.RUNS), **kw)

    def test_filters(self):
        ids = {r["run"] for r in rt.usable_runs(self.RUNS)}
        self.assertNotIn("TINY", ids)                                                 # < 0.5 Gbp
        self.assertNotIn("LONG", ids)                                                 # not short reads
        self.assertEqual(len(ids), 8)

    def test_studies_never_cross_the_split(self):
        rows = self.plan()
        self.assertEqual({r["unit"] for r in rows}, {"study"})
        side = {}
        for r in rows:
            side.setdefault(r["study"], set()).add(r["set"].replace("unused", "x"))
        studies_in_both = [s for s, v in {k: {x for x in v if x != "x"} for k, v in side.items()}.items() if len(v) > 1]
        self.assertEqual(studies_in_both, [])
        self.assertTrue({"evidence", "judge"} <= {r["set"] for r in rows})

    def test_both_sets_get_depth(self):
        rows = self.plan()
        gb = Counter()
        for r in rows:
            gb[r["set"]] += r["gbp"]
        self.assertGreater(min(gb["evidence"], gb["judge"]), 0.4 * max(gb["evidence"], gb["judge"]))

    def test_caps(self):
        rows = self.plan(max_runs_set=2, max_gbp_set=100)
        self.assertLessEqual(Counter(r["set"] for r in rows)["evidence"], 2)
        self.assertLessEqual(Counter(r["set"] for r in rows)["judge"], 2)
        rows = self.plan(max_runs_set=10, max_gbp_set=4.0)
        for name in ("evidence", "judge"):
            self.assertLessEqual(sum(r["gbp"] for r in rows if r["set"] == name), 4.0 + 1e-9)

    def test_one_run_per_sample_before_a_second_one(self):
        members = [ena("A1", "S1", "M1", 1.0), ena("A2", "S1", "M1", 1.2), ena("B1", "S1", "M2", 1.5), ena("C1", "S1", "M3", 3.0)]
        runs = rt.usable_runs(members)
        kept = rt.cap_set(runs, max_gbp=100, max_runs=3)
        self.assertEqual(sorted(r["sample"] for r in kept), ["M1", "M2", "M3"])        # three samples, not two runs of M1

    def test_even_share_of_the_budget(self):
        runs = rt.usable_runs([ena("BIG", "S1", "M1", 22.0), ena("MID", "S1", "M2", 4.0), ena("MID2", "S1", "M3", 3.0), ena("SMALL", "S1", "M4", 0.6)])
        kept = rt.cap_set(runs, max_gbp=12, max_runs=4)               # share 3 Gbp: the 22 Gbp run would use the whole budget
        self.assertEqual([r["run"] for r in kept], ["MID2", "MID", "SMALL"])
        self.assertEqual([r["run"] for r in rt.cap_set(runs[:1], max_gbp=1, max_runs=3)], ["BIG"])                # the first run is always kept

    def test_samples_when_there_is_one_study(self):
        runs = [ena(f"R{i}", "S1", f"M{i}", 1.0) for i in range(4)]
        rows = rt.split_runs(rt.usable_runs(runs))
        self.assertEqual({r["unit"] for r in rows}, {"sample"})
        self.assertEqual(Counter(r["set"] for r in rows), {"evidence": 2, "judge": 2})

    def test_runs_when_there_is_one_study_and_sample(self):
        runs = [ena(f"R{i}", "S1", "M1", 1.0) for i in range(3)]
        rows = rt.split_runs(rt.usable_runs(runs))
        self.assertEqual({r["unit"] for r in rows}, {"run"})

    def test_one_run_cannot_be_split(self):
        rows = rt.split_runs(rt.usable_runs([ena("R1", "S1", "M1", 2.0)]))
        self.assertEqual([(r["set"], r["unit"]) for r in rows], [("unused", "none")])
        self.assertEqual(rt.split_runs([]), [])

    def test_deterministic_and_seeded(self):
        a = [(r["run"], r["set"]) for r in self.plan(seed=1)]
        self.assertEqual(a, [(r["run"], r["set"]) for r in self.plan(seed=1)])
        self.assertNotEqual(a, [(r["run"], r["set"]) for r in self.plan(seed=2)])

    def test_cli_with_a_run_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            keys = list(self.RUNS[0])
            with open(tmp / "ena.tsv", "w", newline="") as h:
                w = csv.DictWriter(h, fieldnames=keys, delimiter="\t")
                w.writeheader()
                w.writerows(self.RUNS)
            rt.main(["plan", "--runs-tsv", str(tmp / "ena.tsv"), "--out", str(tmp / "runs.tsv")])
            rows = rt.read_tsv(tmp / "runs.tsv")
            self.assertEqual(list(rows[0]), rt.RUN_COLUMNS)
            self.assertEqual(rows[0]["fastq_urls"].count(";"), 1)


class TestFastqFiles(unittest.TestCase):
    def test_paired(self):
        row = {"fastq_urls": "ftp.sra.ebi.ac.uk/v/R1/R1_1.fastq.gz;ftp.sra.ebi.ac.uk/v/R1/R1_2.fastq.gz", "fastq_md5": "aa;bb"}
        self.assertEqual(rt.fastq_files(row), [("1", "https://ftp.sra.ebi.ac.uk/v/R1/R1_1.fastq.gz", "aa"), ("2", "https://ftp.sra.ebi.ac.uk/v/R1/R1_2.fastq.gz", "bb")])

    def test_paired_with_an_orphan_file_ignores_it(self):
        row = {"fastq_urls": "h/R1.fastq.gz;h/R1_1.fastq.gz;h/R1_2.fastq.gz", "fastq_md5": "x;aa;bb"}
        self.assertEqual([k for k, _, _ in rt.fastq_files(row)], ["1", "2"])

    def test_single(self):
        self.assertEqual(rt.fastq_files({"fastq_urls": "h/D1.fastq.gz", "fastq_md5": "cc"}), [("U", "https://h/D1.fastq.gz", "cc")])

    def test_a_lone_mate_is_used_as_single(self):
        self.assertEqual(rt.fastq_files({"fastq_urls": "h/R_1.fastq.gz", "fastq_md5": ""}), [("U", "https://h/R_1.fastq.gz", "")])

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "runs.tsv"
            rt.write_tsv([{"run": "R1", "fastq_urls": "h/R1_1.fastq.gz;h/R1_2.fastq.gz", "fastq_md5": "a;b"}], path, ["run", "fastq_urls", "fastq_md5"])
            import io
            from contextlib import redirect_stdout
            out = io.StringIO()
            with redirect_stdout(out):
                rt.main(["urls", str(path), "R1"])
            self.assertEqual(out.getvalue().splitlines(), ["1\thttps://h/R1_1.fastq.gz\ta", "2\thttps://h/R1_2.fastq.gz\tb"])


class TestTruth(unittest.TestCase):
    # plus-strand intron 10..25 = GT ... AG; intron 36..52 reads CT ... AC on the plus strand, i.e. GT ... AG on the minus strand
    GENOME = {"c1": "A" * 9 + "GT" + "C" * 12 + "AG" + "A" * 10 + "CT" + "C" * 13 + "AC" + "A" * 5}

    def test_motif_on_both_strands(self):
        g = self.GENOME
        self.assertEqual(rt.motif(g, "c1", 10, 25, "+"), "GT-AG")
        self.assertEqual(rt.motif(g, "c1", 36, 52, "-"), "GT-AG")
        self.assertEqual(rt.motif(g, "c1", 36, 52, "+"), "CT-AC")
        self.assertEqual(rt.motif(g, "c1", 10, 25, "-"), "CT-AC")
        self.assertEqual(rt.motif(g, "nope", 1, 10, "+"), "")
        self.assertEqual(rt.motif(g, "c1", 10, 5000, "+"), "")

    def test_thresholds_and_canonical(self):
        g = self.GENOME
        rows = [{"contig": "c1", "start": 10, "end": 25, "strand": ".", "reads": 5, "runs": 2},       # GT-AG, unstranded: gets a strand
                {"contig": "c1", "start": 10, "end": 26, "strand": "+", "reads": 9, "runs": 2},       # GT-?? not canonical
                {"contig": "c1", "start": 12, "end": 30, "strand": "+", "reads": 1, "runs": 1}]       # too few reads
        out = rt.truth_junctions(rows, min_reads=3, min_runs=1, genome=g)
        self.assertEqual([(r["start"], r["end"], r["strand"], r["canonical"]) for r in out], [(10, 25, "+", "yes"), (10, 26, "+", "no")])
        out = rt.truth_junctions(rows, min_reads=3, genome=g, canonical_only=True)
        self.assertEqual([(r["start"], r["end"]) for r in out], [(10, 25)])
        self.assertEqual(len(rt.truth_junctions(rows, min_reads=3, min_runs=3)), 0)
        self.assertEqual(len(rt.truth_junctions(rows, min_reads=1)), 3)                                  # no genome: no motif filter

    def test_fasta_and_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "g.fa").write_text(">c1 description\n" + self.GENOME["c1"][:20] + "\n" + self.GENOME["c1"][20:] + "\n")
            self.assertEqual(rt.read_fasta(tmp / "g.fa"), self.GENOME)
            (tmp / "a.sam").write_text("\n".join([sam("r1", 0, "c1", 1, 60, "9M16N10M", "NH:i:1")] * 4) + "\n")
            rt.main(["sam", str(tmp / "a.sam"), str(tmp / "a.tsv"), "--min-intron", "10", "--min-overhang", "5"])
            rt.main(["merge", str(tmp / "a.tsv"), str(tmp / "a.tsv"), "--out", str(tmp / "m.tsv")])
            rt.main(["truth", str(tmp / "m.tsv"), str(tmp / "t.tsv"), "--genome", str(tmp / "g.fa"), "--min-reads", "5", "--min-runs", "2"])
            rows = rt.read_tsv(tmp / "t.tsv")
            self.assertEqual([(r["start"], r["end"], r["strand"], r["reads"], r["runs"], r["motif"]) for r in rows], [("10", "25", "+", "8", "2", "GT-AG")])


class TestModelSupport(unittest.TestCase):
    def test_support_and_missed_junctions(self):
        index = rt.JunctionIndex([{"contig": "c1", "start": 130, "end": 629, "strand": "+"}, {"contig": "c1", "start": 700, "end": 800, "strand": "+"},
                                  {"contig": "c1", "start": 5000, "end": 5100, "strand": "+"}, {"contig": "c1", "start": 300, "end": 399, "strand": "-"}])
        # gene with introns 130-629 and 700-800 (both in the truth) and 1000-1100 (not)
        model = gm.Model("m1", "c1", "+", exons=[(100, 129), (630, 699), (801, 999), (1101, 1200)])
        self.assertEqual(model.introns(), [(130, 629), (700, 800), (1000, 1100)])
        n, supported, missed = rt.model_junction_support(model, index)
        self.assertEqual((n, supported, missed), (3, 2, 0))                                              # 1000-1100 has no RNA support
        model2 = gm.Model("m2", "c1", "+", exons=[(100, 129), (630, 1200)])
        self.assertEqual(rt.model_junction_support(model2, index), (1, 1, 1))                            # misses 700-800; the minus-strand junction is ignored
        self.assertTrue(index.supports("c1", 130, 629, "."))
        self.assertFalse(index.supports("c1", 130, 629, "-"))
        self.assertFalse(index.supports("c1", 131, 629, "+"))


def jrows(*items):
    return [{"contig": c, "start": s, "end": e, "strand": st, "reads": n, "runs": 1} for c, s, e, st, n in items]


MODELS = """c1\tT\tmRNA\t100\t700\t1\t+\t.\tID=p1
c1\tT\tCDS\t100\t200\t1\t+\t0\tParent=p1
c1\tT\tCDS\t300\t400\t1\t+\t0\tParent=p1
c1\tT\tCDS\t600\t700\t1\t+\t0\tParent=p1
c1\tT\tmRNA\t2000\t2500\t1\t-\t.\tID=p2
c1\tT\tCDS\t2000\t2150\t1\t-\t0\tParent=p2
c1\tT\tCDS\t2200\t2250\t1\t-\t0\tParent=p2
c1\tT\tCDS\t2310\t2500\t1\t-\t0\tParent=p2
c1\tT\tmRNA\t4000\t4300\t1\t+\t.\tID=p3
c1\tT\tCDS\t4000\t4300\t1\t+\t0\tParent=p3
"""


def load_models(text):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "m.gff"
        path.write_text(text)
        return gm.read_models(path)


class TestGenomeWide(unittest.TestCase):
    TRUTH = jrows(("c1", 201, 299, "+", 12), ("c1", 401, 599, "+", 120), ("c1", 2201, 2299, "-", 5), ("c1", 700, 800, "+", 4), ("c1", 9000, 9100, "+", 50))

    def test_precision_recall_and_depth_bins(self):
        m = rt.genome_wide_junction_metrics(load_models(MODELS), rt.JunctionIndex(self.TRUTH))
        self.assertEqual(m["gw_pred_introns"], 4)
        self.assertEqual(m["gw_intron_precision"], 0.5)                       # p1's two introns are in the truth, p2's two are not
        self.assertEqual(m["gw_intron_precision_expressed"], 0.5)
        self.assertEqual((m["gw_truth_junctions"], m["gw_junction_recall"]), (5, 0.4))
        self.assertEqual((m["gw_truth_in_loci"], m["gw_junction_recall_in_loci"]), (3, 0.6667))      # 700-800 ends outside p1, 9000-9100 is in no gene
        self.assertEqual((m["gw_junction_recall_in_loci_3_9"], m["gw_junction_recall_in_loci_10_99"], m["gw_junction_recall_in_loci_100plus"]), (0.0, 1.0, 1.0))

    def test_unexpressed_genes_do_not_count_against_the_expressed_precision(self):
        extra = MODELS + ("c2\tT\tmRNA\t100\t400\t1\t+\t.\tID=p4\nc2\tT\tCDS\t100\t150\t1\t+\t0\tParent=p4\nc2\tT\tCDS\t300\t400\t1\t+\t0\tParent=p4\n")
        m = rt.genome_wide_junction_metrics(load_models(extra), rt.JunctionIndex(self.TRUTH))
        self.assertEqual(m["gw_pred_introns"], 5)
        self.assertEqual(m["gw_intron_precision"], round(2 / 5, 4))           # the intron of the unexpressed gene p4 is unconfirmed
        self.assertEqual(m["gw_intron_precision_expressed"], 0.5)             # ... but it is left out here

    def test_strand_matters_and_unknown_strand_fits(self):
        truth = jrows(("c1", 201, 299, "-", 10), ("c1", 401, 599, ".", 10))
        m = rt.genome_wide_junction_metrics(load_models(MODELS), rt.JunctionIndex(truth))
        self.assertEqual(m["gw_intron_precision"], 0.25)                      # (201,299) is on the other strand; (401,599) fits an unstranded junction
        self.assertEqual(m["gw_junction_recall"], 0.5)

    def test_no_models_or_no_truth(self):
        m = rt.genome_wide_junction_metrics({}, rt.JunctionIndex(self.TRUTH))
        self.assertEqual((m["gw_pred_introns"], m["gw_intron_precision"], m["gw_junction_recall"]), (0, None, 0.0))
        m = rt.genome_wide_junction_metrics(load_models(MODELS), rt.JunctionIndex([]))
        self.assertEqual((m["gw_truth_junctions"], m["gw_junction_recall"], m["gw_intron_precision"]), (0, None, 0.0))

    def test_span_index(self):
        spans = rt.SpanIndex(load_models(MODELS).values())
        self.assertTrue(spans.contains("c1", 201, 299, "+"))
        self.assertFalse(spans.contains("c1", 201, 299, "-"))
        self.assertTrue(spans.contains("c1", 201, 299, "."))
        self.assertFalse(spans.contains("c1", 700, 800, "+"))
        self.assertFalse(spans.contains("c2", 201, 299, "+"))


class TestTruthReport(unittest.TestCase):
    def test_reproducibility_and_published_agreement(self):
        evidence = jrows(("c1", 201, 299, "+", 30), ("c1", 401, 599, "+", 5), ("c1", 900, 950, "+", 8), ("c1", 1000, 1100, "+", 1))
        judge = jrows(("c1", 201, 299, "+", 40), ("c1", 401, 599, "+", 3), ("c1", 2201, 2299, "-", 20), ("c1", 5000, 5100, "+", 60))
        truth = [{**r, "canonical": "yes"} for r in judge[:3]] + [{**judge[3], "canonical": "no"}]
        rep = rt.truth_report(evidence, judge, truth, load_models(MODELS))
        self.assertEqual((rep["evidence_junctions"], rep["judge_junctions"]), (3, 4))                     # the 1-read evidence junction is below min_reads
        self.assertEqual(rep["evidence_confirmed"], round(2 / 3, 4))                                       # 201-299 and 401-599 are in both
        self.assertEqual(rep["judge_found"], 0.5)
        self.assertEqual(rep["judge_found_10plus"], round(1 / 3, 4))                                    # judge junctions with >= 10 reads: 201-299, 2201-2299, 5000-5100; only the first is in evidence
        self.assertEqual(rep["canonical_share"], 0.75)
        self.assertEqual((rep["truth_3_9"], rep["truth_10_99"], rep["truth_100plus"]), (1, 3, 0))
        self.assertEqual(rep["published_introns"], 4)
        self.assertEqual(rep["published_introns_supported"], 0.5)                                       # (201,299) and (401,599) of p1; p2's introns are not in the truth
        self.assertEqual(rep["truth_in_published_genes"], 3)
        self.assertEqual(rep["truth_in_published"], round(2 / 3, 4))                                    # 2201-2299 is inside p2 but not one of its introns

    def test_truth_ok_and_the_reasons_it_is_not(self):
        judge = jrows(("c1", 201, 299, "+", 40), ("c1", 401, 599, "+", 30), ("c1", 2201, 2299, "-", 20))
        ev = jrows(("c1", 201, 299, "+", 30))
        ref = load_models(MODELS)                                                  # 4 published introns, 2 of them in the truth, median length ~ 85 bp
        ok = rt.truth_report(ev, judge, judge, ref, min_published_introns=2)
        self.assertEqual((ok["truth_ok"], ok["truth_issue"], ok["contig_overlap"]), ("yes", "", 1.0))
        few = rt.truth_report(ev, judge, judge, ref)                                 # default: needs 500 published introns (trans-splicing or an intron-poor genome)
        self.assertEqual(few["truth_ok"], "no")
        self.assertIn("only 4 introns", few["truth_issue"])
        renamed = jrows(("GG1", 201, 299, "+", 40), ("GG1", 401, 599, "+", 30))
        names = rt.truth_report(ev, renamed, renamed, ref, min_published_introns=2)
        self.assertEqual((names["truth_ok"], names["contig_overlap"]), ("no", 0.0))
        self.assertIn("contig names", names["truth_issue"])
        gene_a = "".join(MODELS.splitlines(keepends=True)[:4])                                                                 # only the first gene
        tiny = load_models(gene_a.replace("CDS\t300\t400", "CDS\t216\t400").replace("CDS\t600\t700", "CDS\t415\t700"))     # its two introns are 15 and 14 bp
        short = rt.truth_report(ev, judge, judge, tiny, min_published_introns=2)
        self.assertIn("shorter than the aligner", short["truth_issue"])
        unsupported = rt.truth_report(ev, jrows(("c1", 9000, 9100, "+", 40)), jrows(("c1", 9000, 9100, "+", 40)), ref, min_published_introns=2)
        self.assertIn("confirms only 0 %", unsupported["truth_issue"])

    def test_verdict_without_published_models(self):
        judge = jrows(("c1", 201, 299, "+", 40), ("c1", 401, 599, "+", 30))
        many = [{**r, "canonical": "yes"} for r in judge]
        self.assertEqual(rt.truth_report([], judge, many, min_truth_junctions=2)["truth_ok"], "yes")           # no evidence runs (judge_only) and no published models
        few = rt.truth_report([], judge, many)                                                                  # default: 500 truth junctions
        self.assertEqual(few["truth_ok"], "no")
        self.assertIn("only 2 truth junctions", few["truth_issue"])
        self.assertIsNone(few["evidence_confirmed"])                                                            # no evidence set: no reproducibility
        noisy = [{**r, "canonical": "no"} for r in judge]
        bad = rt.truth_report([], judge, noisy, min_truth_junctions=2)
        self.assertEqual(bad["truth_ok"], "no")
        self.assertIn("canonical", bad["truth_issue"])

    def test_without_reference_and_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            cols = rt.JUNCTION_COLUMNS
            rt.write_tsv(jrows(("c1", 201, 299, "+", 30)), tmp / "evidence.tsv", cols)
            rt.write_tsv(jrows(("c1", 201, 299, "+", 40)), tmp / "judge.tsv", cols)
            rt.write_tsv(jrows(("c1", 201, 299, "+", 40)), tmp / "truth.tsv", cols)
            (tmp / "ref.gff").write_text(MODELS)
            rt.main(["report", "--evidence", str(tmp / "evidence.tsv"), "--judge", str(tmp / "judge.tsv"), "--truth", str(tmp / "truth.tsv"),
                     "--reference", str(tmp / "ref.gff"), "--out", str(tmp / "r.tsv"), "--genome", "G1"])
            row = rt.read_tsv(tmp / "r.tsv")[0]
            self.assertEqual((row["genome_acc"], row["jaccard"], row["published_introns"]), ("G1", "1.0", "4"))
            self.assertNotIn("published_introns", rt.truth_report(jrows(("c1", 1, 2, "+", 5)), jrows(("c1", 1, 2, "+", 5)), jrows(("c1", 1, 2, "+", 5))))
            rt.main(["report", "--judge", str(tmp / "judge.tsv"), "--truth", str(tmp / "truth.tsv"), "--out", str(tmp / "r2.tsv"), "--genome", "G2"])          # no --evidence, no --reference
            row = rt.read_tsv(tmp / "r2.tsv")[0]
            self.assertEqual((row["genome_acc"], row["evidence_junctions"], row["truth_ok"]), ("G2", "0", "no"))


if __name__ == "__main__":
    unittest.main()
