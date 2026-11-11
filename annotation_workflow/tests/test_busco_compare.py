import copy
import sys
import tempfile
import unittest
from pathlib import Path

import polars as pl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "scripts"))
import busco_compare as bc  # noqa: E402
import synthetic_busco_compare as syn  # noqa: E402

CFG = {"pass_thresholds": [20, 40], "bootstrap": 100, "max_hours": 48,
       "decision": {"group_by": "major_group", "min_group_genomes": 20, "keep_max_median_gain": 3, "keep_max_pass_gain_pp": 1.0, "max_duplicated_pp": 2.0,
                    "budget_cpu_hours": 3000}}


class TestParsing(unittest.TestCase):
    def table(self, text):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "full_table.tsv"
            path.write_text(text)
            return bc.read_full_table(path)

    def test_genome_mode(self):
        rows = self.table("# BUSCO version is: 6.1.0 \n# The lineage dataset is: x\n# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tOrthoDB url\tDescription\n"
                          "1at2759\tComplete\tc1\t10\t90\t+\t50.0\t30\turl\tdesc\n2at2759\tMissing\n3at2759\tDuplicated\tc2\t5\t50\t-\t60\t15\turl\td\n3at2759\tDuplicated\tc3\t5\t50\t-\t40\t15\turl\td\n"
                          "4at2759\tFragmented\tc1\t200\t300\t+\t20\t10\turl\td\n")
        self.assertEqual(len(rows), 5)
        self.assertEqual((rows[0]["busco_id"], rows[0]["status"], rows[0]["contig"], rows[0]["start"], rows[0]["strand"]), ("1at2759", "Complete", "c1", "10", "+"))
        self.assertEqual(rows[1]["status"], "Missing")
        self.assertEqual(rows[1]["contig"], "")
        counts = bc.counts_of(rows)
        self.assertEqual((counts["single"], counts["dup"], counts["frag"], counts["missing"], counts["complete"], counts["n_markers"]), (1, 1, 1, 1, 2, 4))

    def test_proteins_mode_has_no_coordinates(self):
        rows = self.table("# Busco id\tStatus\tSequence\tScore\tLength\tOrthoDB url\tDescription\n1at2759\tComplete\tp1\t88.0\t300\turl\td\n")
        self.assertEqual((rows[0]["status"], rows[0]["contig"], rows[0]["start"], rows[0]["score"]), ("Complete", "p1", "", "88.0"))

    def test_header_only_table_is_empty(self):
        self.assertEqual(self.table("# BUSCO version is: 6.1.0\n# Busco id\tStatus\n"), [])
        self.assertEqual(bc.counts_of([])["n_markers"], 0)


class TestAgreement(unittest.TestCase):
    def test_locus_overlap(self):
        self.assertEqual(bc.locus_overlap(("c1", 100, 200), ("c1", 100, 200)), 1.0)
        self.assertAlmostEqual(bc.locus_overlap(("c1", 100, 200), ("c1", 150, 400)), 51 / 101)
        self.assertEqual(bc.locus_overlap(("c1", 100, 200), ("c2", 100, 200)), 0.0)
        self.assertEqual(bc.locus_overlap(("c1", 200, 100), ("c1", 120, 150)), 1.0)       # reverse strand coordinates, contained locus
        self.assertEqual(bc.locus_overlap(None, ("c1", 1, 2)), 0.0)

    def test_kmer_similarity(self):
        a = "MKVLAAGIVGLLLAQPAHAEDLKWGSTPIN"
        self.assertEqual(bc.kmer_similarity(a, a), 1.0)
        self.assertEqual(bc.kmer_similarity(a, "WWWWWWWWWWWWWWWWWWWW"), 0.0)
        self.assertEqual(bc.kmer_similarity(a, a[:15] + "*"), 1.0)          # the shorter protein is contained
        self.assertEqual(bc.kmer_similarity("AAA", a), 0.0)
        self.assertGreater(bc.kmer_similarity(a, a[:10] + "W" + a[11:]), 0.5)

    def test_counts(self):
        def row(gene, status, contig="c1", start=100, end=200, score=50):
            return {"busco_id": gene, "status": status, "contig": contig, "start": str(start), "end": str(end), "score": str(score), "strand": "+", "length": "10"}
        a = [row("1", "Complete"), row("2", "Complete"), row("3", "Missing"), row("4", "Complete"), row("5", "Missing")]
        b = [row("1", "Complete", start=120, end=210), row("2", "Complete", contig="c9"), row("3", "Complete"), row("4", "Missing"), row("5", "Missing")]
        out = bc.agreement_counts(a, b)
        self.assertEqual({k: out[k] for k in ("both_same", "both_diff", "only_a", "only_b", "neither")}, {"both_same": 1, "both_diff": 1, "only_a": 1, "only_b": 1, "neither": 1})
        self.assertEqual(out["same_genes"], ["1"])
        dup = [row("1", "Duplicated", score=10), row("1", "Duplicated", start=5000, end=5100, score=99)]
        self.assertEqual(bc.best_hits(dup)["1"]["start"], "5000")                 # the best-scoring copy represents the gene


class TestCollect(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.paths = syn.build(cls.tmp.name)
        cls.panel = bc.read_panel(cls.paths["panel"])

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_collect_tables(self):
        summary, markers, costs, missing = bc.collect(self.panel, self.paths["runs"], syn.PREDICTORS)
        self.assertEqual(len(summary), len(self.panel) * 3)
        self.assertEqual(missing, [])
        duplicated = sum(1 for m in markers if m["status"] == "Duplicated")
        self.assertGreater(duplicated, 0)
        self.assertEqual(len(markers), len(self.panel) * 3 * syn.N_MARKERS + duplicated // 2)           # a Duplicated gene has two rows
        self.assertTrue(all(r["failed"] == 0 for r in summary))
        row = summary[0]
        self.assertEqual(row["single"] + row["dup"] + row["frag"] + row["missing"], syn.N_MARKERS)
        self.assertEqual(row["busco_version"], "6.1.0")
        self.assertTrue(all(c["ok"] == 1 for c in costs))
        sizes = {g["genome_acc"]: g["genome_mb"] for g in self.panel}
        self.assertTrue(all(c["input_mb"] == sizes[c["acc"]] for c in costs))                 # the assembly size from the panel, not the file size
        self.assertEqual(len(costs), len(summary))

    def test_missing_arm_is_reported_not_invented(self):
        panel = self.panel[:3]
        summary, _, _, missing = bc.collect(panel, self.paths["runs"], ["miniprot", "metaeuk", "no_such_tool"])
        self.assertEqual(len(summary), 6)
        self.assertEqual(sorted(a for a, p in missing), sorted(g["genome_acc"] for g in panel))

    def test_failed_run_is_flagged_and_has_no_markers(self):
        with tempfile.TemporaryDirectory() as tmp:
            import json
            base = Path(tmp) / "miniprot" / "G"
            (base / "run_eukaryota_odb12").mkdir(parents=True)
            (base / "run_eukaryota_odb12" / "full_table.tsv").write_text("# Busco id\tStatus\n")
            (base / "cost.json").write_text(json.dumps({"ok": False, "exit_status": 3}))
            summary, markers, costs, _ = bc.collect([{"genome_acc": "G", "stratum": "reference", "genome_mb": 5}], tmp, ["miniprot"])
            self.assertEqual((summary[0]["failed"], summary[0]["single"], len(markers), costs[0]["ok"]), (1, 0, 0, 0))

    def test_summary_cli_and_compare(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            bc.main(["collect", "--panel", str(self.paths["panel"]), "--runs", str(self.paths["runs"]), "--out-dir", str(out), "--predictors", *syn.PREDICTORS])
            for name in ("summary.tsv", "markers_long.tsv", "cost.tsv"):
                self.assertTrue((out / name).is_file(), name)
            bc.main(["compare", "--panel", str(self.paths["panel"]), "--runs", str(self.paths["runs"]), "--out-dir", str(out), "--markers", str(out / "markers_long.tsv"),
                     "--predictors", *syn.PREDICTORS, "--ceiling-dir", str(self.paths["ceiling"])])
            agreement = bc.read_tsv(out / "agreement.tsv")
            self.assertEqual(len(agreement), len(self.panel) * 3)                   # three pairs per genome
            same = sum(int(r["both_same"]) for r in agreement)
            diff = sum(int(r["both_diff"]) for r in agreement)
            self.assertGreater(same / (same + diff), 0.7)                            # the fixture puts 90% of each predictor's markers at the shared locus
            similar = sum(int(r["same_locus_similar"]) for r in agreement) / sum(int(r["same_locus_proteins"]) for r in agreement)
            self.assertGreater(similar, 0.6)
            occupancy = bc.read_tsv(out / "occupancy.tsv")
            self.assertTrue(all(0 <= float(r["share"]) <= 1 for r in occupancy))
            ceiling = bc.read_tsv(out / "ceiling.tsv")
            self.assertEqual({r["predictor"] for r in ceiling}, set(syn.PREDICTORS))
            self.assertEqual(len({r["genome_acc"] for r in ceiling}), 16)            # every second one of the 32 reference genomes (the Bin Chicken genomes have no proteome by construction)
            augustus = [r for r in ceiling if r["predictor"] == "augustus"]
            metaeuk = [r for r in ceiling if r["predictor"] == "metaeuk"]
            self.assertGreater(sum(int(r["agree"]) for r in augustus), sum(int(r["agree"]) for r in metaeuk))     # the better predictor recovers more of the ceiling
            for r in ceiling:
                self.assertEqual(int(r["agree"]) + int(r["found_other_protein"]) + int(r["missed"]), int(r["ceiling_single"]))

    def test_occupancy_function(self):
        markers = [{"genome_acc": "A", "predictor": "p", "busco_id": "1", "status": "Complete"}, {"genome_acc": "A", "predictor": "p", "busco_id": "2", "status": "Missing"},
                   {"genome_acc": "B", "predictor": "p", "busco_id": "1", "status": "Missing"}, {"genome_acc": "B", "predictor": "p", "busco_id": "2", "status": "Duplicated"},
                   {"genome_acc": "B", "predictor": "p", "busco_id": "2", "status": "Duplicated"}]            # the second row of the same Duplicated gene
        panel = [{"genome_acc": "A", "stratum": "reference", "major_group": "Fungi", "clade": "Asco"}, {"genome_acc": "B", "stratum": "reference", "major_group": "Fungi", "clade": "Asco"}]
        rows = {r["busco_id"]: r for r in bc.occupancy(markers, panel, ["p"])}
        self.assertEqual((rows["1"]["found"], rows["1"]["genomes"], rows["1"]["share"]), (1, 2, 0.5))
        self.assertEqual(rows["2"]["found"], 1)


def frame(rows):
    cols = ["stratum", "genome_acc", "major_group", "clade", "predictor", "failed", "single", "dup", "frag", "missing", "complete", "n_markers"]
    return pl.DataFrame([{c: r.get(c) for c in cols} for r in rows], schema_overrides={"failed": pl.Int64})


def make_summary(gains, n=60, extra_dup=None, base_single=60, bc_gain=0):
    """Reference genomes in two major groups, each with ``n`` genomes; ``gains[predictor]`` = per-group extra markers over miniprot (``{group: gain}``)."""
    rows = []
    for g, group in enumerate(("Metazoa", "Fungi")):
        for i in range(n):
            base = base_single + (i % 10) - 5
            for pred in ["miniprot", *gains]:
                single = base + (gains[pred].get(group, 0) if pred != "miniprot" else 0)
                dup = (extra_dup or {}).get(pred, 0) if pred != "miniprot" else 0
                single = single - (dup if pred in (extra_dup or {}) else 0)
                rows.append({"stratum": "reference", "genome_acc": f"{group}{i}", "major_group": group, "clade": group, "predictor": pred, "failed": 0, "single": single, "dup": dup,
                             "frag": 5, "missing": 129 - single - dup - 5, "complete": single + dup, "n_markers": 129})
    for i in range(10):
        for pred in ["miniprot", *gains]:
            single = 40 + (bc_gain if pred != "miniprot" else 0)
            rows.append({"stratum": "bin_chicken", "genome_acc": f"B{i}", "major_group": "Other eukaryotes", "clade": "x", "predictor": pred, "failed": 0, "single": single, "dup": 0,
                         "frag": 5, "missing": 129 - single - 5, "complete": single, "n_markers": 129})
    return frame(rows)


class TestMetrics(unittest.TestCase):
    def test_pass_rate_and_common(self):
        s = make_summary({"metaeuk": {"Metazoa": 0, "Fungi": 0}})
        rates = bc.pass_rate(s.filter(pl.col("stratum") == "reference"), [20, 70], "major_group")
        low = rates.filter((pl.col("threshold") == 20) & (pl.col("predictor") == "miniprot"))["pass_rate"].to_list()
        self.assertEqual(low, [1.0, 1.0])
        high = rates.filter((pl.col("threshold") == 70) & (pl.col("predictor") == "miniprot") & (pl.col("major_group") == "Fungi"))["pass_rate"][0]
        self.assertEqual(high, 0.0)
        failed = s.with_columns(pl.when((pl.col("genome_acc") == "Fungi0") & (pl.col("predictor") == "metaeuk")).then(1).otherwise(0).alias("failed"))
        common = bc.common_genomes(failed.filter(pl.col("stratum") == "reference"))
        self.assertNotIn("Fungi0", common["genome_acc"].to_list())               # a failed arm removes the genome from every comparison
        self.assertEqual(common["genome_acc"].n_unique(), 119)

    def test_paired_gain(self):
        s = make_summary({"augustus": {"Metazoa": 10, "Fungi": 0}}).filter(pl.col("stratum") == "reference")
        rows = {r["group"]: r for r in bc.paired_gain(s, "augustus", "miniprot", "single", by="major_group", threshold=60, n_boot=200)}
        self.assertEqual(rows["Metazoa"]["median_gain"], 10)
        self.assertEqual(rows["Metazoa"]["median_lo"], 10)
        self.assertEqual(rows["Fungi"]["median_gain"], 0)
        self.assertEqual(rows["Fungi"]["share_better"], 0)
        self.assertGreater(rows["Metazoa"]["pass_gain_pp"], 0)
        allrow = bc.paired_gain(s, "augustus", "miniprot", "single", threshold=60, n_boot=200)[0]
        self.assertEqual((allrow["group"], allrow["genomes"], allrow["mean_gain"]), ("all", 120, 5.0))
        self.assertEqual(bc.paired_gain(s, "nothing", "miniprot"), [])

    def test_cost_fit_and_projection(self):
        a, b = bc.fit_cost([10, 100, 500, 1000], [100 + 2 * x for x in (10, 100, 500, 1000)])
        self.assertAlmostEqual(a, 100, delta=1e-6)
        self.assertAlmostEqual(b, 2, delta=1e-9)
        self.assertEqual(bc.fit_cost([], []), (0.0, 0.0))
        rows = [{"predictor": "p", "input_mb": x, "cpu_s": 100 + 2 * x, "wall_s": 50 + x, "peak_tree_rss_mb": 1000 + x} for x in (10, 100, 500, 1000)]
        proj = bc.project_phase2(rows, [100, 200, 3000], "p", max_hours=0.5)
        self.assertAlmostEqual(proj["cpu_hours"], (3 * 100 + 2 * 3300) / 3600, places=6)
        self.assertEqual(proj["jobs_over_cap"], 1)                               # only the 3 Gb genome: 3050 s wall > 1800 s
        self.assertAlmostEqual(proj["extrapolated"], 1 / 3)
        self.assertEqual(bc.project_phase2(rows, [1], "other"), {})


class TestDecision(unittest.TestCase):
    def proj(self, **hours):
        return {p: {"cpu_hours": h, "jobs_over_cap": 0} for p, h in hours.items()}

    def test_keep_miniprot_when_nothing_gains(self):
        s = make_summary({"metaeuk": {"Metazoa": 1, "Fungi": 0}, "augustus": {"Metazoa": 2, "Fungi": 3}})
        verdict = bc.decide(s, CFG, projections=self.proj(miniprot=100, metaeuk=100, augustus=100), bin_chicken=s.filter(pl.col("stratum") == "bin_chicken"))
        self.assertEqual(verdict["verdict"], "keep_miniprot", verdict["reasons"])
        self.assertEqual(verdict["chosen"], "miniprot")

    def test_switch_when_a_group_gains(self):
        s = make_summary({"metaeuk": {"Metazoa": 0, "Fungi": 0}, "augustus": {"Metazoa": 1, "Fungi": 12}})
        verdict = bc.decide(s, CFG, projections=self.proj(miniprot=100, metaeuk=100, augustus=900))
        self.assertEqual((verdict["verdict"], verdict["chosen"]), ("switch", "augustus"), verdict["reasons"])
        self.assertTrue(any("Fungi" in r for r in verdict["reasons"]))

    def test_gain_in_a_small_group_does_not_count(self):
        s = make_summary({"augustus": {"Metazoa": 0, "Fungi": 12}}, n=10)             # 10 genomes per group < min_group_genomes
        verdict = bc.decide(s, CFG)
        self.assertEqual(verdict["verdict"], "keep_miniprot", verdict["reasons"])

    def test_bin_chicken_gain_alone_triggers(self):
        s = make_summary({"augustus": {"Metazoa": 0, "Fungi": 0}}, bc_gain=8)
        verdict = bc.decide(s, CFG, bin_chicken=s.filter(pl.col("stratum") == "bin_chicken"), projections=self.proj(miniprot=1, augustus=2))
        self.assertEqual((verdict["verdict"], verdict["chosen"]), ("switch", "augustus"), verdict["reasons"])
        self.assertTrue(any("Bin Chicken" in r for r in verdict["reasons"]))

    def test_over_budget_is_not_silently_replaced(self):
        s = make_summary({"metaeuk": {"Metazoa": 5, "Fungi": 5}, "augustus": {"Metazoa": 15, "Fungi": 15}})
        verdict = bc.decide(s, CFG, projections=self.proj(miniprot=100, metaeuk=500, augustus=90000))
        self.assertEqual(verdict["verdict"], "over_budget")
        self.assertIsNone(verdict["chosen"])
        self.assertIn("augustus", verdict["reasons"][-1])
        self.assertIn("metaeuk", verdict["reasons"][-1])                           # names the best that fits

    def test_budget_not_set_judges_only_the_queue_cap(self):
        s = make_summary({"augustus": {"Metazoa": 15, "Fungi": 15}})
        cfg = copy.deepcopy(CFG)
        cfg["decision"]["budget_cpu_hours"] = None
        proj = {"miniprot": {"cpu_hours": 10, "jobs_over_cap": 0}, "augustus": {"cpu_hours": 1e6, "jobs_over_cap": 0}}
        verdict = bc.decide(s, cfg, projections=proj)
        self.assertEqual((verdict["verdict"], verdict["chosen"]), ("switch", "augustus"))
        proj["augustus"]["jobs_over_cap"] = 2
        self.assertEqual(bc.decide(s, cfg, projections=proj)["verdict"], "over_budget")

    def test_queue_cap_counts_as_not_fitting(self):
        s = make_summary({"augustus": {"Metazoa": 15, "Fungi": 15}})
        proj = {"miniprot": {"cpu_hours": 10, "jobs_over_cap": 0}, "augustus": {"cpu_hours": 100, "jobs_over_cap": 3}}
        self.assertEqual(bc.decide(s, CFG, projections=proj)["verdict"], "over_budget")

    def test_more_duplicated_without_more_complete_is_excluded(self):
        # metaeuk: 15 markers move from single to Duplicated (Complete = S + D unchanged); augustus: 15 more single-copy markers
        s = make_summary({"metaeuk": {"Metazoa": 0, "Fungi": 0}, "augustus": {"Metazoa": 15, "Fungi": 15}}, extra_dup={"metaeuk": 15})
        verdict = bc.decide(s, CFG, projections=self.proj(miniprot=1, metaeuk=1, augustus=1))
        self.assertIn("metaeuk", verdict["excluded"])
        self.assertNotIn("augustus", verdict["excluded"])
        self.assertEqual(verdict["chosen"], "augustus")

    def test_nothing_to_compare(self):
        s = make_summary({}).filter(pl.col("stratum") == "reference")
        self.assertEqual(bc.decide(s, CFG)["verdict"], "undecided")

    def test_config_is_not_modified(self):
        before = copy.deepcopy(CFG)
        bc.decide(make_summary({"augustus": {"Metazoa": 15, "Fungi": 15}}), CFG)
        self.assertEqual(before, CFG)


class TestReport(unittest.TestCase):
    def test_report_counts_and_problems(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths = syn.build(tmp, per_group=3, n_bin_chicken=2)
            panel = bc.read_panel(paths["panel"])
            summary, _, costs, _ = bc.collect(panel, paths["runs"], syn.PREDICTORS)
            text, problems = bc.build_report(panel, summary, costs, syn.PREDICTORS)
            self.assertEqual(problems, 0, text)
            self.assertIn("no problems", text)
            self.assertIn("panel: 12 reference + 2 Bin Chicken genomes", text)
            self.assertIn("augustus: planned 14, done 14, failed 0, not run 0", text)
            # an arm limited to small genomes plans fewer genomes; a missing result and a failed one are problems
            small = sum(g["genome_mb"] <= 100 for g in panel)
            text, problems = bc.build_report(panel, summary[1:], costs, syn.PREDICTORS, {"augustus": 100})
            self.assertIn(f"augustus: planned {small} (genomes <= 100 Mb)", text)
            self.assertIn("NOT RUN", text)
            self.assertGreater(problems, 0)
            broken = [dict(r, failed=1) if i == 0 else r for i, r in enumerate(summary)]
            text, problems = bc.build_report(panel, broken, costs, syn.PREDICTORS)
            self.assertIn("FAILED", text)
            self.assertGreater(problems, 0)

    def test_two_busco_versions_are_a_problem(self):
        panel = [{"genome_acc": "A", "stratum": "reference", "genome_mb": 5.0}]
        summary = [{"genome_acc": "A", "predictor": "p", "failed": 0, "busco_version": "6.0.0"}, {"genome_acc": "A", "predictor": "q", "failed": 0, "busco_version": "6.1.0"}]
        text, problems = bc.build_report(panel, summary, [], ["p", "q"])
        self.assertIn("MORE THAN ONE", text)
        self.assertEqual(problems, 1)


class TestPhase2(unittest.TestCase):
    def test_sizes_of_the_genomes_still_to_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "outputs" / "busco" / "ncbi" / "A" / "run_eukaryota_odb12").mkdir(parents=True)
            (tmp / "outputs" / "busco" / "ncbi" / "A" / "run_eukaryota_odb12" / "full_table.tsv").write_text("# x\n")
            (tmp / "manifest.paths").write_text("outputs/genomes/ncbi/A.fasta.gz\noutputs/genomes/ncbi/B.fasta.gz\noutputs/genomes/tsa/T.fasta.gz\n")
            (tmp / "stats.tsv").write_text("genome_acc\tsize_bp\nA\t100000000\nB\t250000000\n")
            (tmp / "tax.tsv").write_text("acc\tphylum\nA\tChordata\nB\tCiliophora\n")
            bc.main(["phase2", "--manifest", str(tmp / "manifest.paths"), "--root", str(tmp), "--stats", str(tmp / "stats.tsv"), "--taxonomy", str(tmp / "tax.tsv"), "--out", str(tmp / "p2.tsv")])
            rows = {r["genome_acc"]: r for r in bc.read_tsv(tmp / "p2.tsv")}
            self.assertEqual(sorted(rows), ["A", "B"])                             # TSA is not here
            self.assertEqual((rows["A"]["done"], rows["B"]["done"], rows["B"]["genome_mb"], rows["B"]["phylum"]), ("1", "0", "250.0", "Ciliophora"))


if __name__ == "__main__":
    unittest.main()
