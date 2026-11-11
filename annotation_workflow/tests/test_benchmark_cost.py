import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import benchmark_cost as bc  # noqa: E402


def rows(tool, per_mb, base, sizes, rss_per_mb=10.0, refs=None):
    return [{"tool": tool, "genome_acc": f"G{i}", "genome_mb": mb, "seconds": (base + per_mb * mb) / 2, "cpu_seconds": base + per_mb * mb,
             "max_rss_mb": 500 + rss_per_mb * mb, "n_refs": refs or ""} for i, mb in enumerate(sizes)]


class TestFit(unittest.TestCase):
    def test_exact_line(self):
        a, b, r2 = bc.linear_fit([10, 20, 40, 80], [130, 160, 220, 340])
        self.assertAlmostEqual(a, 100, places=6)
        self.assertAlmostEqual(b, 3, places=6)
        self.assertAlmostEqual(r2, 1, places=6)

    def test_degenerate_inputs(self):
        self.assertEqual(bc.linear_fit([], []), (0.0, 0.0, 0.0))
        self.assertEqual(bc.linear_fit([20], [100])[:2], (0.0, 5.0))                # one point: through the origin
        a, b, _ = bc.linear_fit([10, 20, 30], [50, 40, 30])                         # falling cost: a constant
        self.assertEqual((a, b), (40.0, 0.0))
        a, b, _ = bc.linear_fit([10, 20, 30], [1, 40, 80])                          # negative intercept: through the origin
        self.assertEqual(a, 0.0)
        self.assertGreater(b, 0)


class TestModels(unittest.TestCase):
    def test_per_tool_fit(self):
        data = rows("augustus", 90.0, 60.0, [13, 30, 50, 96]) + rows("miniprot", 4.0, 300.0, [13, 30, 50, 96], refs=500)
        models = bc.cost_models(data)
        self.assertAlmostEqual(models["augustus"]["cpu_b"], 90.0, places=4)
        self.assertAlmostEqual(models["augustus"]["cpu_a"], 60.0, places=3)
        self.assertAlmostEqual(models["augustus"]["wall_b"], 45.0, places=4)
        self.assertAlmostEqual(models["augustus"]["rss_b"], 10.0, places=4)
        self.assertEqual(models["augustus"]["max_mb_measured"], 96)
        self.assertEqual(models["miniprot"]["median_refs"], 500)
        self.assertIsNone(models["augustus"]["median_refs"])

    def test_rows_without_measurement_are_skipped(self):
        data = rows("augustus", 90.0, 0.0, [10, 20]) + [{"tool": "metaeuk", "genome_mb": "10", "cpu_seconds": ""}]
        self.assertEqual(set(bc.cost_models(data)), {"augustus"})

    def test_refs_scaling(self):
        a, k, r2 = bc.refs_scaling([{"n_refs": n, "cpu_seconds": 200 + 0.09 * n} for n in (1000, 4000, 16000, 40000)])
        self.assertAlmostEqual(a, 200, places=3)
        self.assertAlmostEqual(k, 90, places=3)                                      # 0.09 CPU-s per protein = 90 per 1,000
        self.assertAlmostEqual(r2, 1, places=6)


class TestDatabase(unittest.TestCase):
    STATS = [{"genome_acc": "F1", "group": "fungi", "size_bp": "40000000"}, {"genome_acc": "P1", "group": "p10k", "size_bp": "60000000"},
             {"genome_acc": "N1", "group": "ncbi", "size_bp": "30000000"}, {"genome_acc": "N2", "group": "ncbi", "size_bp": "800000000"},
             {"genome_acc": "N3", "group": "ncbi", "size_bp": "3000000000"}, {"genome_acc": "X", "group": "ncbi", "size_bp": ""}]
    TAXONOMY = [{"acc": "F1", "phylum": "Ascomycota"}, {"acc": "P1", "phylum": ""}, {"acc": "N1", "phylum": "Ascomycota"},
                {"acc": "N2", "phylum": "Arthropoda"}, {"acc": "N3", "phylum": "Chordata"}]

    def test_tiers(self):
        genomes = bc.db_genomes(self.STATS, self.TAXONOMY, ["Arthropoda", "Chordata"])
        self.assertEqual([(a, t, m) for a, _, t, m in genomes], [("F1", "A", True), ("P1", "A", True), ("N1", "B", True), ("N2", "B", False), ("N3", "B", False)])
        self.assertAlmostEqual(sum(mb for _, mb, t, _ in genomes if t == "A"), 100.0)


class TestProjection(unittest.TestCase):
    GENOMES = [("A1", 50.0, "A", True), ("A2", 150.0, "A", True), ("B1", 90.0, "B", True), ("B2", 400.0, "B", False), ("B3", 3000.0, "B", False)]

    def setUp(self):
        self.models = bc.cost_models(rows("augustus", 90.0, 0.0, [13, 50, 96]))             # 90 CPU-s per Mb, wall 45 s per Mb, 10 MB per Mb

    def test_projection(self):
        p = bc.projection(self.models, self.GENOMES, caps=(100, 500, 5000))["augustus"]
        self.assertAlmostEqual(p["tier_a_cpu_h"], 200 * 90 / 3600)
        self.assertTrue(p["extrapolated_a"])                                                # 150 Mb > 96 Mb measured
        self.assertEqual(p["caps"][100]["genomes"], 1)
        self.assertAlmostEqual(p["caps"][500]["cpu_h"], 490 * 90 / 3600)
        self.assertAlmostEqual(p["caps"][5000]["wall_h_largest"], 3000 * 45 / 3600)

    def test_cap_by_budget(self):
        p = bc.projection(self.models, self.GENOMES, caps=(100, 500, 5000))["augustus"]
        self.assertEqual(bc.max_genome_mb(p, budget_cpu_h=10, include_tier_a=False)[0], 100)    # 90 Mb = 2.25 h fits; 490 Mb = 12.25 h does not
        self.assertEqual(bc.max_genome_mb(p, budget_cpu_h=100000, wall_limit_h=38.4)[0], 5000)  # 3000 Mb = 37.5 h wall: just fits
        cap, why = bc.max_genome_mb(p, budget_cpu_h=100000, wall_limit_h=30.0)
        self.assertEqual(cap, 500)
        self.assertIn("limit 30 h", why)
        cap, why = bc.max_genome_mb(p, budget_cpu_h=1)
        self.assertEqual(cap, 0)
        self.assertIn("tier A alone", why)

    def test_cap_by_memory(self):
        p = bc.projection(self.models, self.GENOMES, caps=(100, 500, 5000))["augustus"]
        cap, why = bc.max_genome_mb(p, budget_cpu_h=100000, wall_limit_h=1000, memory_limit_gb=20)
        self.assertEqual(cap, 500)                                                          # 3000 Mb x 10 MB = 30 GB
        self.assertIn("GB", why)




class TestRecommend(unittest.TestCase):
    @staticmethod
    def row(group, tool, busco, precision, cpu, genomes=10):
        return {"group": group, "tool": tool, "genomes": genomes, "busco_complete": busco, "intron_precision": precision, "cpu_per_mb": cpu}

    def test_cheapest_within_tolerance(self):
        rows = [self.row("fungi", "augustus", 90.0, 0.8, 90.0), self.row("fungi", "miniprot", 88.5, 0.85, 4.0), self.row("fungi", "metaeuk", 70.0, 0.7, 30.0)]
        out = bc.recommend(rows)
        self.assertEqual(out["groups"]["fungi"]["tool"], "miniprot")                         # within 3 points of the best and 20x cheaper
        self.assertEqual(out["groups"]["fungi"]["acceptable"], ["augustus", "miniprot"])
        self.assertEqual(out["tier_a"], "miniprot")

    def test_low_intron_precision_vetoes_a_cheap_tool(self):
        rows = [self.row("fungi", "augustus", 90.0, 0.8, 90.0), self.row("fungi", "metaeuk", 89.0, 0.3, 30.0)]
        out = bc.recommend(rows)
        self.assertEqual(out["groups"]["fungi"]["tool"], "augustus")
        self.assertIn("metaeuk", out["groups"]["fungi"]["why"])

    def test_tier_a_needs_a_tool_acceptable_everywhere(self):
        rows = [self.row("fungi", "miniprot", 90.0, 0.8, 4.0), self.row("fungi", "augustus", 80.0, 0.8, 90.0),
                self.row("protists", "miniprot", 60.0, 0.8, 4.0), self.row("protists", "augustus", 85.0, 0.8, 90.0)]
        out = bc.recommend(rows)
        self.assertEqual((out["groups"]["fungi"]["tool"], out["groups"]["protists"]["tool"]), ("miniprot", "augustus"))
        self.assertIsNone(out["tier_a"])
        self.assertIn("per-group", out["why"])

    def test_groups_with_few_genomes_are_not_judged(self):
        rows = [self.row("fungi", "miniprot", 90.0, 0.8, 4.0), self.row("algae", "miniprot", 50.0, 0.8, 4.0, genomes=2), self.row("algae", "augustus", 95.0, 0.8, 90.0, genomes=2)]
        out = bc.recommend(rows)
        self.assertIsNone(out["groups"]["algae"]["tool"])
        self.assertEqual(out["tier_a"], "miniprot")                                         # decided by the groups that have enough genomes
        self.assertEqual(bc.recommend([self.row("algae", "miniprot", 50.0, 0.8, 4.0, genomes=1)])["tier_a"], None)


if __name__ == "__main__":
    unittest.main()
