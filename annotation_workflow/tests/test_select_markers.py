import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import select_markers as sm  # noqa: E402


def presence(table, genomes=None):
    """table: {marker: [genomes]}"""
    return sm.Presence.from_pairs(((g, m) for m, gs in table.items() for g in gs), genomes)


class TestGreedy(unittest.TestCase):
    def test_target_one_is_set_cover_and_picks_the_big_marker_first(self):
        p = presence({"A": ["g1", "g2", "g3", "g4"], "B": ["g1", "g2"], "C": ["g5"], "D": ["g4", "g5"]})
        rows = sm.greedy_select(p, target=1)
        self.assertEqual(rows[0]["marker"], "A")
        self.assertEqual(len(rows), 2)                      # A + (C or D) covers everyone
        self.assertEqual(rows[-1]["at_target_fraction"], 1.0)
        self.assertEqual([r["rank"] for r in rows], [1, 2])

    def test_gain_never_increases_along_the_order(self):
        rng = np.random.default_rng(1)
        table = {f"m{j}": [f"g{i}" for i in range(60) if rng.random() < 0.3] for j in range(80)}
        rows = sm.greedy_select(presence(table), target=5)
        gains = [r["gain"] for r in rows]
        self.assertTrue(all(a >= b - 1e-9 for a, b in zip(gains, gains[1:])))
        fractions = [r["at_target_fraction"] for r in rows]
        self.assertTrue(all(a <= b for a, b in zip(fractions, fractions[1:])))   # coverage curve is monotone

    def test_greedy_beats_taking_the_markers_in_name_order(self):
        # five genomes each only carry one rare marker; the common ones are useless once a genome is full
        table = {"common1": ["g1", "g2", "g3", "g4", "g5"], "common2": ["g1", "g2", "g3", "g4", "g5"],
                 "rare_a": ["g1", "g2"], "rare_b": ["g3"], "rare_c": ["g4", "g5"]}
        p = presence(table)
        greedy = sm.greedy_select(p, target=2, max_markers=3)
        naive = sm.evaluate_order(["rare_a", "rare_b", "rare_c"], p, 2)
        self.assertGreaterEqual(greedy[-1]["at_target"], naive[-1]["at_target"])
        self.assertEqual(greedy[-1]["at_target"], 5)           # the two common markers alone bring every genome to 2

    def test_unreachable_genomes_do_not_keep_the_loop_running(self):
        p = presence({"A": ["g1", "g2"], "B": ["g1", "g2"], "C": ["g1"]}, genomes=["g1", "g2", "g3"])   # g3 carries nothing
        rows = sm.greedy_select(p, target=2)
        self.assertEqual(len(rows), 2)                          # g1, g2 satisfied by A+B; g3 can never be
        self.assertAlmostEqual(rows[-1]["at_target_fraction"], 2 / 3, places=4)

    def test_genome_with_fewer_markers_than_target_is_not_chased(self):
        p = presence({"A": ["g1", "g2"], "B": ["g1"]})
        rows = sm.greedy_select(p, target=2)
        self.assertEqual([r["marker"] for r in rows], ["A", "B"])    # g2 carries only A: A is taken, B still helps g1
        self.assertEqual(rows[-1]["at_target"], 1)                   # only g1 can reach 2

    def test_max_markers_and_forced(self):
        p = presence({"A": ["g1"], "B": ["g1", "g2"], "C": ["g1", "g2", "g3"]})
        rows = sm.greedy_select(p, target=1, max_markers=2, forced=["A"])
        self.assertEqual([r["marker"] for r in rows], ["A", "C"])
        self.assertEqual(rows[-1]["at_target"], 3)

    def test_clade_weighting_changes_the_pick(self):
        # a big clade of 6 genomes (X is in 5 of them) and a small clade of 2 genomes (all carry Y)
        big = [f"b{i}" for i in range(6)]
        small = ["s1", "s2"]
        p = presence({"X": big[:5], "Y": small}, genomes=big + small)
        names = ["big", "small"]
        ids = np.array([0 if g in big else 1 for g in p.genomes], dtype=np.int32)
        flat = sm.greedy_select(p, 1, 1, ids, names, alpha=0.0)
        fair = sm.greedy_select(p, 1, 1, ids, names, alpha=1.0)
        self.assertEqual(flat[0]["marker"], "X")             # 5 genomes beat 2
        self.assertEqual(fair[0]["marker"], "Y")             # equal clade weight: the whole small clade outweighs 5 of 6 big genomes
        self.assertEqual(fair[0]["clade:small"], 1.0)

    def test_deterministic_ties(self):
        p = presence({"b": ["g1"], "a": ["g2"], "c": ["g3"]})
        self.assertEqual([r["marker"] for r in sm.greedy_select(p, 1)], ["a", "b", "c"])

    def test_weights_normalised(self):
        w = sm.clade_weights(np.array([0, 0, 0, 1]), 1.0)
        self.assertAlmostEqual(float(w.mean()), 1.0)
        self.assertGreater(w[3], w[0])


class TestIO(unittest.TestCase):
    def test_cli_roundtrip_and_header_check(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "p.tsv").write_text("genome_acc\tmarker\ng1\tA\ng1\tB\ng2\tA\ng3\tB\ng3\tB\n")
            (tmp / "c.tsv").write_text("genome_acc\tclade\ng1\tx\ng2\tx\ng3\ty\n")
            sm.main([str(tmp / "p.tsv"), "--target", "1", "--clades", str(tmp / "c.tsv"), "--out", str(tmp / "o.tsv")])
            lines = (tmp / "o.tsv").read_text().splitlines()
            self.assertIn("clade:x", lines[0])
            self.assertEqual(len(lines), 3)                      # A and B
            (tmp / "bad.tsv").write_text("a\tb\n")
            with self.assertRaises(ValueError):
                sm.Presence.read(tmp / "bad.tsv")


class TestEvaluate(unittest.TestCase):
    def test_prefix_curve(self):
        p = presence({"A": ["g1", "g2"], "B": ["g2", "g3"], "C": ["g3"]})
        rows = sm.evaluate_order(["A", "B", "nope", "C"], p, 1)
        self.assertEqual([r["at_target"] for r in rows], [2, 3, 3])
        self.assertEqual([r["marker"] for r in rows], ["A", "B", "C"])


if __name__ == "__main__":
    unittest.main()
