"""Tests for scripts/novelty_confidence_lib.py (stdlib unittest; taxonomy env: dendropy + numpy + scipy)."""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import assign_taxonomy_v5 as at  # noqa: E402
import novelty_confidence_lib as nc  # noqa: E402

CUTOFFS = {"phylum": 0.5, "class": 0.6, "order": 0.7, "family": 0.8, "genus": 0.9, "species": 0.95}


def full(p="", c="", o="", f="", g="", s=""):
    return f"d__Eukarya;p__{p};c__{c};o__{o};f__{f};g__{g};s__{s}"


def leaf(name):
    return f"{name}|RED=1:0.1"


def clade(prefix, family, red, n=3):
    """n references of one family whose crown has RED `red` (label support 0.99)."""
    members = [(f"{prefix}{i}", full("P", "C", "O", family, f"G{family}", f"G{family} {prefix}{i}")) for i in range(n)]
    return "(" + ",".join(leaf(m) for m, _ in members) + f")0.99|RED={red}:0.1", dict(members)


def build(join_red, support="0.95"):
    """Six established families (crown RED .74-.88); the lineage t1,t2 joins the neighbouring family (crown .88) at `join_red`."""
    known, parts = {"t1": "", "t2": ""}, []
    for i, red in enumerate((0.74, 0.76, 0.78, 0.80, 0.84, 0.88)):
        text, k = clade(f"f{i}_", f"F{i}", red)
        parts.append(text)
        known.update(k)
    lineage = f"({leaf('t1')},{leaf('t2')})0.97|RED=0.95:0.1"
    nwk = f"((({lineage},{parts[-1]}){support}|RED={join_red}:0.1,{','.join(parts[:-1])})0.9|RED=0.3:0.1)|RED=0.0;"
    return nwk, known


def run(nwk, known):
    tree = at.read_red_tree(nwk)
    ref, tgt, stats = at.assign_taxonomy(tree, known, CUTOFFS)
    return tree, tgt, stats


class TestClaims(unittest.TestCase):
    def claim(self, join_red, **kw):
        nwk, known = build(join_red)
        tree, tgt, stats = run(nwk, known)
        claims = nc.build_claims(tree, tgt, stats["explicit"], **kw)
        self.assertEqual(len(claims), 1, [(c["rank"], c["name"]) for c in claims])
        return claims[0]

    def test_a_lineage_that_joins_deeper_than_every_established_family_has_depth_one(self):
        c = self.claim(0.72)
        self.assertEqual((c["rank"], c["n_genomes"]), ("family", 2))
        self.assertEqual(c["depth"], 1.0)
        self.assertEqual(c["n_crowns"], 6)
        self.assertAlmostEqual(c["join_red"], 0.72)
        self.assertEqual(c["intruding_refs"], 0)

    def test_support_is_the_lower_of_the_join_and_the_stem(self):
        c = self.claim(0.72)
        self.assertAlmostEqual(c["support"], 0.95)                      # join 0.95, lineage stem 0.97

    def test_depth_falls_as_the_join_gets_shallower(self):
        shallow, deep = self.claim(0.77), self.claim(0.72)
        self.assertAlmostEqual(deep["depth"], 1.0)
        self.assertAlmostEqual(shallow["depth"], 4 / 6)

    def test_references_inside_the_lineage_make_it_unsupported(self):
        # t1 and t2 carry the same new-family name but a reference sits between them: not a clade of their own
        known = {"x": full("P", "C", "O", "Fx", "Gx", "Gx x"), "y": full("P", "C", "O", "Fy", "Gy", "Gy y"), "t1": "", "t2": ""}
        nwk = f"(({leaf('t1')},({leaf('x')},{leaf('t2')})0.9|RED=0.9:0.1)0.9|RED=0.8:0.1,{leaf('y')})0.9|RED=0.3;"
        tree, _, stats = run(nwk, known)
        rows = [{"genome_id": g, "taxonomy": full("P", "C", "O", "F_new", "G_new", f"S {g}"), "novelty": "family"} for g in ("t1", "t2")]
        claims = nc.build_claims(tree, rows, stats["explicit"])
        self.assertEqual(len(claims), 1)
        self.assertEqual(claims[0]["intruding_refs"], 1)
        self.assertEqual(nc.assign_tier(claims[0])[0], "unsupported")

    def test_band_position(self):
        self.assertAlmostEqual(nc.band_position("family", 0.8 - 0.05, {"order": 0.7, "family": 0.8}), 0.5)
        self.assertIsNone(nc.band_position("family", None, {"order": 0.7, "family": 0.8}))
        self.assertAlmostEqual(nc.band_position("phylum", 0.25, {"phylum": 0.5}), 0.5)

    def test_optional_tables_and_stability(self):
        nwk, known = build(0.72)
        tree, tgt, stats = run(nwk, known)
        genomes = ["t1", "t2"]
        variants = {"a": {"t1": "family", "t2": "family"}, "b": {"t1": "class", "t2": "genus"}}
        c = nc.build_claims(tree, tgt, stats["explicit"], occupancy={"t1": 0.2, "t2": 0.6}, coassembly={"t1": "x", "t2": "y"}, variants=variants)[0]
        self.assertEqual((c["occupancy"], c["coassemblies"]), (0.6, 2))
        self.assertAlmostEqual(c["stability"], 3 / 4)                  # b/t2 is only genus-novel

    def test_the_gap_names_are_not_established_taxa(self):
        known = {f"a{i}": full("", "Bigyra", "O", "Fb", "Gb", f"Gb a{i}") for i in range(3)}
        known["t"] = ""
        nwk = f"(({','.join(leaf(f'a{i}') for i in range(3))})0.99|RED=0.9:0.1,{leaf('t')})0.9|RED=0.3;"
        tree, tgt, stats = run(nwk, known)
        self.assertEqual(stats["explicit"]["a0"].get("phylum"), None)       # Bigyra_p was named by fill_reference_gaps, not by the database
        self.assertEqual(nc.established_crowns(list(tree.leaf_node_iter()), stats["explicit"], "phylum"), [])


class TestTiers(unittest.TestCase):
    BASE = {"rank": "family", "intruding_refs": 0, "n_refs_join": 6, "depth": 0.95, "support": 0.95, "stability": 1.0, "occupancy": 0.5, "coassemblies": 3, "rel_branch": 0.5}

    def tier(self, **kw):
        return nc.assign_tier({**self.BASE, **kw})

    def test_all_checks_pass_is_high(self):
        self.assertEqual(self.tier()[0], "high")

    def test_one_soft_failure_is_moderate_and_names_the_check(self):
        tier, failed, _ = self.tier(coassemblies=1)
        self.assertEqual(tier, "moderate")
        self.assertTrue(any("coassemblies" in f for f in failed))

    def test_weak_support_is_low(self):
        self.assertEqual(self.tier(support=0.4)[0], "low")

    def test_shallow_join_is_low(self):
        self.assertEqual(self.tier(depth=0.5)[0], "low")

    def test_unknown_depth_cannot_be_high(self):
        self.assertEqual(self.tier(depth=None)[0], "low")

    def test_missing_optional_metrics_are_reported_not_failed(self):
        tier, _, missing = nc.assign_tier({k: v for k, v in self.BASE.items() if k not in ("stability", "occupancy")})
        self.assertEqual(tier, "high")
        self.assertEqual(missing, ["occupancy", "stability"])

    def test_references_inside_the_lineage_or_none_to_compare_with_is_unsupported(self):
        self.assertEqual(self.tier(intruding_refs=2)[0], "unsupported")
        self.assertEqual(self.tier(n_refs_join=0)[0], "unsupported")

    def test_a_single_relative_is_enough_for_a_new_species_but_not_a_new_family(self):
        self.assertEqual(self.tier(n_refs_join=1, rank="species")[0], "high")
        self.assertEqual(self.tier(n_refs_join=1, rank="family")[0], "low")
        self.assertEqual(self.tier(n_refs_join=2, rank="genus")[0], "high")

    def test_long_branches_are_penalised(self):
        self.assertEqual(self.tier(rel_branch=1.2)[0], "moderate")
        self.assertEqual(self.tier(rel_branch=2.0)[0], "low")


class TestCalibration(unittest.TestCase):
    def data(self, n=600, seed=0):
        rng = np.random.default_rng(seed)
        depth, support = rng.uniform(0, 1, n), rng.uniform(0, 1, n)
        p = 1 / (1 + np.exp(-(6 * (depth - 0.6) + 4 * (support - 0.5))))
        y = (rng.uniform(0, 1, n) < p).astype(float)
        return np.c_[depth, support], y

    def test_model_ranks_claims_and_is_roughly_calibrated(self):
        X, y = self.data()
        model = nc.fit_logistic(X, y, l2=0.1)
        p = nc.predict(model, X)
        self.assertGreater(nc.auc(y, p), 0.85)
        table = [r for r in nc.calibration_table(y, p) if r["n"] > 30]
        for r in table:
            self.assertLess(abs(r["mean_predicted"] - r["observed_true"]), 0.12, r)

    def test_missing_features_give_nan_and_are_ignored_in_the_fit(self):
        X, y = self.data()
        X[:5, 0] = np.nan
        model = nc.fit_logistic(X, y)
        self.assertEqual(model["n"], len(y) - 5)
        self.assertTrue(np.isnan(nc.predict(model, X)[:5]).all())

    def test_weights_pull_the_fit_towards_the_heavy_rows(self):
        rng = np.random.default_rng(1)
        x = rng.uniform(0, 1, (400, 1))
        y = np.r_[np.ones(200), np.zeros(200)]                 # first half true, second half false, same feature distribution
        light = nc.fit_logistic(x, y, weights=np.r_[np.ones(200), np.full(200, 5.0)])
        heavy = nc.fit_logistic(x, y, weights=np.r_[np.full(200, 5.0), np.ones(200)])
        self.assertLess(nc.predict(light, np.array([[0.5]]))[0], 0.5)
        self.assertGreater(nc.predict(heavy, np.array([[0.5]]))[0], 0.5)

    def test_auc_edge_cases(self):
        self.assertEqual(nc.auc([0, 1], [0.1, 0.9]), 1.0)
        self.assertTrue(np.isnan(nc.auc([1, 1], [0.1, 0.9])))


if __name__ == "__main__":
    unittest.main()
