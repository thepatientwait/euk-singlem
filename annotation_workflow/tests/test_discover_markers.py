import csv
import io
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import discover_markers as dm  # noqa: E402
import og_candidates as oc  # noqa: E402

AUGUSTUS = """##gff-version 3
# This output was generated with AUGUSTUS (version 3.5.0).
# start gene g1
c1\tAUGUSTUS\tgene\t1\t300\t.\t+\t.\tID=g1
# protein sequence = [MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKR
# KIYALPK*]
# end gene g1
###
# start gene g2
# protein sequence = [MSHORT]
# end gene g2
# start gene g3
# protein sequence = [MAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA]
# end gene g3
"""


class TestAugustusProteins(unittest.TestCase):
    def test_multi_line_protein_stop_removed_and_short_dropped(self):
        got = list(dm.augustus_proteins(io.StringIO(AUGUSTUS), "G1", min_length=30))
        self.assertEqual([n for n, _ in got], ["G1|g1", "G1|g3"])
        self.assertTrue(got[0][1].startswith("MKTAYIAKQRQISFVKSHFS"))
        self.assertTrue(got[0][1].endswith("KVKALPDAQFEVVHSLAKWKRKIYALPK"))
        self.assertNotIn("*", got[0][1])

    def test_min_length(self):
        self.assertEqual(len(list(dm.augustus_proteins(io.StringIO(AUGUSTUS), "G1", min_length=1))), 3)


def hit(query, og, bits, evalue=1e-20, qlen=300, qstart=1, qend=290):
    return (query, f"gene{query}|{og}", str(qlen), "310", str(qstart), str(qend), "1", "290", str(bits), str(evalue))


class TestAssign(unittest.TestCase):
    def test_best_hit_decides_and_cutoffs_apply(self):
        hits = [hit("p1", "1at2759", 200), hit("p1", "2at2759", 250),                   # best hit wins
                hit("p2", "3at2759", 40),                                              # bitscore too low
                hit("p3", "4at2759", 150, qstart=1, qend=100),                         # covers a third of the protein
                hit("p4", "5at2759", 150, evalue=1e-2)]                                 # e-value too high
        got = dm.best_assignments(hits)
        self.assertEqual(set(got), {"p1"})
        self.assertEqual(got["p1"][0], "2at2759")

    def test_copies_and_stats_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "hits.tsv").write_text("\n".join("\t".join(h) for h in [hit("p1", "1at2759", 200), hit("p2", "1at2759", 190), hit("p3", "2at2759", 180)]) + "\n")
            (tmp / "p.faa").write_text(">p1\nMK\n>p2\nMK\n>p3\nMK\n>p4\nMK\n")
            dm.main(["assign", str(tmp / "hits.tsv"), str(tmp / "p.faa"), str(tmp / "a.tsv"), "--stats", str(tmp / "s.tsv")])
            self.assertEqual(dm.read_copies(tmp / "a.tsv"), Counter({"1at2759": 2, "2at2759": 1}))
            stats = next(csv.DictReader(open(tmp / "s.tsv"), delimiter="\t"))
            self.assertEqual((stats["proteins"], stats["assigned"], stats["ogs"], stats["single_copy_ogs"]), ("4", "3", "2", "1"))


REFSETS = {"fungi": ["Eukaryota", "Fungi"], "chlorophyta": ["Eukaryota", "Chlorophyta"], "other": ["Eukaryota"]}
ORDER = ["Eukaryota", "Fungi", "Chlorophyta"]


def world(n_families=10):
    """Ten fungal families with three genera each, and two chlorophyte families with two genera."""
    panel, copies = [], {}
    for f in range(n_families):
        for g in range(3):
            acc = f"F{f}G{g}"
            panel.append({"genome_acc": acc, "family": f"Fam{f}", "genus": f"g{g}", "refset": "fungi"})
            c = {"core": 1, "multi": 2 if (f + g) % 2 else 1, "rare": 1 if (f, g) == (0, 0) else 0}
            c["patchy"] = 0 if (g == 2 and f < 4) else 1                    # absent in the third genus of 4 families: presence 26/30, conservation < 0.9
            c["consistent"] = 0 if f in (7, 8, 9) else 1                    # absent from 3 WHOLE families: presence 21/30 = 0.7, conservation untouched
            copies[acc] = {og: n for og, n in c.items() if n}
    for f in range(2):
        for g in range(2):
            acc = f"C{f}G{g}"
            panel.append({"genome_acc": acc, "family": f"Chl{f}", "genus": f"c{g}", "refset": "chlorophyta"})
            copies[acc] = {"core": 1}
    return panel, copies


class TestCandidates(unittest.TestCase):
    def run_scoring(self, **kw):
        panel, copies = world()
        return dm.score_candidates(panel, copies, REFSETS, ORDER, **kw)

    def test_core_and_the_rejections(self):
        chosen, stats = self.run_scoring(min_genomes=4)
        self.assertEqual(set(chosen["core"]), {"Eukaryota", "Fungi", "Chlorophyta"})
        self.assertNotIn("multi", chosen)                                  # a quarter of the genomes have two copies
        self.assertNotIn("rare", chosen)                                   # present in 1 of 30
        self.assertIn("patchy", chosen)                                    # conservation 0.867 is reported, not a filter by default
        self.assertNotIn("consistent", chosen)                             # presence 0.7 < 0.8
        core = stats["Fungi"]["core"]
        self.assertEqual((core["presence"], core["single_share"], core["family_presence"], core["conservation"], core["genomes"]), (1.0, 1.0, 1.0, 1.0, 30))

    def test_conservation_can_still_filter_when_asked(self):
        chosen, _ = self.run_scoring(min_genomes=4, min_conservation=0.9)
        self.assertNotIn("patchy", chosen)
        self.assertIn("core", chosen)

    def test_conservation_does_not_change_the_ranking(self):
        panel, copies = world()
        chosen, stats = dm.score_candidates(panel, copies, REFSETS, ORDER, min_genomes=4, per_clade=2)
        self.assertEqual(set(stats["Fungi"]), {"core", "patchy"})           # ranked by presence x single_share (1.0 vs 0.87): patchy is second although conservation is lower
        self.assertLess(stats["Fungi"]["patchy"]["conservation"], 1.0)

    def test_conservation_values(self):
        _, stats = self.run_scoring(min_genomes=4, min_conservation=0.0, min_presence=0.5, min_single=0.0, min_conservation_families=5)
        patchy = stats["Fungi"]["patchy"]
        self.assertAlmostEqual(patchy["presence"], 26 / 30, places=3)
        self.assertAlmostEqual(patchy["conservation"], (6 * 1.0 + 4 * (2 / 3)) / 10, places=3)      # 6 families carry it in all 3 genera, 4 in 2 of 3
        self.assertEqual(patchy["family_presence"], 1.0)
        consistent = stats["Fungi"]["consistent"]
        self.assertEqual((consistent["family_presence"], consistent["conservation"]), (0.7, 1.0))     # absent whole families do not lower conservation

    def test_conservation_is_not_measured_with_too_few_families(self):
        chosen, stats = self.run_scoring(min_genomes=4, min_conservation_families=20, min_conservation=0.99)
        self.assertIn("patchy", chosen)                                    # not measured, so a filter cannot reject it
        self.assertIsNone(stats["Fungi"]["patchy"]["conservation"])

    def test_presence_threshold_is_inclusive(self):
        chosen, _ = self.run_scoring(min_genomes=4, min_presence=0.7)
        self.assertIn("consistent", chosen)

    def test_clades_with_few_genomes_are_skipped(self):
        chosen, stats = self.run_scoring(min_genomes=8)
        self.assertEqual(set(chosen["core"]), {"Eukaryota", "Fungi"})      # only 4 chlorophyte genomes
        self.assertEqual(stats.get("Chlorophyta"), None)

    def test_per_clade_limit_and_genomes_without_a_table(self):
        panel, copies = world()
        copies.pop("F0G0")
        chosen, stats = dm.score_candidates(panel, copies, REFSETS, ORDER, min_genomes=4, per_clade=1)
        self.assertEqual([og for og, c in chosen.items() if "Fungi" in c], ["core"])
        self.assertEqual(stats["Fungi"]["core"]["genomes"], 29)

    def test_table_has_the_numbers_of_every_clade_for_a_chosen_og(self):
        panel, copies = world()
        chosen, stats = dm.score_candidates(panel, copies, REFSETS, ORDER, min_genomes=4)
        self.assertEqual(chosen["patchy"], ["Fungi"])                               # chosen for Fungi only (Chlorophyta has no such OG)
        self.assertEqual(stats["Eukaryota"]["patchy"]["genomes"], 34)               # but its numbers are there for the whole of Eukaryota
        self.assertAlmostEqual(stats["Eukaryota"]["patchy"]["presence"], 26 / 34, places=3)
        self.assertNotIn("rare", stats["Fungi"])                                    # an OG chosen nowhere is not listed
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "c.tsv"
            dm.write_candidates(path, chosen, stats, ORDER, Counter())
            row = next(r for r in csv.DictReader(open(path), delimiter="\t") if r["og"] == "patchy")
            self.assertEqual(row["Eukaryota_presence"], "0.765")                    # no blank cells for a clade it was not chosen for
            self.assertEqual(row["clades"], "Fungi")

    def test_output_is_readable_by_the_reference_step(self):
        panel, copies = world()
        chosen, stats = dm.score_candidates(panel, copies, REFSETS, ORDER, min_genomes=4)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "candidates.tsv"
            dm.write_candidates(path, chosen, stats, ORDER, Counter(og for t in copies.values() for og in t))
            rows = list(csv.reader(open(path), delimiter="\t"))
            self.assertEqual(rows[0][:3], ["og", "clades", "species"])
            self.assertIn("Fungi_conservation", rows[0])
            (Path(tmp) / "refs.faa").write_text(">g1|core\nMK\n>g2|core\nML\n>g3|multi\nMM\n")
            out = oc.split_refsets(Path(tmp) / "refs.faa", path, {"fungi": ["Fungi"], "chl": ["Chlorophyta"]}, Path(tmp) / "split")
            self.assertEqual(out["fungi"], (2, 2))                         # two candidate OGs (core, patchy); the two reference sequences given belong to core
            self.assertEqual(out["chl"], (1, 2))                           # core only

    def test_cli(self):
        panel, copies = world()
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            with open(tmp / "panel.tsv", "w", newline="") as h:
                w = csv.DictWriter(h, fieldnames=list(panel[0]), delimiter="\t")
                w.writeheader(); w.writerows(panel)
            for acc, table in copies.items():
                (tmp / acc).mkdir()
                (tmp / acc / "og_assign.tsv").write_text("protein\tog\tbitscore\tqcov\n" + "".join(f"{acc}|{og}_{i}\t{og}\t100\t0.9\n" for og, n in table.items() for i in range(n)))
                (tmp / acc / "assign_stats.tsv").write_text("proteins\tassigned\togs\tsingle_copy_ogs\n100\t60\t%d\t%d\n" % (len(table), sum(1 for n in table.values() if n == 1)))
            dm.main(["candidates", str(tmp / "panel.tsv"), str(tmp), str(tmp / "c.tsv"), "--refset", "fungi=Eukaryota,Fungi", "--refset", "chlorophyta=Eukaryota,Chlorophyta",
                     "--refset", "other=Eukaryota", "--min-genomes", "4", "--summary", str(tmp / "s.txt")])
            rows = list(csv.DictReader(open(tmp / "c.tsv"), delimiter="\t"))
            self.assertEqual([r["og"] for r in rows], ["core", "patchy"])
            text = (tmp / "s.txt").read_text()
            self.assertIn(">=0.9", text)
            self.assertIn("predicted proteins 3,400, with an OrthoDB OG 2,040 (60.0 %)", text)
            self.assertIn("Fungi", text)


if __name__ == "__main__":
    unittest.main()
