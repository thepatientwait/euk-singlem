"""select_phase2_genomes: in-scope phyla stay, skipped phyla keep one representative per family."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import select_phase2_genomes as sel  # noqa: E402


def row(acc, phylum, family, size, n50=50000, cls="c"):
    return {"acc": acc, "phylum": phylum, "family": family, "class": cls, "size_bp": size, "n50": n50}


ROWS = [row("F1", "Ascomycota", "f1", 3e7), row("F2", "Ascomycota", "f1", 4e7),
        row("A1", "Chordata", "fa", 9e8), row("A2", "Chordata", "fa", 5e8), row("A3", "Chordata", "fa", 1e8, n50=1000),
        row("B1", "Arthropoda", "fb", 2e8), row("B2", "Arthropoda", "fb", 1e8), row("N1", "Chordata", "", 1e8)]


class TestSelect(unittest.TestCase):
    def test_in_scope_all_kept_and_one_rep_per_family(self):
        keep, reps = sel.select(ROWS, {"Chordata", "Arthropoda"}, "family", set(), 20000)
        self.assertEqual(keep, {"F1", "F2"})
        self.assertEqual(reps, {"A2", "B2"})          # smallest assembly with a good N50 (A3 has a poor one); N1 has no family

    def test_done_genome_wins(self):
        _, reps = sel.select(ROWS, {"Chordata", "Arthropoda"}, "family", {"A1"}, 20000)
        self.assertIn("A1", reps)
        self.assertNotIn("A2", reps)

    def test_all_poor_n50_falls_back_to_smallest(self):
        _, reps = sel.select(ROWS, {"Chordata"}, "family", set(), 1e9)
        self.assertEqual(reps, {"A3"})

    def test_family_above_the_size_cap_gets_no_representative(self):
        _, reps = sel.select(ROWS, {"Chordata", "Arthropoda"}, "family", set(), 20000, max_mb=150)
        self.assertEqual(reps, {"A3", "B2"})           # the cap removes A1 / A2; A3 (100 Mb, poor N50) is the only fit left
        _, none = sel.select(ROWS, {"Chordata", "Arthropoda"}, "family", set(), 20000, max_mb=50)
        self.assertEqual(none, set())

    def test_class_rank(self):
        rows = [row("A1", "Chordata", "fa", 3e8, cls="x"), row("A2", "Chordata", "fb", 2e8, cls="x")]
        _, reps = sel.select(rows, {"Chordata"}, "class", set(), 0)
        self.assertEqual(reps, {"A2"})


if __name__ == "__main__":
    unittest.main()
