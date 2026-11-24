"""select_phase2_genomes: in-scope phyla stay, skipped phyla keep one representative per family, the include list adds genomes."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import select_phase2_genomes as sel  # noqa: E402


def row(acc, phylum, family, size, n50=50000, cls="c", reference=False, species="", taxid=""):
    return {"acc": acc, "phylum": phylum, "family": family, "class": cls, "size_bp": size, "n50": n50,
            "reference": reference, "species": species or f"sp {acc}", "taxid": taxid}


ROWS = [row("F1", "Ascomycota", "f1", 3e7), row("F2", "Ascomycota", "f1", 4e7),
        row("A1", "Chordata", "fa", 9e8), row("A2", "Chordata", "fa", 5e8), row("A3", "Chordata", "fa", 3e8, n50=1000),
        row("B1", "Arthropoda", "fb", 2e8), row("B2", "Arthropoda", "fb", 1e8), row("N1", "Chordata", "", 1e8)]
SKIP = {"Chordata", "Arthropoda"}


class TestSelect(unittest.TestCase):
    def test_in_scope_all_kept_and_one_rep_per_family(self):
        keep, reps = sel.select(ROWS, SKIP, "family", set(), set(), 20000)
        self.assertEqual(keep, {"F1", "F2"})
        self.assertEqual(reps, {"A2", "B2"})          # smallest assembly with a good N50 (A3 has a poor one); N1 has no family

    def test_done_genome_wins(self):
        _, reps = sel.select(ROWS, SKIP, "family", {"A1"}, set(), 20000)
        self.assertIn("A1", reps)
        self.assertNotIn("A2", reps)

    def test_failed_qc_falls_back_to_the_next_candidate(self):
        _, reps = sel.select(ROWS, SKIP, "family", set(), {"A2"}, 20000)
        self.assertIn("A1", reps)                      # A2 failed QC; A3 has a poor N50, so A1 is next
        _, none = sel.select([row("X1", "Chordata", "fx", 1e8)], SKIP, "family", set(), {"X1"}, 20000)
        self.assertEqual(none, set())                  # every genome failed: no representative rather than a failed one

    def test_partial_assembly_is_not_a_representative(self):
        rows = [row("D1", "Arthropoda", "fd", 4e6), row("D2", "Arthropoda", "fd", 1.4e8), row("D3", "Arthropoda", "fd", 1.6e8)]
        _, reps = sel.select(rows, SKIP, "family", set(), set(), 20000)
        self.assertEqual(reps, {"D2"})                 # 4 Mb is < 25 % of the 140 Mb median
        _, reps = sel.select(rows, SKIP, "family", {"D1"}, set(), 20000)
        self.assertEqual(reps, {"D1"})                 # but a small genome that passed QC is genuinely small

    def test_reference_genome_beats_a_smaller_one(self):
        rows = [row("R1", "Chordata", "fr", 9e8, reference=True), row("R2", "Chordata", "fr", 8e8)]
        _, reps = sel.select(rows, SKIP, "family", set(), set(), 20000)
        self.assertEqual(reps, {"R1"})

    def test_no_size_cap(self):
        _, reps = sel.select([row("H1", "Chordata", "fh", 3.1e9)], SKIP, "family", set(), set(), 20000)
        self.assertEqual(reps, {"H1"})

    def test_class_rank(self):
        rows = [row("A1", "Chordata", "fa", 3e8, cls="x"), row("A2", "Chordata", "fb", 2e8, cls="x")]
        _, reps = sel.select(rows, {"Chordata"}, "class", set(), set(), 0)
        self.assertEqual(reps, {"A2"})


class TestInclude(unittest.TestCase):
    ROWS = [row("GCF_1", "Chordata", "bovidae", 2.7e9, reference=True, species="Bos taurus", taxid="9913"),
            row("GCA_2", "Chordata", "bovidae", 2.6e9, species="Bos taurus", taxid="9913"),
            row("GCA_3", "Chordata", "hominidae", 3.1e9, species="Homo sapiens", taxid="9606")]

    def test_accession_taxid_and_name(self):
        picked, unmatched = sel.included(self.ROWS, ["GCA_2", "9606", "bos taurus", "Nope nope"], set(), set(), 20000)
        self.assertEqual(picked, {"GCA_2", "GCA_3", "GCF_1"})   # the name picks the reference genome of the species
        self.assertEqual(unmatched, ["Nope nope"])

    def test_read_include_skips_comments_and_blanks(self):
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as handle:
            handle.write("# model animals\nBos taurus\n\n9606  # human\n")
        self.assertEqual(sel.read_include(handle.name), ["Bos taurus", "9606"])
        self.assertEqual(sel.read_include(None), [])


if __name__ == "__main__":
    unittest.main()
