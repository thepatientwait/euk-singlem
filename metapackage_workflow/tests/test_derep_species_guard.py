"""The species guard of dereplicate_genomes: every species keeps a representative after ANI clustering."""
import builtins
import sys
import tempfile
import types
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"
sys.path.insert(0, str(SCRIPTS))
builtins.snakemake = types.SimpleNamespace()
import dereplicate_genomes as dg  # noqa: E402


def path(acc):
    return f"outputs/derep/marker_cds/fungi/{acc}.fasta.gz"


def cluster(rep, *members):
    return path(rep), [path(m) for m in (rep, *members)]


QUALITY = {"A1": 90.0, "A2": 99.0, "A3": 80.0, "B1": 70.0, "B2": 85.0, "C1": 60.0, "U1": 95.0}
SPECIES = {"A1": "Sp a", "A2": "Sp a", "A3": "Sp a", "B1": "Sp b", "B2": "Sp b", "C1": "Sp c"}


class TestSpeciesGuard(unittest.TestCase):
    def test_single_species_cluster_is_unchanged(self):
        clusters = [cluster("A2", "A1", "A3")]
        new, added = dg.apply_species_guard(clusters, SPECIES, QUALITY)
        self.assertEqual(new, clusters)
        self.assertEqual(added, [])

    def test_second_species_gets_its_best_member_as_representative(self):
        new, added = dg.apply_species_guard([cluster("A2", "A1", "B1", "B2")], SPECIES, QUALITY)
        reps = {rep: [dg._acc_of(m) for m in members] for rep, members in new}
        self.assertEqual(reps[path("A2")], ["A2", "A1"])
        self.assertEqual(reps[path("B2")], ["B1", "B2"])
        self.assertEqual(added, [("B2", "Sp b", "A2", 2)])

    def test_every_species_in_a_cluster_is_represented(self):
        new, added = dg.apply_species_guard([cluster("A2", "A1", "B1", "C1")], SPECIES, QUALITY)
        self.assertEqual({dg._acc_of(r) for r, _ in new}, {"A2", "B1", "C1"})
        self.assertEqual(sorted(a[1] for a in added), ["Sp b", "Sp c"])

    def test_every_member_stays_in_exactly_one_cluster(self):
        clusters = [cluster("A2", "A1", "B1", "B2", "C1", "U1")]
        new, _ = dg.apply_species_guard(clusters, SPECIES, QUALITY)
        members = [m for _, ms in new for m in ms]
        self.assertEqual(sorted(members), sorted(clusters[0][1]))

    def test_unlabelled_genomes_stay_with_the_galah_representative(self):
        new, added = dg.apply_species_guard([cluster("A2", "U1", "B1")], SPECIES, QUALITY)
        reps = {rep: [dg._acc_of(m) for m in members] for rep, members in new}
        self.assertEqual(reps[path("A2")], ["A2", "U1"])
        self.assertEqual(len(added), 1)

    def test_unlabelled_representative_does_not_hide_labelled_species(self):
        new, added = dg.apply_species_guard([cluster("U1", "A1", "B1")], SPECIES, QUALITY)
        self.assertEqual({dg._acc_of(r) for r, _ in new}, {"U1", "A1", "B1"})

    def test_ties_resolve_by_accession(self):
        new, added = dg.apply_species_guard([cluster("A2", "B1", "B2")], SPECIES, {"A2": 1, "B1": 5, "B2": 5})
        self.assertEqual(added[0][0], "B1")

    def test_reading_the_inputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "tax.tsv").write_text("acc\tspecies\ttax_status\nA1\tSp a\tcomplete\nX1\t\tpartial\nX2\tNA\tpartial\n")
            (tmp / "q.tsv").write_text("Name\tCompleteness_General\tContamination\nA1.fasta\t90\t2\nA2\t80\t0\n")
            (tmp / "c.tsv").write_text(f"{path('A1')}\t{path('A1')}\n{path('A1')}\t{path('A2')}\n")
            self.assertEqual(dg._read_species(tmp / "tax.tsv"), {"A1": "Sp a"})
            self.assertEqual(dg._read_quality(tmp / "q.tsv"), {"A1": 80.0, "A2": 80.0})
            self.assertEqual(dg._read_clusters(tmp / "c.tsv"), [(path("A1"), [path("A1"), path("A2")])])
            dg._write_clusters(dg._read_clusters(tmp / "c.tsv"), tmp / "out.tsv")
            self.assertEqual((tmp / "out.tsv").read_text(), (tmp / "c.tsv").read_text())


if __name__ == "__main__":
    unittest.main()
