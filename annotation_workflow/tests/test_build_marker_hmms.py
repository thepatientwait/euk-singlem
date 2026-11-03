import gzip
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import build_marker_hmms as bh  # noqa: E402

BUSCO_BIN = Path(__file__).resolve().parents[2] / "metapackage_workflow" / ".pixi" / "envs" / "busco" / "bin"
MAFFT = shutil.which("mafft") or (str(BUSCO_BIN / "mafft") if (BUSCO_BIN / "mafft").exists() else None)
HMMBUILD = shutil.which("hmmbuild") or (str(BUSCO_BIN / "hmmbuild") if (BUSCO_BIN / "hmmbuild").exists() else None)

BASE = "MKVLAAGGTRSEQDLLPQWERTYIPASDFGHKLCVNMACDEFGHIKLMNPQRSTVWYKKLLAAGG"
SEQS = {"og1": [BASE, BASE.replace("A", "S", 3), BASE.replace("K", "R", 4), BASE[:-6] + "TTTTTT", BASE.replace("L", "I", 5), BASE.replace("G", "A", 3)],
        "og2": [BASE, BASE.replace("A", "S", 3)]}


def write_inputs(tmp):
    fasta = tmp / "seqs.faa"
    with open(fasta, "w") as h:
        for og, seqs in SEQS.items():
            for i, s in enumerate(seqs):
                h.write(f">{i}_0:g{i}|{og}\n{s}*\n")
        h.write(">1_0:other|og9\nMKV\n")
    (tmp / "markers.txt").write_text("og1\nog2\nog3\n")
    with gzip.open(tmp / "ogs.tab.gz", "wt") as h:
        h.write("og1\t2759\tHeat shock protein\nog2\t2759\tKinase\nog9\t2759\tIrrelevant\n")
    return fasta


class TestParts(unittest.TestCase):
    def test_grouping_and_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fasta = write_inputs(tmp)
            groups = bh.group_sequences(fasta, ["og1", "og2", "og3"])
            self.assertEqual({k: len(v) for k, v in groups.items()}, {"og1": 6, "og2": 2})
            self.assertEqual(bh.og_names(tmp / "ogs.tab.gz", ["og1", "og2"]), {"og1": "Heat shock protein", "og2": "Kinase"})
            self.assertEqual(bh.read_markers(tmp / "markers.txt"), ["og1", "og2", "og3"])


@unittest.skipUnless(MAFFT and HMMBUILD, "needs mafft and hmmbuild")
class TestBuild(unittest.TestCase):
    def test_hmms_and_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fasta = write_inputs(tmp)
            built, skipped = bh.run(bh.read_markers(tmp / "markers.txt"), fasta, tmp / "ogs.tab.gz", tmp / "out", min_seqs=5, threads=2,
                                    mafft=MAFFT, hmmbuild=HMMBUILD)
            self.assertEqual(built, ["og1"])
            self.assertEqual({m for m, _, _ in skipped}, {"og2", "og3"})
            hmm = (tmp / "out" / "hmms" / "og1.hmm").read_text()
            self.assertIn("NAME  og1", hmm)
            self.assertIn("LENG", hmm)
            self.assertEqual((tmp / "out" / "markers_with_hmm.txt").read_text(), "og1\n")
            self.assertEqual((tmp / "out" / "gene_names.tsv").read_text().split("\t")[:2], ["og1", "Heat shock protein"])
            self.assertIn("too few sequences", (tmp / "out" / "skipped.tsv").read_text())


if __name__ == "__main__":
    unittest.main()
