import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import check_run as cr  # noqa: E402

GENOMES = ("group\tgenome_acc\tgenome_path\tphylum\ttax_status\trefset\n"
           "fungi\tg1\t/x/g1.fa\tAscomycota\tcomplete\tascomycota\nfungi\tg2\t/x/g2.fa\tAscomycota\tcomplete\tascomycota\n")


def build(root: Path):
    ann = root / "outputs" / "annotation"
    (ann / "markers" / "refsets").mkdir(parents=True)
    (ann / "genomes.tsv").write_text(GENOMES)
    (ann / "markers" / "candidates.tsv").write_text("og\tclades\tspecies\nA\tFungi\t5\n")
    (ann / "markers" / "refsets" / "ascomycota.faa").write_text(">g|A\nMK\n")
    (ann / "qc").mkdir()
    (ann / "qc" / "genome_stats.tsv").write_text(
        "group\tgenome_acc\tphylum\trefset\ttax_status\tbusco_n\tbusco_complete\n"
        "fungi\tg1\tA\ta\tc\t129\t100\nfungi\tg2\tA\ta\tc\t\t\n")
    return ann


class TestCheck(unittest.TestCase):
    def test_good_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            report = cr.Report()
            cr.check(build(Path(tmp)), {}, report)
        self.assertEqual(report.problems, [])
        self.assertIn("fungi", "\n".join(report.lines))
        self.assertIn("77.5%", "\n".join(report.lines))

    def test_missing_qc_is_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            ann = build(Path(tmp))
            (ann / "qc" / "genome_stats.tsv").unlink()
            report = cr.Report()
            cr.check(ann, {}, report)
        self.assertIn("qc/genome_stats.tsv is missing", " | ".join(report.problems))


if __name__ == "__main__":
    unittest.main()
