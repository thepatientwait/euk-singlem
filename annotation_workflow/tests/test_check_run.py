import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import check_run as cr  # noqa: E402

GENOMES = ("group\tgenome_acc\tgenome_path\tphylum\ttax_status\trefset\n"
           "fungi\tg1\t/x/g1.fa\tAscomycota\tcomplete\tascomycota\nfungi\tg2\t/x/g2.fa\tAscomycota\tcomplete\tascomycota\n")
CURVE = ("rank\tmarker\tgain\tnewly_at_target\tat_target\tat_target_fraction\tmean_markers_per_genome\n"
         "1\tm1\t2.0\t0\t0\t0.0\t1.0\n2\tm2\t2.0\t2\t2\t1.0\t2.0\n")


def build(root: Path, with_runs=True, with_selection=True):
    ann = root / "outputs" / "annotation"
    (ann / "markers" / "refsets").mkdir(parents=True)
    (ann / "genomes.tsv").write_text(GENOMES)
    (ann / "markers" / "candidates.tsv").write_text("og\tclades\tspecies\nA\tFungi\t5\n")
    (ann / "markers" / "refsets" / "ascomycota.faa").write_text(">g|A\nMK\n")
    if with_runs:
        for acc in ("g1", "g2"):
            run = ann / "orthodb" / "fungi" / acc
            (run / "run_orthodb").mkdir(parents=True)
            (run / "run_orthodb" / "full_table.tsv").write_text("# x\n# Busco id\tStatus\nA\tComplete\n")
            (run / "summary.json").write_text(json.dumps({"markers_searched": 10, "complete": 8, "duplicated": 1, "fragmented": 1, "missing": 0}))
    (ann / "qc").mkdir()
    (ann / "qc" / "genome_stats.tsv").write_text(
        "group\tgenome_acc\tphylum\trefset\ttax_status\tbusco_n\tbusco_complete\torthodb_n\torthodb_complete\n"
        "fungi\tg1\tA\ta\tc\t129\t100\t10\t8\nfungi\tg2\tA\ta\tc\t\t\t10\t9\n")
    if with_selection:
        (ann / "selection").mkdir()
        for kind in ("orthodb", "busco"):
            (ann / "selection" / f"{kind}_order.tsv").write_text(CURVE)
        (ann / "export").mkdir()
        for name in ("orthodb_markers.txt", "busco_markers.txt"):
            (ann / "export" / name).write_text("m1\nm2\n")
    return ann


class TestCheck(unittest.TestCase):
    def run_check(self, **kw):
        with tempfile.TemporaryDirectory() as tmp:
            ann = build(Path(tmp), **kw)
            report = cr.Report()
            cr.check(ann, {}, report)
            return report

    def test_good_run(self):
        report = self.run_check()
        self.assertEqual(report.problems, [])
        text = "\n".join(report.lines)
        self.assertIn("placement runs: 2 present, 0 missing", text)
        self.assertIn("complete  80.0%", text)
        self.assertIn("100.0% of genomes at target", text)

    def test_missing_runs_and_selection_are_reported(self):
        report = self.run_check(with_runs=False, with_selection=False)
        joined = " | ".join(report.problems)
        self.assertIn("no placement run", joined)
        self.assertIn("selection/orthodb_order.tsv is missing", joined)
        self.assertIn("export/orthodb_markers.txt is missing", joined)

    def test_a_group_without_any_complete_marker_is_a_problem(self):
        with tempfile.TemporaryDirectory() as tmp:
            ann = build(Path(tmp))
            for acc in ("g1", "g2"):
                (ann / "orthodb" / "fungi" / acc / "summary.json").write_text(
                    json.dumps({"markers_searched": 10, "complete": 0, "duplicated": 0, "fragmented": 0, "missing": 10}))
            report = cr.Report()
            cr.check(ann, {}, report)
            self.assertTrue(any("no Complete marker" in p for p in report.problems))


if __name__ == "__main__":
    unittest.main()
