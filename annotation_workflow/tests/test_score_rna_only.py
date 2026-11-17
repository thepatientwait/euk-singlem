import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rnaseq_truth as rna  # noqa: E402
import score_rna_only as sro  # noqa: E402
from test_benchmark_compare import PRED  # noqa: E402

JUNCTIONS = [{"contig": "c1", "start": 201, "end": 299, "strand": "+"}, {"contig": "c1", "start": 401, "end": 599, "strand": "+"},
             {"contig": "c1", "start": 2201, "end": 2299, "strand": "-"}]


class TestRnaOnly(unittest.TestCase):
    def test_same_genome_wide_numbers_as_compare_models(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "pred.gff").write_text(PRED)
            rna.write_tsv([{**j, "reads": 5, "runs": 2} for j in JUNCTIONS], tmp / "j.tsv", rna.JUNCTION_COLUMNS)
            sro.main([str(tmp / "pred.gff"), str(tmp / "j.tsv"), "--tool", "toy", "--out-summary", str(tmp / "s.tsv"), "--out-per-og", str(tmp / "o.tsv"),
                      "--out-per-model", str(tmp / "m.tsv")])
            with open(tmp / "s.tsv") as handle:
                s = list(csv.DictReader(handle, delimiter="\t"))[0]
            # the same toy as test_benchmark_compare.TestRnaTruth: 4 predicted introns, 2 confirmed; 3 truth junctions, 2 recovered
            self.assertEqual((s["gw_pred_introns"], s["gw_intron_precision"], s["gw_truth_junctions"], s["gw_junction_recall"]), ("4", "0.5", "3", "0.6667"))
            self.assertEqual((s["reference_markers"], s["found"], s["predicted_models"]), ("0", "0", "3"))
            self.assertEqual(len((tmp / "o.tsv").read_text().splitlines()), 1)              # header only
            self.assertEqual(len((tmp / "m.tsv").read_text().splitlines()), 1)


if __name__ == "__main__":
    unittest.main()
