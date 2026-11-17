import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import subsample_fasta as sf  # noqa: E402


class TestSubsample(unittest.TestCase):
    def test_even_spread_and_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "in.faa").write_text("".join(f">r{i}\nMKV\nAAA\n" for i in range(100)))
            for n in (1, 10, 33, 100):
                self.assertEqual(sf.subsample(tmp / "in.faa", tmp / "out.faa", n), n)
            kept = [l[1:].strip() for l in (tmp / "out.faa").read_text().splitlines() if l.startswith(">")]
            self.assertEqual(len(kept), 100)
            sf.subsample(tmp / "in.faa", tmp / "out.faa", 10)
            idx = [int(l[2:]) for l in (tmp / "out.faa").read_text().splitlines() if l.startswith(">")]
            self.assertTrue(all(b - a == 10 for a, b in zip(idx, idx[1:])))               # every 10th record
            self.assertEqual(sf.subsample(tmp / "in.faa", tmp / "out.faa", 500), 100)    # more than there are: everything
            self.assertIn("AAA", (tmp / "out.faa").read_text())                           # multi-line records stay whole


if __name__ == "__main__":
    unittest.main()
