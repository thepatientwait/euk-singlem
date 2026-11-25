"""measure_genetic_code: a code wins only when it beats every other code by the margin and the score is not noise."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import measure_genetic_code as mg  # noqa: E402


class TestWinningCode(unittest.TestCase):
    def test_a_ciliate_gains_with_its_own_code_only(self):
        self.assertEqual(mg.winning_code({1: 24000, 6: 34000, 10: 24100}), 6)

    def test_a_chance_gain_lifts_both_candidates(self):
        self.assertEqual(mg.winning_code({1: 6000, 6: 6600, 10: 6500}), 1)

    def test_a_low_score_is_noise(self):
        self.assertEqual(mg.winning_code({1: 2000, 6: 4000, 10: 2000}), 1)


if __name__ == "__main__":
    unittest.main()
