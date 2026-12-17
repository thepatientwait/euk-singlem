"""Foreign proteins (contamination/foreign_proteins.py) and leaving them out of the proteomes."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'contamination'))

from foreign_proteins import best_foreign, drop_reversed

GROUP = {'a1': 'A', 'a2': 'A', 'b1': 'B', 'b2': 'B', 'c1': 'C', 'd1': 'D'}


class TestForeign(unittest.TestCase):
    def test_source_must_beat_the_own_group(self):
        foreign = [('b1', 99.0, 200, 400.0), ('b2', 90.0, 200, 380.0)]
        self.assertEqual(best_foreign('a1', foreign, GROUP), {'group': 'B', 'dataset': 'b1', 'support': 2})
        self.assertIsNone(best_foreign('a1', foreign + [('a2', 98.0, 200, 390.0)], GROUP))
        self.assertIsNone(best_foreign('a1', [('a1', 100.0, 200, 420.0)], GROUP))

    def test_low_identity_and_conserved_genes_are_kept(self):
        self.assertIsNone(best_foreign('a1', [('b1', 69.0, 200, 300.0)], GROUP))
        self.assertIsNone(best_foreign('a1', [(d, 90.0, 200, 300.0) for d in ('b1', 'c1', 'd1')], GROUP))

    def test_contamination_of_the_other_side_is_not_ours(self):
        # b1 holds many A proteins; a1's one match in B is b1, so a1's copy is its own
        found = {('b1', f'p{i}'): {'group': 'A', 'dataset': 'a1', 'support': 2} for i in range(20)}
        ours  = {('a1', 'q'): {'group': 'B', 'dataset': 'b1', 'support': 1}}
        self.assertEqual(set(drop_reversed(found | ours, GROUP)), set(found))


if __name__ == '__main__':
    unittest.main()
