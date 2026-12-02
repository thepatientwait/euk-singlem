"""Grouping and picking of discovery species."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))

from discovery_lib import group_of, lineage, pick_group


# a toy taxonomy: Eukaryota (2759) > phylum P > classes C1, C2 > orders O1, O2, O3 > species; and an unranked clade X
PARENT = {'2759': '1', 'P': '2759', 'C1': 'P', 'C2': 'P', 'O1': 'C1', 'O2': 'C1', 'O3': 'C2',
          's1': 'O1', 's2': 'O1', 's3': 'O2', 's4': 'O3', 'X': '2759', 'Y': 'X', 's5': 'Y'}
RANK   = {'2759': 'superkingdom', 'P': 'phylum', 'C1': 'class', 'C2': 'class', 'O1': 'order', 'O2': 'order',
          'O3': 'order', 's1': 'species', 's2': 'species', 's3': 'species', 's4': 'species', 'X': 'clade',
          'Y': 'clade', 's5': 'species'}


def member(taxid, score):
    return dict(taxid=taxid, sort_key=(0, -score), lin=lineage(taxid, PARENT, RANK, {}))


class TestDiscoveryLib(unittest.TestCase):
    def test_group_of(self):
        self.assertEqual(group_of(lineage('s1', PARENT, RANK, {})), ('phylum', 'P'))
        # no phylum, class or order: the node directly below Eukaryota
        self.assertEqual(group_of(lineage('s5', PARENT, RANK, {})), ('clade', 'X'))

    def test_spreads_over_classes_then_orders(self):
        # s1 and s2 (same order) score best, but the second pick must come from the other class
        members = [member('s1', 10), member('s2', 9), member('s3', 5), member('s4', 1)]
        picked  = [m['taxid'] for m in pick_group(members, min_per=2, max_per=5)]
        self.assertEqual(picked, ['s1', 's4', 's3'])

    def test_one_per_species(self):
        members = [member('s1', 10), member('s1', 9)]
        self.assertEqual(len(pick_group(members, min_per=2, max_per=5)), 1)


if __name__ == '__main__':
    unittest.main()
