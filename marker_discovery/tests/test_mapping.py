"""Reference choice and OG assignment of the mapping step."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))

from discovery_lib import assign_gene, choose_references


PHYLUM = {'1_0': 'A', '2_0': 'A', '3_0': 'B', '4_0': 'C'}


class TestChooseReferences(unittest.TestCase):
    def test_spreads_over_phyla_first(self):
        genes = ['1_0:a', '2_0:b', '3_0:c', '4_0:d']
        # 2_0 shares phylum A with 1_0, so the phyla B and C come before it
        self.assertEqual(choose_references(genes, PHYLUM.get, 3), ['1_0:a', '3_0:c', '4_0:d'])

    def test_then_other_organisms(self):
        genes = ['1_0:a', '1_0:b', '2_0:c']
        # one phylum only: a second organism of it before a second gene of the same organism
        self.assertEqual(choose_references(genes, PHYLUM.get, 3), ['1_0:a', '2_0:c'])


class TestAssignGene(unittest.TestCase):
    def test_each_level_takes_its_best_hit(self):
        hits = [
            (90.0, {'2759': 'og1at2759', '4751': 'og1at4751'}),   # best hit: a fungal reference
            (80.0, {'2759': 'og2at2759', '33630': 'og2at33630'}), # an alveolate reference
            ]
        assigned = assign_gene(hits, ['2759', '33630'])
        self.assertEqual(assigned['2759'], ('og1at2759', 90.0))
        # at the alveolate level only the alveolate reference counts
        self.assertEqual(assigned['33630'], ('og2at33630', 80.0))

    def test_level_without_hit_is_left_out(self):
        self.assertEqual(assign_gene([(50.0, {'2759': 'og1at2759'})], ['2759', '33630']), {'2759': ('og1at2759', 50.0)})


if __name__ == '__main__':
    unittest.main()
