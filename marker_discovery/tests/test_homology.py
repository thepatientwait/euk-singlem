"""Deep-family merging and the scores of the homology trial."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))

from homology_lib import attach, components, dominant, pair_scores, universal_single_copy


class TestAttach(unittest.TestCase):
    def test_satellite_joins_best_core_and_cores_stay_apart(self):
        species = {'rpb1': {'a', 'b', 'c'}, 'rpa1': {'a', 'b', 'c'}, 'giardia': {'g'}, 'lonely': {'h'}}
        edges   = [('rpb1', 'rpa1', 80.0), ('giardia', 'rpa1', 30.0), ('rpb1', 'giardia', 50.0)]
        self.assertEqual(attach(species, edges, 3),
                         {'rpb1': 'rpb1', 'rpa1': 'rpa1', 'giardia': 'rpb1', 'lonely': 'lonely'})

    def test_single_linkage_would_merge_them(self):
        roots = components(['rpb1', 'rpa1', 'giardia'], [('rpb1', 'rpa1'), ('giardia', 'rpa1')])
        self.assertEqual(len(set(roots.values())), 1)


class TestScores(unittest.TestCase):
    labels = {'a:1': 'og1', 'b:1': 'og1', 'a:2': 'og2', 'b:2': 'og2'}

    def test_pairs_of_a_merged_clustering(self):
        merged = {gene: 'c' for gene in self.labels}
        # 2 of the 6 pairs share an OG; all OG pairs are together
        self.assertEqual(pair_scores(merged, self.labels), (2 / 6, 1.0))

    def test_dominant_needs_the_share(self):
        within = {'a:1': 'x', 'b:1': 'y', 'a:2': 'z', 'b:2': 'z'}
        self.assertEqual(dominant(self.labels, within, 0.9), {'og2': 'z'})

    def test_universal_single_copy(self):
        clustering = {'a:1': 'c1', 'b:1': 'c1', 'a:2': 'c2', 'a:3': 'c2', 'b:2': 'c2', 'a:4': 'c3'}
        # c2 has two copies in a; c3 is in one of two species
        self.assertEqual(universal_single_copy(clustering, 2, 0.8, 0.9), {'c1'})


if __name__ == '__main__':
    unittest.main()
