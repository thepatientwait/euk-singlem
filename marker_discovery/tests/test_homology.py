"""Deep-family merging and the scores of the homology trial."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))

from homology_lib import (attach, components, dominant, foldseek_pairs, merge_and_attach, merge_cores,
                         pair_scores, universal_single_copy)


class TestAttach(unittest.TestCase):
    def test_satellite_joins_best_core_and_cores_stay_apart(self):
        species = {'rpb1': {'a', 'b', 'c'}, 'rpa1': {'a', 'b', 'c'}, 'giardia': {'g'}, 'lonely': {'h'}}
        edges   = [('rpb1', 'rpa1', 80.0), ('giardia', 'rpa1', 30.0), ('rpb1', 'giardia', 50.0)]
        self.assertEqual(attach(species, edges, 3),
                         {'rpb1': 'rpb1', 'rpa1': 'rpa1', 'giardia': 'rpb1', 'lonely': 'lonely'})

    def test_single_linkage_would_merge_them(self):
        roots = components(['rpb1', 'rpa1', 'giardia'], [('rpb1', 'rpa1'), ('giardia', 'rpa1')])
        self.assertEqual(len(set(roots.values())), 1)


class TestMergeCores(unittest.TestCase):
    # rpb1 split by lineage into an animal/fungal and a plant/protist core; rpa1 is a paralog in the same species
    species = {'rpb1_opis': {'human', 'yeast', 'fly'}, 'rpb1_rest': {'arabidopsis', 'plasmodium', 'giardia'},
               'rpa1': {'human', 'yeast', 'arabidopsis', 'plasmodium'}, 'satellite': {'trichomonas'}}
    edges   = [('rpb1_opis', 'rpb1_rest', 90.0), ('rpb1_opis', 'rpa1', 60.0), ('rpb1_rest', 'rpa1', 50.0),
               ('satellite', 'rpb1_rest', 40.0)]

    def test_split_orthologs_merge_and_paralog_stays(self):
        family = merge_cores(self.species, self.edges, 3, 1)
        self.assertEqual(family['rpb1_opis'], family['rpb1_rest'])
        self.assertNotEqual(family['rpa1'], family['rpb1_opis'])

    def test_a_core_with_disjoint_species_merges_in_a_later_round(self):
        # the limit of the rule: round 1 merges rpb1 (rpa1's best hit, rpb1_opis, prefers rpb1_rest); in round 2 rpa1,
        # here in other species only, is the merged family's best hit and shares no species, so it merges too
        species = dict(self.species, rpa1={'trichomonas', 'tetrahymena', 'naegleria'})
        family  = merge_cores(species, [('rpb1_opis', 'rpb1_rest', 90.0), ('rpa1', 'rpb1_opis', 80.0),
                                         ('rpa1', 'rpb1_rest', 10.0)], 3, 1)
        self.assertEqual(len(set(family.values())), 1)

    def test_satellite_follows_its_core_into_the_family(self):
        family = merge_and_attach(self.species, self.edges, 3, 1)
        self.assertEqual(family['satellite'], family['rpb1_opis'])


class TestFoldseekPairs(unittest.TestCase):
    lengths = {'a': 100, 'b': 200, 'c': 100}

    @staticmethod
    def hit(q, t, qs, qe, ts, te, evalue, bits):
        return '\t'.join(map(str, [q, t, 0.5, 0, 0, 0, qs, qe, ts, te, evalue, bits])) + '\n'

    def test_coverage_of_both_and_best_direction(self):
        lines = [self.hit('a', 'b', 1, 100, 1, 90, 1e-20, 300),     # covers all of a, 45% of b
                 self.hit('b', 'a', 1, 180, 1, 100, 1e-30, 400),    # 90% of b, all of a: kept for (a, b)
                 self.hit('a', 'c', 1, 100, 1, 100, 1e-5, 500),     # E-value fails
                 self.hit('a', 'a', 1, 100, 1, 100, 1e-50, 900)]    # self hit
        self.assertEqual(foldseek_pairs(lines, self.lengths, 1e-8, 200, 0.5), {('a', 'b'): (400.0, 0.9)})
        self.assertEqual(foldseek_pairs(lines[:1], self.lengths, 1e-8, 200, 0.5), {})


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
