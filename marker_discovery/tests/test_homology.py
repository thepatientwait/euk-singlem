"""Deep-family merging and the scores of the homology trial."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))

from homology_lib import (attach, components, dominant, foldseek_pairs, group_risk, merge_and_attach,
                         marker_candidates, merge_cores, orthofinder_groups, pair_scores, universal_single_copy)


class TestAttach(unittest.TestCase):
    def test_satellite_joins_best_core_and_cores_stay_apart(self):
        species = {'rpb1': {'a', 'b', 'c'}, 'rpa1': {'a', 'b', 'c'}, 'giardia': {'g'}, 'lonely': {'h'}}
        edges   = [('rpb1', 'rpa1', 80.0), ('giardia', 'rpa1', 30.0), ('rpb1', 'giardia', 50.0)]
        self.assertEqual(attach(species, edges, 3),
                         {'rpb1': 'rpb1', 'rpa1': 'rpa1', 'giardia': 'rpb1', 'lonely': 'lonely'})

    def test_satellite_adding_a_second_copy_stays_apart(self):
        species = {'core': {'a', 'b', 'c'}, 'stray': {'a'}, 'giardia': {'g'}, 'giardia2': {'g'}}
        edges   = [('stray', 'core', 90.0), ('giardia', 'core', 50.0), ('giardia2', 'core', 40.0)]
        self.assertEqual(attach(species, edges, 3),
                         {'core': 'core', 'stray': 'stray', 'giardia': 'core', 'giardia2': 'giardia2'})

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


class TestOrthofinderGroups(unittest.TestCase):
    def test_orthogroups_and_hogs(self):
        orthogroups = ['Orthogroup\ta\tb\n', 'OG0\ta:1, a:2\tb:1\n', 'OG1\t\tb:2\n']
        self.assertEqual(orthofinder_groups(iter(orthogroups)), {'a:1': 'OG0', 'a:2': 'OG0', 'b:1': 'OG0', 'b:2': 'OG1'})
        hogs = ['HOG\tOG\tGene Tree Parent Clade\ta\tb\n', 'N0.HOG0\tOG0\tn1\ta:1\tb:1\n']
        self.assertEqual(orthofinder_groups(iter(hogs)), {'a:1': 'N0.HOG0', 'b:1': 'N0.HOG0'})


class TestScores(unittest.TestCase):
    labels = {'a:1': 'og1', 'b:1': 'og1', 'a:2': 'og2', 'b:2': 'og2'}

    def test_pairs_of_a_merged_clustering(self):
        merged = {gene: 'c' for gene in self.labels}
        # 2 of the 6 pairs share an OG; all OG pairs are together
        self.assertEqual(pair_scores(merged, self.labels), (2 / 6, 1.0))

    def test_dominant_needs_the_share(self):
        within = {'a:1': 'x', 'b:1': 'y', 'a:2': 'z', 'b:2': 'z'}
        self.assertEqual(dominant(self.labels, within, 0.9), {'og2': 'z'})

    def test_marker_candidates(self):
        # 20 animals and 2 protists
        kingdom = {f'a{i}': 'Metazoa' for i in range(20)} | {'p0': 'other', 'p1': 'other'}
        rule    = dict(min_kingdom=0.5, min_single=0.9, max_copies=2, max_over=0.05)
        whole   = {f'{species}:g': 'whole' for species in kingdom}
        self.assertEqual(marker_candidates(whole, kingdom, **rule), {'whole'})
        # one species with many copies is within max_over, two are not
        extra   = {f'a0:x{i}': 'whole' for i in range(5)}
        self.assertEqual(marker_candidates(whole | extra, kingdom, **rule), {'whole'})
        more    = {f'a1:x{i}': 'whole' for i in range(5)}
        self.assertEqual(marker_candidates(whole | extra | more, kingdom, **rule), set())
        # in every animal but no protist: 91% of the species, still not a candidate
        animals = {f'a{i}:g': 'animals' for i in range(20)}
        self.assertEqual(marker_candidates(animals, kingdom, **rule), set())

    def test_universal_single_copy(self):
        clustering = {'a:1': 'c1', 'b:1': 'c1', 'a:2': 'c2', 'a:3': 'c2', 'b:2': 'c2', 'a:4': 'c3'}
        # c2 has two copies in a; c3 is in one of two species
        self.assertEqual(universal_single_copy(clustering, 2, 0.8, 0.9, 2), {'c1'})

    def test_copy_cap(self):
        # 9 of 10 species single-copy, the tenth with 3 copies: passes the share, fails a cap of 2
        clustering = {f's{i}:1': 'c' for i in range(10)} | {'s0:2': 'c', 's0:3': 'c'}
        self.assertEqual(universal_single_copy(clustering, 10, 0.8, 0.9, 3), {'c'})
        self.assertEqual(universal_single_copy(clustering, 10, 0.8, 0.9, 2), set())


class TestGroupRisk(unittest.TestCase):
    def test_paralog_above_the_median_ortholog(self):
        # a:1's orthologs score 50 and 20 of its 100 self bits; paralog a:9 (same species, another group) scores 60
        members = ['a:1', 'b:1', 'c:1']
        group   = {'a:1': 'g', 'b:1': 'g', 'c:1': 'g', 'a:9': 'p'}
        hits    = {'a:1': {'a:1': 100, 'b:1': 50, 'c:1': 20, 'a:9': 60},
                   'b:1': {'b:1': 100, 'a:1': 50, 'c:1': 40}, 'c:1': {'c:1': 100, 'a:1': 20, 'b:1': 40}}
        risk    = group_risk(members, hits, group)
        self.assertEqual((risk['outsider_above_weakest'], risk['outsider_above_median']), (1, 1))
        self.assertEqual((risk['closest_outsider'], risk['outsider'], risk['outsider_same_species']), (0.6, 'a:9', True))


if __name__ == '__main__':
    unittest.main()
