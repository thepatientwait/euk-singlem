"""Choosing the marker set (marker_lib)."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))

from marker_lib import (clade_fill, private_groups, read_tree, select_markers, species_weights, usable_groups,
                        with_foreign)


class TestTree(unittest.TestCase):
    def test_read_tree(self):
        distance, clades = read_tree('((a:1,b:2)N1:0.5,(c:1,(d:1,e:1)N3:1)N2:0.5)N0;')
        self.assertEqual(distance['a', 'b'], 3.0)
        self.assertEqual(distance['e', 'a'], 4.0)
        self.assertEqual(clades[-1], set('abcde'))
        self.assertEqual(sorted(map(sorted, clades[:-1])), [['a', 'b'], ['c', 'd', 'e'], ['d', 'e']])

    def test_relatives_share_weight(self):
        distance, _ = read_tree('((a:0.01,b:0.01):5,c:5);')
        weight      = species_weights(['a', 'b', 'c'], distance, 0.5)
        self.assertAlmostEqual(weight['a'] + weight['b'], weight['c'], places=1)

    def test_clade_fill(self):
        clades = [set('ab'), set('cd'), set('abcd'), set('abcdefghij')]
        self.assertEqual(clade_fill(set('abc'), clades), 0.75)
        self.assertEqual(clade_fill(set('aj'), clades), 0.2)


class TestUsable(unittest.TestCase):
    def test_usable_groups(self):
        one    = {i: 1 for i in range(20)}
        copies = {'one': one, 'one species over': one | {0: 9}, 'two over': one | {0: 9, 1: 3},
                  'multi-copy': one | {0: 2, 1: 2, 2: 2}, 'small': {0: 1, 1: 1}}
        self.assertEqual(usable_groups(copies, 4, 0.9, 2, 0.05), {'one', 'one species over'})


class TestForeign(unittest.TestCase):
    def test_hidden_second_copies_count(self):
        copies = {'hidden': dict.fromkeys(range(10), 1), 'clean': dict.fromkeys(range(10), 1)}
        both   = with_foreign(copies, {'hidden': {0, 1, 99}})
        self.assertEqual((both['hidden'][0], both['hidden'][2], both['hidden'][99]), (2, 1, 1))
        self.assertEqual(usable_groups(both, 4, 0.9, 2, 0.05), {'clean'})


class TestPrivate(unittest.TestCase):
    def test_whole_small_clades_only(self):
        clades = [set('ab'), set('cd'), set('cde'), set('abcde')]
        copies = {'whole': dict.fromkeys('ab', 1), 'part': dict.fromkeys('ce', 1), 'three': dict.fromkeys('cde', 1),
                  'across': dict.fromkeys('ac', 1), 'large': dict.fromkeys('abcde', 1)}
        self.assertEqual(private_groups(copies, clades, 4), {'whole': ('a', 'b'), 'three': ('c', 'd', 'e')})


class TestSelect(unittest.TestCase):
    def setUp(self):
        self.animals    = [f'a{i}' for i in range(6)]
        self.protists   = ['p0', 'p1']
        self.weight     = dict.fromkeys(self.animals + self.protists, 1.0)
        self.groups     = {'broad': self.animals + self.protists, 'animals1': self.animals, 'animals2': self.animals,
                           'protists': self.protists}

    def test_broad_first_then_the_gaps(self):
        picked, n = select_markers(self.groups, self.weight, {}, target=2, penalty=0.5, min_need=2)
        self.assertEqual([group for group, _, _ in picked], ['broad', 'animals1', 'protists'])
        self.assertEqual(set(n.values()), {2})

    def test_penalty_stops_over_coverage(self):
        # 'broad' would bring the animals above target to give the protists one more
        groups = {'animals1': self.animals + ['x'], 'broad': self.animals + self.protists}
        weight = self.weight | {'x': 3.0}
        names  = lambda penalty: [g for g, _, _ in select_markers(groups, weight, {}, 1, penalty, 2)[0]]
        self.assertEqual(names(0.0), ['animals1', 'broad'])
        self.assertEqual(names(0.5), ['animals1'])

    def test_rivals_are_not_both_picked(self):
        picked, _ = select_markers(self.groups, self.weight, {'protists': ['broad']}, 2, 0.5, 2)
        self.assertNotIn('protists', [group for group, _, _ in picked])


if __name__ == '__main__':
    unittest.main()
