"""Marker trial: the reference dealing, the locus competition and the OG calls."""
import ast
import random
import sys
import types
import unittest
from collections import defaultdict
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent.parent / 'scripts'
sys.path.insert(0, str(SCRIPTS))


def load(script, names, **constants):
    """Functions of a snakemake script (its module body needs the snakemake object, so only the functions are taken)."""
    tree = ast.parse((SCRIPTS / script).read_text())
    module = {'random': random, 'defaultdict': defaultdict, **constants}
    body = [node for node in tree.body if isinstance(node, (ast.FunctionDef, ast.Assign)) and
            (isinstance(node, ast.FunctionDef) and node.name in names or
             isinstance(node, ast.Assign) and node.targets[0].id in ('POOL_SIZE', 'LENGTH_RANGE', 'LOCUS_OVERLAP', 'BIN'))]
    exec(compile(ast.Module(body, []), script, 'exec'), module)
    return types.SimpleNamespace(**{name: module[name] for name in names})


class TestDealing(unittest.TestCase):
    def setUp(self):
        from taxonomy import organism_taxid
        self.deal = load('pick_references.py', ['deal_by_phylum'], organism_taxid=organism_taxid).deal_by_phylum

    def test_one_per_phylum_before_a_second_of_the_same(self):
        phylum_of = {'1': 'A', '2': 'A', '3': 'B', '4': 'C'}
        genes = ['1_0:1', '2_0:1', '1_0:2', '3_0:1', '4_0:1']
        dealt = self.deal(genes, phylum_of, random.Random(0))
        self.assertEqual(sorted({phylum_of[g.split('_')[0]] for g in dealt[:3]}), ['A', 'B', 'C'])
        self.assertEqual(sorted(dealt), sorted(genes))


class TestCalls(unittest.TestCase):
    def setUp(self):
        self.fn = load('call_ogs.py', ['overlaps', 'distinct_loci', 'statuses'], MIN_COVERAGE=0.8)

    @staticmethod
    def hit(og, start, end, score, coverage=0.9, strand='+'):
        return (og, 'c1', strand, start, end, score, coverage)

    def test_an_overlapping_hit_of_another_og_loses_the_locus(self):
        hits = [self.hit('A', 1, 1000, 500), self.hit('B', 100, 900, 300)]
        self.assertEqual([h[0] for h in self.fn.distinct_loci(hits, alone=False)], ['A'])
        self.assertEqual(len(self.fn.distinct_loci(hits, alone=True)), 2)

    def test_hits_on_other_strands_or_places_both_stay(self):
        hits = [self.hit('A', 1, 1000, 500), self.hit('B', 100, 900, 300, strand='-'), self.hit('B', 5000, 6000, 200)]
        self.assertEqual(len(self.fn.distinct_loci(hits, alone=False)), 3)

    def test_two_complete_loci_are_duplicated_and_a_short_hit_is_fragmented(self):
        called = self.fn.statuses([self.hit('A', 1, 1000, 500), self.hit('A', 5000, 6000, 400), self.hit('B', 1, 500, 100, coverage=0.5)])
        self.assertEqual(called['A'][0], 'Duplicated')
        self.assertEqual(called['B'][0], 'Fragmented')


if __name__ == '__main__':
    unittest.main()
