"""The linear-time midpoint root matches dendropy's (all-pairs) midpoint root."""
import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

try:
    import dendropy
except ImportError:
    dendropy = None


def root_split(tree):
    """Tip labels on each side of the root, as a set of two frozensets."""
    return {frozenset(leaf.taxon.label for leaf in child.leaf_iter()) for child in tree.seed_node.child_node_iter()}


def tip_depths(tree):
    """Distance from the root of every tip, rounded."""
    return sorted(round(leaf.distance_from_root(), 6) for leaf in tree.leaf_node_iter())


@unittest.skipIf(dendropy is None, "dendropy not installed")
class TestMidpoint(unittest.TestCase):
    def test_matches_dendropy(self):
        from reroot_tree import reroot_at_midpoint
        rng = random.Random(1)
        for n in (3, 5, 20, 200):
            taxa = dendropy.TaxonNamespace([f"t{i}" for i in range(n)])
            for _ in range(5):
                tree = dendropy.simulate.treesim.birth_death_tree(birth_rate=1.0, death_rate=0.2, taxon_namespace=taxa,
                                                                 num_extant_tips=n, rng=rng)
                for edge in tree.postorder_edge_iter():
                    edge.length = rng.uniform(0.01, 2.0)
                newick = tree.as_string(schema="newick")
                ours = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted")
                theirs = dendropy.Tree.get(data=newick, schema="newick", rooting="force-rooted")
                reroot_at_midpoint(ours)
                theirs.reroot_at_midpoint(update_bipartitions=False)
                self.assertEqual(root_split(ours), root_split(theirs))
                self.assertEqual(tip_depths(ours), tip_depths(theirs))


if __name__ == "__main__":
    unittest.main()
