"""Edge-case tests for scripts/assign_taxonomy_v5.py (stdlib unittest).

Run with the taxonomy conda env (dendropy + polars):
    python -m unittest discover -s tests -v
"""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import assign_taxonomy_v5 as at  # noqa: E402

CUTOFFS = {"phylum": 0.5, "class": 0.6, "order": 0.7, "family": 0.8, "genus": 0.9, "species": 0.95}


def full(p="", c="", o="", f="", g="", s=""):
    return f"d__Eukarya;p__{p};c__{c};o__{o};f__{f};g__{g};s__{s}"


def run(newick, known, cutoffs=CUTOFFS):
    tree = at.read_red_tree(newick)
    ref, tgt, stats = at.assign_taxonomy(tree, known, cutoffs)
    parsed = {r["genome_id"]: at.parse_tax(r["taxonomy"]) for r in ref + tgt}
    return parsed, {r["genome_id"] for r in tgt}, stats


def run_rows(newick, known, cutoffs=CUTOFFS):
    tree = at.read_red_tree(newick)
    ref, tgt, _ = at.assign_taxonomy(tree, known, cutoffs)
    return {r["genome_id"]: r for r in ref + tgt}


class TestNovelty(unittest.TestCase):
    """assign_taxonomy writes how new each leaf is, so the metadata no longer re-parses placeholder names."""

    NWK = "(((c:1,e:1)n3|RED=0.94:0.1,a:1)n2|RED=0.93:0.1,d:1)n1|RED=0.92:0.1;"      # all inside one genus (RED > genus cutoff 0.9)

    def test_known_species_and_new_species_in_a_known_genus(self):
        known = {"a": full("P", "C", "O", "F", "G", "G a"), "c": full("P", "C", "O", "F", "G", "G x"),
                 "e": full("P", "C", "O", "F", "G", "G y"), "d": ""}
        rows = run_rows(self.NWK, known)
        self.assertEqual(rows["a"]["novelty"], "known")
        self.assertEqual(rows["d"]["novelty"], "species")        # a target inside a known genus of several species: only the species is new

    def test_a_target_in_an_unlabelled_clade_is_new_from_the_phylum_down(self):
        rows = run_rows("(a:1,b:1)n1|RED=0.1:0.1;", {"a": "", "b": ""})
        self.assertEqual({r["novelty"] for r in rows.values()}, {"phylum"})

    def test_novelty_of_unit(self):
        P = at.Placeholder
        names = {r: "x" for r in at.RANKS}
        self.assertEqual(at.novelty_of(names), "known")
        names["species"] = P("species", "genus", "x")
        self.assertEqual(at.novelty_of(names), "species")
        names["genus"] = P("genus", "family", "x")
        self.assertEqual(at.novelty_of(names), "genus")
        names["order"] = "named"                      # a named rank breaks the chain, higher placeholders do not count
        names["phylum"] = P("phylum", None, "unk")
        self.assertEqual(at.novelty_of(names), "genus")


class TestMonotoneRed(unittest.TestCase):
    def test_child_raised_to_parent_only_when_lower(self):
        tree = at.read_red_tree("(((a:1,b:1)n3|RED=0.7:0.1,c:1)n2|RED=0.4:0.1,d:1)n1|RED=0.5:0.1;")
        for n in tree.postorder_node_iter():
            n.red = None if n.is_leaf() else at.parse_node_label(n)[1]
        raised = at.enforce_monotone_red(tree)
        reds = {n.label.split("|")[0]: n.red for n in tree.internal_nodes()}
        self.assertEqual(raised, 1)
        self.assertEqual(reds, {"n1": 0.5, "n2": 0.5, "n3": 0.7})

    def test_assign_reports_the_count(self):
        tree = at.read_red_tree("((a|RED_1:1,b|RED_1:1)x|RED_0.2:1,c|RED_1:1)root|RED_0.3:1;")
        _, _, stats = at.assign_taxonomy(tree, {"a": "d__Eukarya;p__P;c__;o__;f__;g__;s__"}, CUTOFFS)
        self.assertEqual(stats["red_raised_to_parent"], 1)


class TestNegativeBranches(unittest.TestCase):
    def test_counts_negative_edges(self):
        tree = at.read_red_tree("((a:0.1,b:-0.2)x|RED=0.5:-0.05,c:0.3)root;")
        self.assertEqual(at.report_negative_branches(tree), (2, -0.2))
        tree = at.read_red_tree("((a:0.1,b:0.2)x|RED=0.5:0.05,c:0.3)root;")
        self.assertEqual(at.report_negative_branches(tree), (0, 0.0))


class TestParsing(unittest.TestCase):
    def test_parse_and_format_roundtrip(self):
        t = at.parse_tax("d__Eukarya;p__A;c__;o__O;f__;g__G;s__G x")
        self.assertEqual(t, {"domain": "Eukarya", "phylum": "A", "order": "O", "genus": "G", "species": "G x"})
        self.assertEqual(at.format_tax(t), "d__Eukarya;p__A;c__;o__O;f__;g__G;s__G x")

    def test_empty(self):
        self.assertEqual(at.parse_tax(""), {})
        self.assertEqual(at.parse_tax(None), {})

    def test_red_label_parsing(self):
        tree = at.read_red_tree("((a|RED=1.000:0.1,b|RED=1.000:0.1)0.9|RED=0.95:0.1,c|RED=1.000:0.2)d__Eukarya|RED=0.000;")
        reds = sorted(at.parse_node_label(n)[1] for n in tree.internal_nodes())
        self.assertEqual(reds, [0.0, 0.95])
        self.assertEqual(sorted(at.parse_node_label(n)[0] for n in tree.leaf_node_iter()), ["a", "b", "c"])


class TestTargets(unittest.TestCase):
    def test_blank_taxonomy_row_is_target(self):
        """Bug 4: a row with nothing below domain is a target, not a reference."""
        known = {"a": full("P", "C", "O", "F", "G", "G a"), "b": full(), "c": ""}
        parsed, targets, _ = run("((a|RED=1:0.1,b|RED=1:0.1)|RED=0.96:0.1,c|RED=1:0.1)|RED=0.0;", known)
        self.assertEqual(targets, {"b", "c"})
        self.assertEqual(parsed["a"]["phylum"], "P")

    def test_every_leaf_fully_resolved(self):
        known = {"a": full("P", "C", "O", "F", "G", "G a")}
        parsed, _, _ = run("((a|RED=1:0.1,x|RED=1:0.1)|RED=0.96:0.1,y|RED=1:0.1)|RED=0.0;", known)
        for taxa in parsed.values():
            self.assertEqual(set(taxa), set(at.RANKS))


class TestConflictPropagation(unittest.TestCase):
    def test_mixed_is_sticky_upward(self):
        """Bug 2: N=(X, (A:P1, B:P2)) must not be labelled P1 with a target X beside the mixed clade."""
        known = {"A": full("P1", "C1", "O1", "F1", "G1", "G1 a"),
                 "B": full("P2", "C2", "O2", "F2", "G2", "G2 b")}
        # X is a target sister to the mixed clade (A,B); RED values below phylum cutoff at the top
        nwk = "(X|RED=1:0.1,(A|RED=1:0.1,B|RED=1:0.1)|RED=0.3:0.1)|RED=0.2;"
        parsed, targets, _ = run(nwk, known)
        self.assertEqual(targets, {"X"})
        self.assertNotIn(parsed["X"]["phylum"], {"P1", "P2"})

    def test_single_value_clade_labels_target_and_numbering_has_no_gaps(self):
        known = {"A": full("P1", "C1", "O1", "F1", "G1", "G1 a"),
                 "B": full("P1", "C1", "O1", "F1", "G1", "G1 b")}
        # (A,B) is species-mixed but deeper than the species cutoff, so it holds an
        # unused species placeholder; X must still get sp_1, not sp_2.
        nwk = "((A|RED=1:0.1,B|RED=1:0.1)|RED=0.97:0.1,X|RED=1:0.1)|RED=0.92:0.1;"
        parsed, targets, _ = run(nwk, known)
        self.assertEqual(parsed["X"]["genus"], "G1")
        self.assertEqual(parsed["X"]["species"], "G1 sp_1")


class TestMixedNodeNaming(unittest.TestCase):
    """Decision 1B: a MIXED node above the cutoff of the rank it is mixed at takes the majority name."""

    KNOWN = {
        "m1": full("Muc", "C1", "O1", "F1", "G1", "G1 a"),
        "m2": full("Muc", "C1", "O1", "F1", "G1", "G1 a"),
        "m3": full("Muc", "C1", "O1", "F1", "G1", "G1 a"),
        "z1": full("Mort", "C2", "O2", "F2", "G2", "G2 a"),
    }

    def test_target_in_young_mixed_clade_gets_majority_not_placeholder(self):
        # clade RED 0.55 is above the phylum cutoff (0.5) but the labels disagree at phylum
        nwk = "(((m1|RED=1:0.1,m2|RED=1:0.1)|RED=0.97:0.1,m3|RED=1:0.1)|RED=0.96:0.1,(z1|RED=1:0.1,t|RED=1:0.1)|RED=0.98:0.1)|RED=0.55;"
        parsed, targets, stats = run(nwk, self.KNOWN)
        self.assertEqual(targets, {"t"})
        # sister of z1 sits in the pure-Mort clade, so it is Mort, not a placeholder phylum
        self.assertEqual(parsed["t"]["phylum"], "Mort")
        self.assertFalse(any("Eukarya_p" in v for v in parsed["t"].values()))
        ranks = {n["rank"]: n for n in stats["mixed_nodes"]}
        self.assertEqual(ranks["phylum"]["majority"], "Muc")
        self.assertEqual(ranks["phylum"]["majority_count"], 3)
        self.assertIn("Mort:1", ranks["phylum"]["others"])

    def test_target_directly_under_mixed_node_takes_majority(self):
        nwk = "((m1|RED=1:0.1,m2|RED=1:0.1,m3|RED=1:0.1)|RED=0.99:0.1,z1|RED=1:0.1,t|RED=1:0.1)|RED=0.55;"
        parsed, _, stats = run(nwk, self.KNOWN)
        self.assertEqual(parsed["t"]["phylum"], "Muc")
        self.assertEqual(len(stats["mixed_nodes"]), 1)

    def test_reference_labels_unchanged(self):
        nwk = "((m1|RED=1:0.1,m2|RED=1:0.1,m3|RED=1:0.1)|RED=0.99:0.1,z1|RED=1:0.1,t|RED=1:0.1)|RED=0.55;"
        parsed, _, _ = run(nwk, self.KNOWN)
        self.assertEqual(parsed["z1"]["phylum"], "Mort")
        self.assertEqual(parsed["m1"]["phylum"], "Muc")

    def test_old_mixed_node_still_gets_placeholders(self):
        # RED 0.3 is below the phylum cutoff: the clade may contain several phyla, so no majority naming
        nwk = "((m1|RED=1:0.1,m2|RED=1:0.1,m3|RED=1:0.1)|RED=0.99:0.1,z1|RED=1:0.1,t|RED=1:0.1)|RED=0.3;"
        parsed, _, stats = run(nwk, self.KNOWN)
        self.assertNotIn(parsed["t"]["phylum"], {"Muc", "Mort"})
        self.assertEqual(stats["mixed_nodes"], [])

    def test_tie_is_alphabetical(self):
        known = {"a": full("Zed", "C", "O", "F", "G", "G a"), "b": full("Alpha", "C", "O", "F", "G", "G b")}
        parsed, _, stats = run("(a|RED=1:0.1,b|RED=1:0.1,t|RED=1:0.1)|RED=0.55;", known)
        self.assertEqual(parsed["t"]["phylum"], "Alpha")


class TestInheritanceLeak(unittest.TestCase):
    def test_changed_rank_clears_lower_inherited_ranks(self):
        """Bug 3: a leaf with its own phylum must not keep the parent's class."""
        known = {"a": full("P1", "C1", "O1", "F1", "G1", "G1 a"),
                 "b": full("P1", "C1", "O1", "F1", "G1", "G1 b"),
                 "z": "d__Eukarya;p__P2;c__;o__;f__;g__;s__"}
        nwk = "((a|RED=1:0.1,b|RED=1:0.1)|RED=0.99:0.1,z|RED=1:0.1)|RED=0.3;"
        parsed, _, _ = run(nwk, known)
        self.assertEqual(parsed["z"]["phylum"], "P2")
        self.assertNotEqual(parsed["z"]["class"], "C1")
        self.assertNotIn("C1", parsed["z"].values())

    def test_apply_state_unit(self):
        assigned = {"phylum": "P1", "class": "C1", "order": "O1"}
        at.apply_state(assigned, {"phylum": "P2"})
        self.assertEqual(assigned, {"phylum": "P2"})


class TestRedTruncation(unittest.TestCase):
    def test_below_phylum_cutoff_keeps_labels(self):
        """Decision 2: nodes older than the phylum cutoff keep database labels."""
        known = {"a": full("P1", "C1", "O1", "F1", "G1", "G1 a"),
                 "b": full("P1", "C1", "O1", "F1", "G1", "G1 b")}
        parsed, _, _ = run("(a|RED=1:0.1,b|RED=1:0.1)|RED=0.1;", known)
        self.assertEqual(parsed["a"]["phylum"], "P1")
        self.assertEqual(parsed["b"]["genus"], "G1")

    def test_truncation_creates_new_family_for_target(self):
        known = {"a": full("P1", "C1", "O1", "F1", "G1", "G1 a"),
                 "b": full("P1", "C1", "O1", "F1", "G1", "G1 b")}
        # node RED 0.85 is above order(0.7) / family(0.8) cutoffs, below genus(0.9)
        nwk = "((a|RED=1:0.1,b|RED=1:0.1)|RED=0.97:0.1,t|RED=1:0.1)|RED=0.85;"
        parsed, targets, _ = run(nwk, known)
        self.assertEqual(parsed["t"]["family"], "F1")
        self.assertEqual(parsed["t"]["genus"], "F1_g1")
        self.assertEqual(parsed["t"]["species"], "F1_g1 sp_1")
        self.assertEqual(parsed["a"]["genus"], "G1")

    def test_missing_red_does_not_crash(self):
        known = {"a": full("P1", "C1", "O1", "F1", "G1", "G1 a")}
        parsed, _, stats = run("(a|RED=1:0.1,t|RED=1:0.1);", known)
        self.assertEqual(stats["internal_nodes_without_red"], 1)
        self.assertEqual(set(parsed["t"]), set(at.RANKS))


class TestHarmonise(unittest.TestCase):
    def test_majority_parent_deterministic_with_ties(self):
        known = {"a": full("P1", "C1", "O1", "F1", "G", "G a"),
                 "b": full("P2", "C2", "O2", "F2", "G", "G b")}
        nwk = "(a|RED=1:0.1,b|RED=1:0.1)|RED=0.99;"
        first, _, _ = run(nwk, known)
        second, _, _ = run("(b|RED=1:0.1,a|RED=1:0.1)|RED=0.99;", known)
        self.assertEqual(first["a"]["family"], first["b"]["family"])
        self.assertEqual(first["a"]["family"], second["a"]["family"])  # tie broken alphabetically, order-independent
        self.assertEqual(first["a"]["family"], "F1")

    def test_blank_higher_rank_filled(self):
        known = {"a": full("P1", "C1", "O1", "F1", "G", "G a"),
                 "b": "d__Eukarya;p__;c__;o__;f__;g__G;s__G b"}
        parsed, _, _ = run("(a|RED=1:0.1,b|RED=1:0.1)|RED=0.99;", known)
        self.assertEqual(parsed["b"]["family"], "F1")
        self.assertEqual(parsed["b"]["phylum"], "P1")


class TestPlaceholders(unittest.TestCase):
    def test_no_collision_with_database_names(self):
        known = {"a": full("P1", "C1", "O1", "F1", "G1", "G1 a"),
                 "b": full("P1", "C1", "O1", "F1", "G1", "G1 b"),
                 "c": full("P1", "C1", "O1", "F1", "G1", "G1 sp_1")}
        nwk = "((a|RED=1:0.1,b|RED=1:0.1,t|RED=1:0.1)|RED=0.92:0.1,c|RED=1:0.1)|RED=0.91;"
        parsed, _, _ = run(nwk, known)
        self.assertEqual(parsed["t"]["genus"], "G1")
        self.assertEqual(parsed["t"]["species"], "G1 sp_2")

    def test_unique_species_per_target(self):
        known = {"a": full("P1", "C1", "O1", "F1", "G1", "G1 a"),
                 "b": full("P1", "C1", "O1", "F1", "G1", "G1 b")}
        nwk = "(((a|RED=1:0.1,b|RED=1:0.1)|RED=0.94:0.1,t1|RED=1:0.1)|RED=0.93:0.1,t2|RED=1:0.1)|RED=0.92;"
        parsed, targets, _ = run(nwk, known)
        self.assertEqual({parsed["t1"]["species"], parsed["t2"]["species"]}, {"G1 sp_1", "G1 sp_2"})

    def test_nested_placeholders_resolve_parent_first(self):
        known = {"a": full("P1", "C1", "O1", "F1", "G1", "G1 a"),
                 "c": full("P2", "C2", "O2", "F2", "G2", "G2 c")}
        # root is phylum-mixed; the (t1,t2) clade is deeper than every cutoff -> a whole new lineage
        nwk = "((a|RED=1:0.1,c|RED=1:0.1)|RED=0.1:0.1,(t1|RED=1:0.1,t2|RED=1:0.1)|RED=0.99:0.1)|RED=0.0;"
        parsed, _, _ = run(nwk, known)
        t1, t2 = parsed["t1"], parsed["t2"]
        for rank in at.RANKS[2:]:
            self.assertTrue(t1[rank].startswith(t1[at.RANKS[at.RANKS.index(rank) - 1]]), (rank, t1))
        self.assertEqual(t1["genus"], t2["genus"])
        self.assertEqual(t1["species"], t2["species"])  # RED 0.99 > species cutoff: same species

    def test_deep_ladder_tree_no_recursion_error(self):
        """Processing must not rely on recursion (dendropy's newick parser does, so build via API)."""
        import dendropy
        n = 3000
        tree = dendropy.Tree()
        node = tree.seed_node
        for i in range(n):
            leaf = node.new_child(label=f"t{i}|RED_1.000")
            leaf.taxon = None
            nxt = node.new_child(label="x|RED_0.5")
            node = nxt
        node.label = "tlast|RED_1.000"
        known = {"t0": full("P", "C", "O", "F", "G", "G a")}
        ref, tgt, _ = at.assign_taxonomy(tree, known, CUTOFFS)
        self.assertEqual(len(ref) + len(tgt), n + 1)


class TestDeterminism(unittest.TestCase):
    def test_repeatable(self):
        known = {"a": full("P1", "C1", "O1", "F1", "G1", "G1 a")}
        nwk = "((a|RED=1:0.1,t1|RED=1:0.1)|RED=0.96:0.1,t2|RED=1:0.1)|RED=0.5;"
        self.assertEqual(run(nwk, known)[0], run(nwk, known)[0])


class TestLineageInfo(unittest.TestCase):
    def test_blank_columns_are_written_as_quotes_and_read_as_blank(self):
        frame = at.pl.DataFrame({"genome_id": ["a", "b"], "kingdom": ["", "Fungi"], "kingdom_source": ["", "ncbi"],
                                 "ncbi_lineage": ["", "Dikarya:subkingdom|Ascomycota:phylum"]})
        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp) / "lineage_info.tsv")
            frame.write_csv(path, separator="\t")
            kingdoms, lineages = at.load_lineage_info(path)
        self.assertEqual(kingdoms, {"b": ("Fungi", "ncbi")})
        self.assertEqual(lineages, {"b": [("Dikarya", "subkingdom"), ("Ascomycota", "phylum")]})


if __name__ == "__main__":
    unittest.main()


class TestReferenceLabelsKept(unittest.TestCase):
    def test_check_raises_when_a_name_changes(self):
        tree = at.read_red_tree("(a|RED=1:0.1,b|RED=1:0.1)|RED=0.3;")
        known = {"a": full("P1", "C1", "O1", "F1", "G1", "G1 a"), "b": full("P1", "C1", "O1", "F1", "G1", "G1 b")}
        leaves = at.annotate_leaves(tree, known)
        good = [{"genome_id": "a", "taxonomy": known["a"]}, {"genome_id": "b", "taxonomy": known["b"]}]
        self.assertEqual(at.check_reference_labels_kept(leaves, good), 0)
        bad = [{"genome_id": "a", "taxonomy": full("P2", "C1", "O1", "F1", "G1", "G1 a")}, good[1]]
        with self.assertRaises(ValueError):
            at.check_reference_labels_kept(leaves, bad)

    def test_blank_ranks_may_be_filled(self):
        known = {"a": full("P1", "C1"), "b": full("P1", "C1", "O1", "F1", "G1", "G1 b")}
        parsed, _, stats = run("(a|RED=1:0.1,b|RED=1:0.1)|RED=0.3;", known)
        self.assertGreater(stats["reference_blank_ranks_filled"], 0)
        self.assertEqual(parsed["a"]["phylum"], "P1")

    def test_mixed_majority_naming_never_changes_reference_names(self):
        known = {"m1": full("Muc", "C1", "O1", "F1", "G1", "G1 a"), "m2": full("Muc", "C1", "O1", "F1", "G1", "G1 a"),
                 "z1": full("Mort", "C2", "O2", "F2", "G2", "G2 a")}
        parsed, _, stats = run("((m1|RED=1:0.1,m2|RED=1:0.1)|RED=0.99:0.1,z1|RED=1:0.1,t|RED=1:0.1)|RED=0.55;", known)
        self.assertEqual((parsed["z1"]["phylum"], parsed["m1"]["phylum"]), ("Mort", "Muc"))
        self.assertEqual(len(stats["mixed_nodes"]), 1)


class TestMonotoneInputUnchanged(unittest.TestCase):
    NWK = "(((a|RED=1:0.1,b|RED=1:0.1)|RED=0.9:0.1,t|RED=1:0.1)|RED=0.6:0.1,u|RED=1:0.1)|RED=0.2;"
    KNOWN = {"a": full("P1", "C1", "O1", "F1", "G1", "G1 a"), "b": full("P1", "C1", "O1", "F1", "G2", "G2 b")}

    def test_guard_is_a_noop_on_a_monotone_tree(self):
        tree = at.read_red_tree(self.NWK)
        at.annotate_leaves(tree, self.KNOWN)
        at.annotate_internal_nodes(tree)
        self.assertEqual(at.enforce_monotone_red(tree), 0)
        self.assertEqual(run(self.NWK, self.KNOWN)[2]["red_raised_to_parent"], 0)

    def test_guard_fires_on_a_non_monotone_tree_and_changes_output_only_there(self):
        bad = self.NWK.replace("RED=0.9:0.1,t", "RED=0.3:0.1,t")     # child 0.3 below its parent 0.6
        self.assertEqual(run(bad, self.KNOWN)[2]["red_raised_to_parent"], 1)


class TestDeepNodesKeepOnlyThePhylum(unittest.TestCase):
    """A node older than the phylum cutoff used to keep EVERY inherited label (down to the species)."""
    KNOWN = {"a": full("P", "C", "O", "F", "G", "G a"), "t": ""}

    def test_target_beside_a_single_reference_at_a_deep_node_is_not_the_same_species(self):
        # RED 0.3 < phylum cutoff 0.5: a and t split before the phylum level
        rows = run_rows("(a|RED=1:0.1,t|RED=1:0.1)|RED=0.3:0.1;", self.KNOWN)
        parsed = at.parse_tax(rows["t"]["taxonomy"])
        self.assertEqual(parsed["phylum"], "P")                         # the phylum label is still kept (conservative)
        for rank in ("class", "order", "family", "genus", "species"):
            self.assertNotEqual(parsed[rank], at.parse_tax(rows["a"]["taxonomy"])[rank], rank)
        self.assertEqual(rows["t"]["novelty"], "class")

    def test_same_tree_at_a_shallow_node_still_inherits_the_species(self):
        rows = run_rows("(a|RED=1:0.1,t|RED=1:0.1)|RED=0.995:0.1;", self.KNOWN)
        self.assertEqual(rows["t"]["novelty"], "known")

    def test_node_between_phylum_and_class_cutoff_keeps_the_phylum_only(self):
        rows = run_rows("(a|RED=1:0.1,t|RED=1:0.1)|RED=0.55:0.1;", self.KNOWN)
        self.assertEqual(rows["t"]["novelty"], "class")
        self.assertEqual(at.parse_tax(rows["t"]["taxonomy"])["phylum"], "P")

    def test_reference_labels_are_never_changed_by_truncation(self):
        rows = run_rows("(a|RED=1:0.1,t|RED=1:0.1)|RED=0.3:0.1;", self.KNOWN)
        self.assertEqual(at.parse_tax(rows["a"]["taxonomy"])["species"], "G a")


def _clade(prefix, phylum, n=5):
    """n references of one phylum in a pure clade with crown RED set by the caller."""
    return [(f"{prefix}{i}", full(phylum, f"C{phylum}", f"O{phylum}", f"F{phylum}", f"G{phylum}", f"G{phylum} {prefix}{i}")) for i in range(n)]


class TestPhylumFloor(unittest.TestCase):
    """phylum_floor_quantile: a new phylum only below the crown RED of the deepest established phylum."""

    def build(self, target_red):
        # six clean phyla P1..P6, crown RED 0.30 (the deepest = the floor), 0.35, 0.40, 0.45, 0.60, 0.70; the target t is a sister of the
        # mixed pair (P3, P4) and the node holding all three has RED `target_red`
        crown_red = {"P1": 0.30, "P2": 0.35, "P3": 0.40, "P4": 0.45, "P5": 0.60, "P6": 0.70}
        known, parts = {"t": ""}, {}
        for phylum, red in crown_red.items():
            members = _clade(phylum.lower(), phylum)
            known.update(dict(members))
            parts[phylum] = "(" + ",".join(f"{n}|RED=1:0.1" for n, _ in members) + f")|RED={red}:0.1"
        pair = f"({parts['P3']},{parts['P4']})|RED={target_red}:0.1"
        nwk = f"(({pair},t|RED=1:0.1)|RED={target_red}:0.1,{parts['P1']},{parts['P2']},{parts['P5']},{parts['P6']})|RED=0.1;"
        return nwk, known

    def test_floor_is_the_deepest_clean_phylum_crown(self):
        nwk, known = self.build(0.25)
        tree = at.read_red_tree(nwk)
        leaves = at.annotate_leaves(tree, known)
        at.harmonise_higher_ranks(leaves); at.annotate_internal_nodes(tree); at.enforce_monotone_red(tree)
        crowns = at.phylum_red_crowns(tree, leaves)
        self.assertEqual(set(crowns), {"P1", "P2", "P3", "P4", "P5", "P6"})
        self.assertAlmostEqual(at.phylum_red_floor(crowns, 0.0), 0.30)

    def test_deeper_than_every_phylum_is_a_new_phylum(self):
        nwk, known = self.build(0.25)                              # t joins the (P3, P4) pair at RED 0.25 < floor 0.30
        rows = {r["genome_id"]: r for r in sum(at.assign_taxonomy(at.read_red_tree(nwk), known, CUTOFFS, phylum_floor_quantile=0.0)[:2], [])}
        self.assertEqual(rows["t"]["novelty"], "phylum")

    def test_between_floor_and_cutoff_is_not_a_new_phylum(self):
        nwk, known = self.build(0.38)                              # older than the median cutoff 0.5, but inside the range of established phyla
        ref, tgt, stats = at.assign_taxonomy(at.read_red_tree(nwk), known, CUTOFFS, phylum_floor_quantile=0.0)
        rows = {r["genome_id"]: r for r in ref + tgt}
        self.assertNotEqual(rows["t"]["novelty"], "phylum")
        self.assertIn(at.parse_tax(rows["t"]["taxonomy"])["phylum"], {"P3", "P4"})     # named by the majority of the mixed node
        self.assertAlmostEqual(stats["phylum_floor"], 0.30)

    def test_without_a_floor_behaviour_is_the_median_cutoff_rule(self):
        nwk, known = self.build(0.25)
        ref, tgt, stats = at.assign_taxonomy(at.read_red_tree(nwk), known, CUTOFFS)
        self.assertIsNone(stats["phylum_floor"])


def run_full(newick, known, cutoffs=CUTOFFS, **kwargs):
    tree = at.read_red_tree(newick)
    ref, tgt, stats = at.assign_taxonomy(tree, known, cutoffs, **kwargs)
    return {r["genome_id"]: r for r in ref + tgt}, stats


def leaf(name):
    return f"{name}|RED=1:0.1"


class TestDatabaseGaps(unittest.TestCase):
    """References with a blank rank but named lower ranks get a database-level name; targets near them are not 'new' there."""
    KNOWN = {"a1": full("", "Bigyra", "O1", "F1", "G1", "G1 a"), "a2": full("", "Bigyra", "O1", "F1", "G1", "G1 b"),
             "b": full("P", "C", "O2", "F2", "G2", "G2 b"), "t": ""}

    def test_single_subclade_names_the_gap_after_it_and_targets_inherit_it(self):
        nwk = f"((({leaf('a1')},{leaf('a2')})|RED=0.97:0.1,{leaf('t')})|RED=0.96:0.1,{leaf('b')})|RED=0.0;"
        rows, stats = run_full(nwk, self.KNOWN)
        for g in ("a1", "a2", "t"):
            self.assertEqual(at.parse_tax(rows[g]["taxonomy"])["phylum"], "Bigyra_p", g)
        self.assertNotEqual(rows["t"]["novelty"], "phylum")
        self.assertEqual([(r["rank"], r["name"], r["source"]) for r in stats["gaps"]], [("phylum", "Bigyra_p", "subclade")])

    def test_a_target_beside_a_gap_lineage_is_new_at_class_not_at_phylum(self):
        # joins the lineage at RED 0.55 (older than a class): new class, but the phylum is the lineage's own
        nwk = f"((({leaf('a1')},{leaf('a2')})|RED=0.97:0.1,{leaf('t')})|RED=0.55:0.1,{leaf('b')})|RED=0.0;"
        rows, _ = run_full(nwk, self.KNOWN)
        self.assertEqual(rows["t"]["novelty"], "class")

    def test_two_subclades_in_a_young_clade_get_one_generic_placeholder(self):
        known = {"x1": full("", "C1", "O1", "F1", "G1", "G1 a"), "x2": full("", "C1", "O1", "F1", "G1", "G1 b"),
                 "y1": full("", "C2", "O2", "F2", "G2", "G2 a"), "y2": full("", "C2", "O2", "F2", "G2", "G2 b"), "b": full("P", "C", "O3", "F3", "G3", "G3 b")}
        nwk = f"((({leaf('x1')},{leaf('x2')})|RED=0.9:0.1,({leaf('y1')},{leaf('y2')})|RED=0.9:0.1)|RED=0.55:0.1,{leaf('b')})|RED=0.0;"
        rows, stats = run_full(nwk, known)
        self.assertEqual({at.parse_tax(rows[g]["taxonomy"])["phylum"] for g in ("x1", "x2", "y1", "y2")}, {"Eukarya_p1"})
        self.assertEqual([(r["name"], r["source"]) for r in stats["gaps"]], [("Eukarya_p1", "generic")])

    def test_two_subclades_in_an_old_clade_are_separate_units(self):
        known = {"x1": full("", "C1", "O1", "F1", "G1", "G1 a"), "x2": full("", "C1", "O1", "F1", "G1", "G1 b"),
                 "y1": full("", "C2", "O2", "F2", "G2", "G2 a"), "y2": full("", "C2", "O2", "F2", "G2", "G2 b"), "b": full("P", "C", "O3", "F3", "G3", "G3 b")}
        nwk = f"((({leaf('x1')},{leaf('x2')})|RED=0.9:0.1,({leaf('y1')},{leaf('y2')})|RED=0.9:0.1)|RED=0.4:0.1,{leaf('b')})|RED=0.0;"   # 0.4 < phylum cutoff
        rows, _ = run_full(nwk, known)
        self.assertEqual(at.parse_tax(rows["x1"]["taxonomy"])["phylum"], "C1_p")
        self.assertEqual(at.parse_tax(rows["y1"]["taxonomy"])["phylum"], "C2_p")

    LIN = {"x1": [("Sar", "clade"), ("Stram", "clade"), ("C1", "class")], "x2": [("Sar", "clade"), ("Stram", "clade"), ("C1", "class")],
           "y1": [("Sar", "clade"), ("Stram", "clade"), ("C2", "class")], "y2": [("Sar", "clade"), ("Stram", "clade"), ("C2", "class")],
           "b": [("Sar", "clade"), ("Alv", "clade"), ("P", "phylum")]}
    KNOWN2 = {"x1": full("", "C1", "O1", "F1", "G1", "G1 a"), "x2": full("", "C1", "O1", "F1", "G1", "G1 b"),
              "y1": full("", "C2", "O2", "F2", "G2", "G2 a"), "y2": full("", "C2", "O2", "F2", "G2", "G2 b"), "b": full("P", "C", "O3", "F3", "G3", "G3 b")}
    NWK2 = f"((({leaf('x1')},{leaf('x2')})|RED=0.9:0.1,({leaf('y1')},{leaf('y2')})|RED=0.9:0.1)|RED=0.55:0.1,{leaf('b')})|RED=0.0;"

    def test_an_existing_clade_that_unites_the_members_is_preferred(self):
        rows, stats = run_full(self.NWK2, self.KNOWN2, lineages=self.LIN)
        # 'Sar' also contains b, which has a phylum, so it would swallow an established taxon; 'Stram' is the highest clean clade
        self.assertEqual({at.parse_tax(rows[g]["taxonomy"])["phylum"] for g in ("x1", "x2", "y1", "y2")}, {"Stram"})
        self.assertEqual(stats["gaps"][0]["source"], "ncbi_clade")

    def test_bucket_names_are_not_used_and_generic_names_carry_the_kingdom(self):
        lin = {g: [("Sar", "clade"), ("unclassified Stram", "clade"), (c, "class")] for g, c in (("x1", "C1"), ("x2", "C1"), ("y1", "C2"), ("y2", "C2"))}
        lin["b"] = [("Sar", "clade"), ("Alv", "clade"), ("P", "phylum")]
        kingdoms = {g: ("Sar", "ncbi_clade") for g in ("x1", "x2", "y1", "y2", "b")}
        rows, stats = run_full(self.NWK2, self.KNOWN2, lineages=lin, kingdom_info=kingdoms)
        self.assertEqual(stats["gaps"][0]["source"], "generic")
        self.assertEqual(stats["gaps"][0]["name"], "Sar_p1")

    def test_a_clade_containing_a_named_phylum_is_not_used(self):
        lin = dict(self.LIN, b=[("Sar", "clade"), ("Stram", "clade"), ("P", "phylum")])      # now Stram contains b as well
        rows, stats = run_full(self.NWK2, self.KNOWN2, lineages=lin)
        self.assertEqual(stats["gaps"][0]["source"], "generic")

    def test_names_do_not_depend_on_the_order_of_the_leaves(self):
        flipped = f"({leaf('b')},(({leaf('y2')},{leaf('y1')})|RED=0.9:0.1,({leaf('x2')},{leaf('x1')})|RED=0.9:0.1)|RED=0.55:0.1)|RED=0.0;"
        a, _ = run_full(self.NWK2, self.KNOWN2)
        b, _ = run_full(flipped, self.KNOWN2)
        for g in ("x1", "x2", "y1", "y2"):
            self.assertEqual(a[g]["taxonomy"], b[g]["taxonomy"], g)

    def test_database_names_are_never_changed_and_gap_names_do_not_collide(self):
        known = dict(self.KNOWN, c=full("Bigyra_p", "Z", "O9", "F9", "G9", "G9 c"))        # a real phylum already called Bigyra_p
        nwk = f"(((({leaf('a1')},{leaf('a2')})|RED=0.97:0.1,{leaf('t')})|RED=0.96:0.1,{leaf('c')})|RED=0.3:0.1,{leaf('b')})|RED=0.0;"
        rows, _ = run_full(nwk, known)
        self.assertEqual(at.parse_tax(rows["c"]["taxonomy"])["phylum"], "Bigyra_p")
        self.assertNotEqual(at.parse_tax(rows["a1"]["taxonomy"])["phylum"], "Bigyra_p")
        self.assertEqual(at.parse_tax(rows["a1"]["taxonomy"])["class"], "Bigyra")


class TestKingdom(unittest.TestCase):
    KNOWN = {f"f{i}": full("P", "C", "O", "F", "G", f"G f{i}") for i in range(4)} | {"s1": full("Q", "D", "N", "E", "H", "H s"), "t": "", "u": ""}
    INFO = {"f0": ("Fungi", "ncbi_kingdom"), "f1": ("Fungi", "ncbi_kingdom"), "f2": ("Fungi", "ncbi_kingdom"), "f3": ("Fungi", "ncbi_kingdom"), "s1": ("Sar", "ncbi_clade")}

    def test_target_takes_the_kingdom_of_its_references(self):
        nwk = f"(((({leaf('f0')},{leaf('f1')})|RED=0.9:0.1,{leaf('f2')},{leaf('f3')})|RED=0.8:0.1,{leaf('t')})|RED=0.7:0.1,{leaf('s1')},{leaf('u')})|RED=0.0;"
        _, stats = run_full(nwk, self.KNOWN, kingdom_info=self.INFO)
        k = {r["genome_id"]: r for r in stats["kingdom_rows"]}
        self.assertEqual((k["f0"]["kingdom"], k["f0"]["source"]), ("Fungi", "database:ncbi_kingdom"))
        self.assertEqual((k["t"]["kingdom"], k["t"]["source"]), ("Fungi", "inferred"))

    def test_an_ambiguous_neighbourhood_stays_blank(self):
        nwk = f"(({leaf('f0')},{leaf('s1')})|RED=0.5:0.1,{leaf('u')})|RED=0.0;"
        _, stats = run_full(nwk, self.KNOWN, kingdom_info=self.INFO)
        k = {r["genome_id"]: r for r in stats["kingdom_rows"]}
        self.assertEqual((k["u"]["kingdom"], k["u"]["source"]), ("", "ambiguous"))

    def test_kingdom_never_changes_novelty_or_the_taxonomy_string(self):
        nwk = f"((({leaf('f0')},{leaf('f1')})|RED=0.9:0.1,{leaf('t')})|RED=0.8:0.1,{leaf('s1')})|RED=0.0;"
        with_k, _ = run_full(nwk, self.KNOWN, kingdom_info=self.INFO)
        without, _ = run_full(nwk, self.KNOWN)
        self.assertEqual({g: r["taxonomy"] for g, r in with_k.items()}, {g: r["taxonomy"] for g, r in without.items()})
        self.assertTrue(all(r["taxonomy"].count(";") == 6 for r in with_k.values()))


class TestTolerantMixed(unittest.TestCase):
    def build(self, n=30):
        known = {f"a{i}": full("P1", "C1", "O1", "F1", "G1", f"G1 {i}") for i in range(n)}
        known["odd"] = full("P2", "C2", "O2", "F2", "G2", "G2 x"); known["t"] = ""
        leaves = ",".join(leaf(f"a{i}") for i in range(n))
        return f"(({leaves},{leaf('odd')})|RED=0.4:0.1,{leaf('t')})|RED=0.3;", known           # clade RED below the phylum cutoff: no majority naming

    def test_one_mislabelled_reference_makes_the_clade_ambiguous_by_default(self):
        nwk, known = self.build()
        rows, _ = run_full(nwk, known)
        self.assertNotIn(at.parse_tax(rows["t"]["taxonomy"])["phylum"], {"P1"})

    def test_with_a_purity_threshold_the_majority_label_is_used(self):
        nwk, known = self.build()
        rows, _ = run_full(nwk, known, mixed_purity=0.95)
        self.assertEqual(at.parse_tax(rows["t"]["taxonomy"])["phylum"], "P1")
        self.assertEqual(at.parse_tax(rows["odd"]["taxonomy"])["phylum"], "P2")           # the minority reference keeps its own label
