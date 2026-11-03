import csv
import gzip
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import annotation_qc as qc  # noqa: E402
import build_genome_list as bgl  # noqa: E402
import og_candidates as oc  # noqa: E402
import select_markers as sm  # noqa: E402

TAX = ("acc\tncbi_id\tphylum\ttax_status\n"
       "F1\t1\tAscomycota\tcomplete\nF2\t2\tBasidiomycota\tcomplete\nA1\t3\tChlorophyta\tcomplete\nP1\t4\t\tunresolved\nT1\t5\tCiliophora\tpartial\n")


class TestGenomeList(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root / "meta").mkdir()
        (self.root / "meta" / "tax.tsv").write_text(TAX)
        (self.root / "meta" / "manifest.paths").write_text(
            "outputs/genomes/fungi/F1.fasta.gz\noutputs/genomes/fungi/F2.fasta.gz\noutputs/genomes/algae/A1.fasta.gz\n"
            "outputs/genomes/p10k/P1.fasta.gz\noutputs/genomes/tsa/T1.fasta.gz\n# comment\n")
        (self.root / "ext_clusters.tsv").write_text("./Global/v1/genomes/E1.fasta\t./x\n./Global/v1/genomes/E2.fasta\t./y\n")
        (self.root / "ext_extra.paths").write_text("/abs/E3.fna\n")
        (self.root / "ext_tax.tsv").write_text("acc\tncbi_id\tphylum\ttax_status\nE1\t9\tAscomycota\tcomplete\n")
        self.config = {
            "genomes": {"metapackage_root": "meta", "metapackage_manifest": "meta/manifest.paths",
                        "taxonomy_mapping": "meta/tax.tsv", "external_taxonomy": "ext_tax.tsv",
                        "external": {"cluster_table": str(self.root / "ext_clusters.tsv"), "cluster_base_dir": "/data/deep",
                                     "manifest": "ext_extra.paths", "group_name": "external"}},
            "refset_by_phylum": {"Ascomycota": "ascomycota", "Basidiomycota": "basidiomycota", "Chlorophyta": "chlorophyta"}}

    def test_groups_refsets_and_external(self):
        rows = {r["genome_acc"]: r for r in bgl.build(self.config, root=self.root)}
        self.assertEqual({a: r["group"] for a, r in rows.items()},
                         {"F1": "fungi", "F2": "fungi", "A1": "algae", "P1": "p10k", "T1": "tsa", "E1": "external", "E2": "external", "E3": "external"})
        self.assertEqual(rows["F1"]["refset"], "ascomycota")
        self.assertEqual(rows["P1"]["refset"], "other")             # unresolved: no phylum
        self.assertEqual(rows["T1"]["refset"], "other")             # phylum without a refset
        self.assertEqual(rows["E1"]["genome_path"], "/data/deep/Global/v1/genomes/E1.fasta")
        self.assertEqual(rows["E1"]["refset"], "ascomycota")        # phylum from the external taxonomy
        self.assertEqual(rows["F1"]["genome_path"], str((self.root / "meta").resolve() / "outputs/genomes/fungi/F1.fasta.gz"))
        self.assertEqual(rows["E3"]["genome_path"], "/abs/E3.fna")
        self.assertEqual((rows["F1"]["taxid"], rows["E1"]["taxid"], rows["E2"]["taxid"]), ("1", "9", ""))

    def test_skip_phyla_leaves_animals_out(self):
        (self.root / "meta" / "tax.tsv").write_text(TAX + "Z1\t7\tChordata\tcomplete\n")
        with open(self.root / "meta" / "manifest.paths", "a") as h:
            h.write("outputs/genomes/ncbi/Z1.fasta.gz\n")
        self.config["skip_phyla"] = ["Chordata"]
        accs = {r["genome_acc"] for r in bgl.build(self.config, root=self.root)}
        self.assertNotIn("Z1", accs)
        self.assertIn("F1", accs)
        del self.config["skip_phyla"]
        self.assertIn("Z1", {r["genome_acc"] for r in bgl.build(self.config, root=self.root)})

    def test_limit_per_group_is_reproducible(self):
        a = bgl.build(self.config, limit_per_group=1, root=self.root)
        b = bgl.build(self.config, limit_per_group=1, root=self.root)
        self.assertEqual(a, b)
        self.assertEqual(sorted(r["group"] for r in a), ["algae", "external", "fungi", "p10k", "tsa"])

    def test_cli(self):
        (self.root / "c.yaml").write_text(yaml.safe_dump(self.config))
        bgl.main([str(self.root / "c.yaml"), str(self.root / "out" / "g.tsv"), "--root", str(self.root)])
        with open(self.root / "out" / "g.tsv") as h:
            self.assertEqual(len(list(csv.DictReader(h, delimiter="\t"))), 8)


def write_table(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("# header\n# Busco id\tStatus\n" + "".join(f"{m}\t{s}\tc\t1\t2\t+\t3\t4\n" for m, s in rows))


class TestQc(unittest.TestCase):
    def test_tables_and_presence(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            write_table(tmp / "busco" / "g1" / "full_table.tsv", [("b1", "Complete"), ("b2", "Duplicated"), ("b3", "Missing"), ("b3", "Missing")])
            (tmp / "busco_qc.tsv").write_text(f"group\tgenome_acc\tbusco_result\tcomplete_count\nfungi\tg1\t{tmp}/busco/g1/full_table.tsv\t1\n")
            write_table(tmp / "odb" / "fungi" / "g1" / "run_orthodb" / "full_table.tsv",
                        [("o1", "Complete"), ("o2", "Complete"), ("o3", "Fragmented"), ("o4", "Missing")])
            genomes = [{"group": "fungi", "genome_acc": "g1", "phylum": "Asco", "refset": "ascomycota", "tax_status": "complete"},
                       {"group": "fungi", "genome_acc": "g2", "phylum": "Asco", "refset": "ascomycota", "tax_status": "complete"}]
            n, nb, no = qc.run(genomes, [f"{tmp}/busco_qc.tsv@{tmp}", tmp / "absent.tsv"], tmp / "odb", tmp / "out")
            self.assertEqual((n, nb, no), (2, 1, 1))
            with open(tmp / "out" / "genome_stats.tsv") as h:
                rows = {r["genome_acc"]: r for r in csv.DictReader(h, delimiter="\t")}
            self.assertEqual((rows["g1"]["busco_n"], rows["g1"]["busco_complete"], rows["g1"]["busco_duplicated"], rows["g1"]["busco_missing"]), ("3", "1", "1", "1"))
            self.assertEqual((rows["g1"]["orthodb_n"], rows["g1"]["orthodb_complete"], rows["g1"]["orthodb_fragmented"]), ("4", "2", "1"))
            self.assertEqual(rows["g2"]["busco_n"], "")                      # no result: visible as empty
            with gzip.open(tmp / "out" / "presence_orthodb.tsv.gz", "rt") as h:
                self.assertEqual(h.read().split(), ["genome_acc", "marker", "g1", "o1", "g1", "o2"])
            with gzip.open(tmp / "out" / "presence_busco.tsv.gz", "rt") as h:
                self.assertEqual(h.read().split(), ["genome_acc", "marker", "g1", "b1"])
            with open(tmp / "out" / "marker_stats_orthodb.tsv") as h:
                ms = {r["marker"]: r for r in csv.DictReader(h, delimiter="\t")}
            self.assertEqual((ms["o1"]["searched"], ms["o1"]["complete"], ms["o3"]["fragmented"], ms["o4"]["missing"]), ("1", "1", "1", "1"))
            # the presence file feeds the selector directly
            p = sm.Presence.read(tmp / "out" / "presence_orthodb.tsv.gz", genomes=["g1", "g2"])
            self.assertEqual(p.markers, ["o1", "o2"])
            self.assertEqual((tmp / "out" / "clades.tsv").read_text().split(), ["genome_acc", "clade", "g1", "ascomycota", "g2", "ascomycota"])


class TestRelativeBusco(unittest.TestCase):
    def test_each_manifest_has_its_own_base(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            write_table(tmp / "meta" / "outputs" / "busco" / "g1" / "full_table.tsv", [("b1", "Complete")])
            write_table(tmp / "tree" / "output" / "busco" / "e1" / "full_table.tsv", [("b1", "Complete"), ("b2", "Complete")])
            (tmp / "meta_qc.tsv").write_text("group\tgenome_acc\tbusco_result\tcomplete_count\nfungi\tg1\toutputs/busco/g1/full_table.tsv\t1\n")
            (tmp / "tree_qc.tsv").write_text("group\tgenome_acc\tbusco_result\tcomplete_count\nexternal\te1\toutput/busco/e1/full_table.tsv\t2\n")
            tables = qc.busco_tables([f"{tmp}/meta_qc.tsv@{tmp}/meta", f"{tmp}/tree_qc.tsv@{tmp}/tree"])
            self.assertEqual(tables["g1"], f"{tmp}/meta/outputs/busco/g1/full_table.tsv")
            self.assertEqual(tables["e1"], f"{tmp}/tree/output/busco/e1/full_table.tsv")
            self.assertEqual(qc.summarise(tables["e1"], ("Complete",))[1], 2)
            # without @BASE the folder of the manifest is used
            self.assertEqual(qc.busco_tables([str(tmp / "meta_qc.tsv")])["g1"], f"{tmp}/outputs/busco/g1/full_table.tsv")


class TestManifest(unittest.TestCase):
    def test_manifest_lists_existing_runs_and_filters_groups(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            write_table(tmp / "odb" / "fungi" / "g1" / "run_orthodb" / "full_table.tsv", [("o1", "Complete"), ("o2", "Complete"), ("o3", "Missing")])
            write_table(tmp / "odb" / "external" / "e1" / "run_orthodb" / "full_table.tsv", [("o1", "Complete")])
            genomes = [{"group": "fungi", "genome_acc": "g1"}, {"group": "fungi", "genome_acc": "g2"}, {"group": "external", "genome_acc": "e1"}]
            out = tmp / "m.tsv"
            self.assertEqual(qc.write_manifest(genomes, tmp / "odb", out), 2)          # g2 has no run
            rows = list(csv.DictReader(open(out), delimiter="\t"))
            self.assertEqual([(r["group"], r["genome_acc"], r["complete_count"]) for r in rows], [("fungi", "g1", "2"), ("external", "e1", "1")])
            self.assertTrue(Path(rows[0]["busco_result"]).is_absolute())
            self.assertEqual(qc.write_manifest(genomes, tmp / "odb", out, groups={"fungi"}), 1)    # the metapackage skips external


class TestSplit(unittest.TestCase):
    def test_refsets(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "cand.tsv").write_text("og\tclades\nA\tEukaryota,Fungi\nB\tChlorophyta\nC\tAscomycota\n")
            (tmp / "refs.faa").write_text(">g1|A\nMK\n>g2|B\nMM\n>g3|C\nMC\nMD\n>g4|A\nMN\n")
            counts = oc.split_refsets(tmp / "refs.faa", tmp / "cand.tsv", {"fungi": ["Eukaryota", "Fungi"], "asco": ["Fungi", "Ascomycota"], "alga": ["Chlorophyta"]}, tmp / "out")
            self.assertEqual(counts, {"fungi": (1, 2), "asco": (2, 3), "alga": (1, 1)})
            self.assertEqual((tmp / "out" / "alga.faa").read_text(), ">g2|B\nMM\n")
            self.assertEqual((tmp / "out" / "asco.faa").read_text(), ">g1|A\nMK\n>g3|C\nMC\nMD\n>g4|A\nMN\n")


if __name__ == "__main__":
    unittest.main()
