import csv
import re
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
import busco_panel as bpn  # noqa: E402


def tax(acc, phylum, family, status="complete"):
    return {"acc": acc, "phylum": phylum, "class": "c", "order": "o", "family": family, "genus": "g", "species": "s", "tax_status": status}


def stat(acc, mb, n50=100000):
    return {"genome_acc": acc, "size_bp": str(int(mb * 1e6)), "contig_n50": str(n50)}


class TestPool(unittest.TestCase):
    def setUp(self):
        self.manifest = bpn.manifest_genomes(["outputs/genomes/ncbi/A1.fasta.gz", "outputs/genomes/ncbi/A2.fasta.gz", "outputs/genomes/fungi/B1.fasta.gz",
                                              "outputs/genomes/tsa/T1.fasta.gz", "outputs/genomes/ncbi/C1.fasta.gz", "outputs/genomes/ncbi/D1.fasta.gz",
                                              "outputs/genomes/ncbi/E1.fasta.gz", "", "# comment"], "/root")

    def test_manifest(self):
        self.assertEqual(self.manifest["A1"], ("ncbi", "/root/outputs/genomes/ncbi/A1.fasta.gz"))
        self.assertEqual(self.manifest["B1"][0], "fungi")
        self.assertEqual(len(self.manifest), 7)

    def test_pool_filters(self):
        taxonomy = [tax("A1", "Chordata", "F1"), tax("A2", "Chordata", "F1"), tax("B1", "Ascomycota", "F2"), tax("T1", "Chordata", "F3"), tax("C1", "Chordata", ""),
                    tax("D1", "Chordata", "F4", "partial"), tax("E1", "Chordata", "F5"), tax("Z9", "Chordata", "F6")]
        stats = [stat("A1", 100), stat("A2", 3), stat("B1", 30, 0), stat("T1", 50), stat("C1", 50), stat("D1", 50), stat("E1", 80, n50=5000)]
        pool = bpn.reference_pool(taxonomy, stats, self.manifest, min_mb=5, max_mb=0, min_n50=20000)
        # A2 too small, T1 is TSA, C1 has no family, D1 is partial, E1 has too low an N50, Z9 was not downloaded
        self.assertEqual(sorted(r["genome_acc"] for r in pool), ["A1", "B1"])
        b1 = next(r for r in pool if r["genome_acc"] == "B1")
        self.assertEqual(b1["contig_n50"], 0)                                          # unknown N50 kept
        no_filter = bpn.reference_pool(taxonomy, stats, self.manifest, min_mb=5, max_mb=0, min_n50=0)
        self.assertEqual(sorted(r["genome_acc"] for r in no_filter), ["A1", "B1", "E1"])         # the fragmented-only family E1 is back
        skipped = bpn.reference_pool(taxonomy, stats, self.manifest, min_mb=5, max_mb=0, min_n50=0, skip_phyla={"Chordata"})
        self.assertEqual([r["genome_acc"] for r in skipped], ["B1"])                              # animals and land plants left out
        capped = bpn.reference_pool(taxonomy, stats, self.manifest, min_mb=5, max_mb=50, min_n50=20000)
        self.assertEqual([r["genome_acc"] for r in capped], ["B1"])


def pool_of(n_families=30, per_family=3):
    rows = []
    for f in range(n_families):
        for g in range(per_family):
            rows.append({"stratum": "reference", "genome_acc": f"F{f}_{g}", "family": f"F{f}", "genome_path": f"/x/F{f}_{g}.fa", "genome_mb": 10.0 + f + g, "phylum": "Chordata",
                         "contig_n50": 50000, "group": "ncbi"})
    return rows


class TestOnePerFamily(unittest.TestCase):
    def test_one_per_family(self):
        chosen = bpn.pick_one_per_family(pool_of(), seed=1, usable=lambda p: True)
        self.assertEqual(len(chosen), 30)
        self.assertEqual(len({r["family"] for r in chosen}), 30)

    def test_deterministic_and_order_independent(self):
        pool = pool_of()
        a = [r["genome_acc"] for r in bpn.pick_one_per_family(pool, 1, lambda p: True)]
        b = [r["genome_acc"] for r in bpn.pick_one_per_family(list(reversed(pool)), 1, lambda p: True)]
        self.assertEqual(a, b)
        c = [r["genome_acc"] for r in bpn.pick_one_per_family(pool, 2, lambda p: True)]
        self.assertNotEqual(a, c)

    def test_uniform_not_best_quality(self):
        pool = pool_of(n_families=1, per_family=4)
        picked = {bpn.pick_one_per_family(pool, seed, lambda p: True)[0]["genome_acc"] for seed in range(60)}
        self.assertEqual(picked, {"F0_0", "F0_1", "F0_2", "F0_3"})                    # every genome of the family is chosen by some seed: no preference

    def test_skips_missing_files(self):
        pool = pool_of(n_families=1, per_family=3)
        first = bpn.pick_one_per_family(pool, 1, lambda p: True)[0]["genome_acc"]
        second = bpn.pick_one_per_family(pool, 1, lambda p: not p.endswith(f"{first}.fa"))[0]["genome_acc"]
        self.assertNotEqual(first, second)
        self.assertEqual(bpn.pick_one_per_family(pool, 1, lambda p: False), [])

    def test_default_usable_checks_the_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            empty, full = Path(tmp) / "a.fa", Path(tmp) / "b.fa"
            empty.write_text("")
            full.write_text(">x\nACGT\n")
            pool = [{"family": "F", "genome_acc": "a", "genome_path": str(empty)}, {"family": "F", "genome_acc": "b", "genome_path": str(full)}]
            self.assertEqual([r["genome_acc"] for r in bpn.pick_one_per_family(pool, 1)], ["b"])


class TestLabels(unittest.TestCase):
    def test_major_group_and_clade(self):
        self.assertEqual(bpn.major_group("Chordata"), "Metazoa")
        self.assertEqual(bpn.major_group("Ascomycota"), "Fungi")
        self.assertEqual(bpn.major_group("Chlorophyta"), "Viridiplantae")
        self.assertEqual(bpn.major_group("Apicomplexa"), "Other eukaryotes")
        self.assertEqual(bpn.major_group(""), "Other eukaryotes")
        rows = ([{"stratum": "reference", "phylum": "Chordata"} for _ in range(25)]
                + [{"stratum": "reference", "phylum": "Porifera"}, {"stratum": "reference", "phylum": "Apicomplexa"}, {"stratum": "bin_chicken", "phylum": ""}])
        bpn.add_labels(rows)
        self.assertEqual(rows[0]["clade"], "Chordata")
        self.assertEqual(rows[25]["clade"], "other Metazoa")
        self.assertEqual(rows[26]["clade"], "other eukaryotes")

    def test_agrees_with_the_genome_database_notebook(self):
        text = (HERE.parents[1] / "metapackage_workflow" / "notebooks" / "build_genome_database.py").read_text()
        for name in ("METAZOA", "FUNGI", "VIRIDIPLANTAE"):
            block = re.search(name + r" = \{(.*?)\}", text, re.S).group(1)
            theirs = set(re.findall(r'"([A-Za-z]+)"', block))
            self.assertEqual(theirs, getattr(bpn, name), name)


class TestBinChicken(unittest.TestCase):
    def test_subset_and_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            external = []
            for i in range(10):
                path = Path(tmp) / f"m{i}.fasta"
                path.write_text("" if i == 3 else ">x\n" + "A" * (1000 * (i + 1)) + "\n")
                external.append({"group": "external", "genome_acc": f"m{i}", "genome_path": str(path)})
            rows = bpn.bin_chicken(external)
            self.assertEqual(len(rows), 9)                                       # the empty file is dropped
            self.assertTrue(all(r["stratum"] == "bin_chicken" and r["source"] == "external" for r in rows))
            some = bpn.bin_chicken(external, n=4, seed=1)
            self.assertEqual(len(some), 4)
            self.assertEqual([r["genome_acc"] for r in some], [r["genome_acc"] for r in bpn.bin_chicken(external, n=4, seed=1)])
            extra = bpn.bin_chicken(external, unresolved=[{"group": "p10k", "genome_acc": "u1", "genome_path": str(Path(tmp) / "m0.fasta"), "phylum": "X", "genome_mb": "123.4"}])
            self.assertEqual(sorted(r["source"] for r in extra).count("unresolved_p10k"), 1)
            self.assertEqual(next(r for r in extra if r["genome_acc"] == "u1")["genome_mb"], 123.4)         # the assembly size, not the file size


def synthetic_panel():
    rows, k = [], 0
    for phyla in (["Chordata", "Arthropoda", "Mollusca"], ["Ascomycota", "Basidiomycota"], ["Streptophyta", "Chlorophyta"], ["Apicomplexa", "Ciliophora", "Rhodophyta"]):
        for phylum in phyla:
            for _ in range(25):
                k += 1
                rows.append({"stratum": "reference", "genome_acc": f"R{k}", "group": "ncbi", "genome_path": f"/x/R{k}.fa", "phylum": phylum, "class": "", "order": "", "family": f"F{k}", "genus": "",
                             "species": "", "tax_status": "complete", "genome_mb": float(20 + (k * 37) % 1500), "contig_n50": 1, "source": "ncbi"})
    for i in range(30):
        rows.append({"stratum": "bin_chicken", "genome_acc": f"B{i}", "group": "external", "genome_path": f"/x/B{i}.fa", "phylum": "", "class": "", "order": "", "family": "", "genus": "", "species": "",
                     "tax_status": "", "genome_mb": 2.0 + i, "contig_n50": 0, "source": "external"})
    return bpn.add_labels(rows)


class TestTestSubset(unittest.TestCase):
    def test_spread(self):
        panel = synthetic_panel()
        subset = bpn.test_subset(panel, 12, 6, max_mb=900)
        ref = [r for r in subset if r["stratum"] == "reference"]
        bc = [r for r in subset if r["stratum"] == "bin_chicken"]
        self.assertEqual((len(ref), len(bc)), (12, 6))
        self.assertEqual({r["major_group"] for r in ref}, {"Metazoa", "Fungi", "Viridiplantae", "Other eukaryotes"})
        self.assertTrue(all(r["genome_mb"] <= 900 for r in ref))
        self.assertEqual(len({r["genome_acc"] for r in subset}), 18)
        self.assertEqual(min(r["genome_mb"] for r in bc), 2.0)                       # smallest and largest Bin Chicken genome are in
        self.assertEqual(max(r["genome_mb"] for r in bc), 31.0)
        sizes = sorted(r["genome_mb"] for r in ref)
        self.assertLess(sizes[0], 200)                                                # small and large genomes both appear
        self.assertGreater(sizes[-1], 500)
        self.assertTrue({r["genome_acc"] for r in subset} <= {r["genome_acc"] for r in panel})     # a subset of the SAME panel: a full run reuses the pilot
        self.assertEqual([r["genome_acc"] for r in subset], [r["genome_acc"] for r in bpn.test_subset(panel, 12, 6, 900)])

    def test_small_panel(self):
        subset = bpn.test_subset(synthetic_panel()[:5], 12, 6, 900)
        self.assertLessEqual(len(subset), 5)


class TestCeiling(unittest.TestCase):
    def test_candidates(self):
        panel = [{"genome_acc": "GCA_1.1", "group": "p10k", "genome_path": "/x", "stratum": "reference", "major_group": "Fungi", "clade": "Ascomycota", "genome_mb": 30.0},
                 {"genome_acc": "GCA_2.1", "group": "ncbi", "genome_path": "/x", "stratum": "reference", "major_group": "Metazoa", "clade": "Chordata", "genome_mb": 900.0},
                 {"genome_acc": "GCA_3.1", "group": "ncbi", "genome_path": "/x", "stratum": "reference", "major_group": "Metazoa", "clade": "Chordata", "genome_mb": 900.0}]
        p10k = [{"Accession": "GCA_1.1", "Scientific name": "Foo bar", "Genome size (Mbp)": "30", "GFF": "http://a/gff", "Protein": "http://a/faa"}]
        refseq = [{"assembly_accession": "GCF_2.1", "gbrs_paired_asm": "GCA_2.1", "paired_asm_comp": "identical", "version_status": "latest", "excluded_from_refseq": "na",
                   "annotation_provider": "NCBI RefSeq", "ftp_path": "https://ftp/x/GCF_2.1_Asm", "genome_size": "900000000", "protein_coding_gene_count": "20000", "organism_name": "Baz qux",
                   "annotation_name": "ann", "bioproject": "PRJ", "pubmed_id": ""}]
        out = bpn.ceiling_candidates(panel, p10k, refseq)
        self.assertEqual([r["genome_acc"] for r in out], ["GCA_1.1", "GCA_2.1"])
        self.assertEqual(out[0]["protein_url"], "http://a/faa")
        self.assertEqual(out[1]["protein_url"], "https://ftp/x/GCF_2.1_Asm/GCF_2.1_Asm_protein.faa.gz")
        self.assertEqual(out[1]["source"], "refseq")


class TestSelectCommand(unittest.TestCase):
    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            root = tmp / "mp"
            (root / "outputs" / "genomes" / "ncbi").mkdir(parents=True)
            taxonomy, stats, lines = [], [], []
            for f in range(6):
                for g in range(2):
                    acc = f"GCA_{f}{g}.1"
                    (root / "outputs" / "genomes" / "ncbi" / f"{acc}.fasta.gz").write_text("x")
                    lines.append(f"outputs/genomes/ncbi/{acc}.fasta.gz")
                    taxonomy.append(tax(acc, "Chordata" if f < 3 else "Ascomycota", f"Fam{f}"))
                    stats.append(stat(acc, 50 + f))
            taxonomy.append(tax("GCA_unres.1", "", "", "unresolved"))
            (root / "outputs" / "genomes" / "ncbi" / "GCA_unres.1.fasta.gz").write_text("x")
            lines.append("outputs/genomes/ncbi/GCA_unres.1.fasta.gz")
            external, ext_fa = tmp / "ext.tsv", tmp / "m1.fasta"
            ext_fa.write_text(">a\nACGT\n")
            external.write_text(f"group\tgenome_acc\tgenome_path\nexternal\tm1\t{ext_fa}\n")

            def write(path, rows, cols):
                with open(path, "w", newline="") as handle:
                    w = csv.DictWriter(handle, fieldnames=cols, delimiter="\t")
                    w.writeheader()
                    w.writerows(rows)
            write(tmp / "tax.tsv", taxonomy, ["acc", "phylum", "class", "order", "family", "genus", "species", "tax_status"])
            write(tmp / "stats.tsv", stats, ["genome_acc", "size_bp", "contig_n50"])
            (tmp / "manifest.paths").write_text("\n".join(lines) + "\n")
            args = ["select", "--taxonomy", str(tmp / "tax.tsv"), "--stats", str(tmp / "stats.tsv"), "--manifest", str(tmp / "manifest.paths"), "--root", str(root),
                    "--external", str(external), "--out", str(tmp / "panel.tsv"), "--summary", str(tmp / "summary.txt")]
            bpn.main(args)
            rows = bpn.read_panel(tmp / "panel.tsv")
            self.assertEqual(sum(r["stratum"] == "reference" for r in rows), 6)
            self.assertEqual(sum(r["stratum"] == "bin_chicken" for r in rows), 1)
            self.assertIn("6 reference genomes", (tmp / "summary.txt").read_text())
            bpn.main(args + ["--skip-phyla", "Chordata"])
            self.assertEqual(sorted(r["phylum"] for r in bpn.read_panel(tmp / "panel.tsv") if r["stratum"] == "reference"), ["Ascomycota"] * 3)
            bpn.main(args + ["--include-unresolved"])
            rows = bpn.read_panel(tmp / "panel.tsv")
            self.assertEqual(sorted(r["source"] for r in rows if r["stratum"] == "bin_chicken"), ["external", "unresolved_p10k"])


if __name__ == "__main__":
    unittest.main()
