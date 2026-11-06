import csv
import io
import json
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import benchmark_panel as bp  # noqa: E402


def rec(acc, family, phylum="Asco", tier="rna", mb=30.0, n50=100000, level="Scaffold", category="", genus="g"):
    return {"genome_acc": acc, "group": "ncbi", "phylum": phylum, "class": "c", "order": "o", "family": family, "genus": genus, "species": "g s",
            "taxid": "1", "genome_mb": mb, "contig_n50": n50, "assembly_level": level, "refseq_category": category, "truth_tier": tier,
            "annotation_source": "", "annotation_pubmed": ""}


def world():
    """40 families: 30 Asco (20 with RNA truth), 8 Basidio (4 with RNA), 2 Chloro (1 with RNA)."""
    out = []
    for i in range(30):
        out.append(rec(f"A{i}a", f"FA{i}", "Asco", "rna" if i < 20 else ""))
        out.append(rec(f"A{i}b", f"FA{i}", "Asco", ""))
    for i in range(8):
        out.append(rec(f"B{i}", f"FB{i}", "Basidio", "curated+rna" if i < 4 else "curated"))
    out.append(rec("C0", "FC0", "Chloro", "refseq+rna"))
    out.append(rec("C1", "FC1", "Chloro", "long_read"))
    return out


class TestTruthTier(unittest.TestCase):
    def test_order(self):
        t = lambda **k: bp.truth_tier({a: ("yes" if v else "no") for a, v in k.items()})
        self.assertEqual(t(refseq=True, curated=True, junction_split=True, long_read=False), "refseq+rna")
        self.assertEqual(t(refseq=True, curated=True, junction_split=False, long_read=False), "refseq")
        self.assertEqual(t(refseq=False, curated=True, junction_split=True, long_read=True), "curated+rna")
        self.assertEqual(t(refseq=False, curated=False, junction_split=True, long_read=False), "rna")
        self.assertEqual(t(refseq=False, curated=True, junction_split=False, long_read=False), "curated")
        self.assertEqual(t(refseq=False, curated=False, junction_split=False, long_read=True), "long_read")
        self.assertEqual(t(refseq=False, curated=False, junction_split=False, long_read=False), "")


class TestAllocate(unittest.TestCase):
    def test_one_each_then_proportional(self):
        q = bp.allocate({"A": 100, "B": 10, "C": 1}, 12)
        self.assertEqual(sum(q.values()), 12)
        self.assertTrue(all(v >= 1 for v in q.values()))
        self.assertGreater(q["A"], q["B"])

    def test_capped_by_availability(self):
        q = bp.allocate({"A": 3, "B": 2}, 50)
        self.assertEqual(q, {"A": 3, "B": 2})

    def test_fewer_slots_than_phyla_goes_to_the_biggest(self):
        q = bp.allocate({"A": 9, "B": 5, "C": 1}, 2)
        self.assertEqual(q, {"A": 1, "B": 1, "C": 0})


class TestSelect(unittest.TestCase):
    def setUp(self):
        self.rows = bp.select_panels(world(), panel_a=10, panel_b=12, seed=3)

    def test_one_genome_per_family_and_panel(self):
        fams = Counter(r["family"] for r in self.rows)
        self.assertEqual(max(fams.values()), 1)                                  # A and B never share a family when B has enough others
        self.assertEqual(Counter(r["panel"] for r in self.rows), {"A": 10, "B": 12})
        self.assertEqual(len({r["genome_acc"] for r in self.rows}), 22)

    def test_panel_a_needs_rna_truth_and_takes_the_best_genome(self):
        a = [r for r in self.rows if r["panel"] == "A"]
        self.assertTrue(all(r["truth_tier"] in bp.RNA_TIERS for r in a))
        self.assertTrue(all(r["genome_acc"].endswith("a") or r["genome_acc"][0] in "BC" for r in a))     # never the genome without truth
        self.assertNotIn("C1", {r["genome_acc"] for r in a})                     # long reads only: not independent truth

    def test_phylum_strata(self):
        a = Counter(r["phylum"] for r in self.rows if r["panel"] == "A")
        self.assertEqual(set(a), {"Asco", "Basidio", "Chloro"})                  # every phylum with an eligible family is represented
        self.assertGreater(a["Asco"], a["Basidio"])

    def test_deterministic_and_seeded(self):
        again = bp.select_panels(world(), panel_a=10, panel_b=12, seed=3)
        self.assertEqual([r["genome_acc"] for r in self.rows], [r["genome_acc"] for r in again])
        other = bp.select_panels(world(), panel_a=10, panel_b=12, seed=4)
        self.assertNotEqual({r["genome_acc"] for r in self.rows}, {r["genome_acc"] for r in other})

    def test_allow_no_rna(self):
        rows = bp.select_panels(world(), panel_a=60, panel_b=0, seed=1, require_rna=False)
        self.assertIn("C1", {r["genome_acc"] for r in rows})

    def test_size_and_assembly_filters(self):
        recs = [rec("small", "F1", mb=2.0), rec("big", "F2", mb=900.0), rec("frag", "F3", n50=500), rec("jgi", "F4", n50=0), rec("ok", "F5")]
        rows = bp.select_panels(recs, panel_a=10, panel_b=0, seed=1, min_mb=5, max_mb=250, min_n50=20000)
        self.assertEqual({r["genome_acc"] for r in rows}, {"jgi", "ok"})         # N50 0 = unknown, kept

    def test_best_assembly_wins_within_a_family(self):
        recs = [rec("low", "F1", n50=30000, level="Contig"), rec("high", "F1", n50=900000, level="Chromosome"), rec("mid", "F1", n50=500000, level="Scaffold")]
        rows = bp.select_panels(recs, panel_a=1, panel_b=0)
        self.assertEqual(rows[0]["genome_acc"], "high")

    def test_better_truth_beats_better_assembly(self):
        recs = [rec("rs", "F1", tier="refseq+rna", n50=30000, level="Contig"), rec("plain", "F1", tier="rna", n50=900000, level="Chromosome")]
        self.assertEqual(bp.select_panels(recs, panel_a=1, panel_b=0)[0]["genome_acc"], "rs")

    def test_b_falls_back_to_another_genome_of_an_a_family(self):
        recs = [rec("x1", "F1"), rec("x2", "F1")]
        rows = bp.select_panels(recs, panel_a=1, panel_b=1)
        self.assertEqual(sorted(r["panel"] for r in rows), ["A", "B"])
        self.assertEqual(len({r["genome_acc"] for r in rows}), 2)


class TestDiscovery(unittest.TestCase):
    def world(self):
        out = []
        for i in range(5):                                            # family F0: 5 genera, 2 genomes in genus G0
            out.append(rec(f"F0G{i}", "F0", genus=f"G{i}"))
        out.append(rec("F0G0b", "F0", genus="G0", n50=900000, level="Chromosome"))
        out += [rec("F1G0", "F1", genus="H0"), rec("F1G1", "F1", genus="H1")]            # two genera
        out.append(rec("F2G0", "F2", genus="K0", phylum="Basidio"))                     # one genus
        out.append(rec("F3G0", "F3", genus="", phylum="Basidio"))                       # no genus: not usable
        out.append(rec("F4G0", "F4", genus="L0", mb=900.0))                              # too big
        return out

    def test_up_to_three_genera_one_genome_each(self):
        rows = bp.select_discovery(self.world(), genera_per_family=3, seed=1)
        by = Counter(r["family"] for r in rows)
        self.assertEqual(dict(by), {"F0": 3, "F1": 2, "F2": 1})
        self.assertEqual(len({(r["family"], r["genus"]) for r in rows}), len(rows))                 # one genome per genus
        f0 = [r for r in rows if r["family"] == "F0"]
        self.assertEqual(sorted(r["genus_rank"] for r in f0), [1, 2, 3])
        self.assertEqual({(r["genera_sampled"], r["genera_in_family"]) for r in f0}, {(3, 5)})
        self.assertEqual({r["panel"] for r in rows}, {"D"})

    def test_best_assembly_represents_the_genus(self):
        for seed in range(6):
            rows = bp.select_discovery(self.world(), genera_per_family=5, seed=seed)
            g0 = [r for r in rows if r["family"] == "F0" and r["genus"] == "G0"]
            self.assertEqual([r["genome_acc"] for r in g0], ["F0G0b"])

    def test_deterministic_and_seeded(self):
        a = [r["genome_acc"] for r in bp.select_discovery(self.world(), 2, seed=1)]
        self.assertEqual(a, [r["genome_acc"] for r in bp.select_discovery(self.world(), 2, seed=1)])
        picks = {tuple(sorted(r["genus"] for r in bp.select_discovery(self.world(), 2, seed=s) if r["family"] == "F0")) for s in range(8)}
        self.assertGreater(len(picks), 1)

    def test_max_families_keeps_phylum_quotas(self):
        rows = bp.select_discovery(self.world(), 3, max_families=2, seed=1)
        self.assertEqual(len({r["family"] for r in rows}), 2)
        self.assertEqual({r["phylum"] for r in rows}, {"Asco", "Basidio"})

    def test_cli_writes_extra_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            scan = [{"genome_acc": f"G{i}", "group": "ncbi", "taxid": "1", "phylum": "P", "class": "c", "order": "o", "family": "F", "genus": f"g{i}", "species": "s"} for i in range(4)]
            stats = [{"genome_acc": f"G{i}", "size_bp": "30000000", "contig_n50": "100000", "assembly_level": "Scaffold", "refseq_category": ""} for i in range(4)]
            for name, rows in (("scan", scan), ("stats", stats), ("flags", [{"genome_acc": "G0"}])):
                with open(tmp / f"{name}.tsv", "w", newline="") as h:
                    w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t")
                    w.writeheader(); w.writerows(rows)
            bp.main(["discovery", "--scan", str(tmp / "scan.tsv"), "--flags", str(tmp / "flags.tsv"), "--stats", str(tmp / "stats.tsv"),
                     "--out", str(tmp / "d.tsv"), "--summary", str(tmp / "d.txt")])
            out = bp.read_tsv(tmp / "d.tsv")
            self.assertEqual(len(out), 3)
            self.assertEqual(list(out[0])[-3:], bp.DISCOVERY_EXTRA)
            self.assertIn("discovery set: 3 genomes in 1 families", (tmp / "d.txt").read_text())


class TestFilesAndProvenance(unittest.TestCase):
    def test_merge_and_roundtrip(self):
        scan = [{"genome_acc": "G1", "group": "ncbi", "taxid": "1", "phylum": "P", "class": "c", "order": "o", "family": "F", "genus": "g", "species": "g s",
                 "ena_runs": "5", "short_gbp": "10", "short_runs_ge_0.5gbp": "5", "short_studies": "2", "long_runs": "0", "junction_split": "yes",
                 "long_read": "no", "refseq": "no", "curated": "yes", "any_truth": "yes"},
                {"genome_acc": "G2", "group": "ncbi", "phylum": "P", "family": "F", "junction_split": "no"}]
        flags = [{"genome_acc": "G1", "refseq_pair": "no", "jgi_published": "yes", "jgi_pubmed": "123", "p10k_gff": "no", "p10k_refseq_gff": "no"}]
        stats = [{"genome_acc": "G1", "size_bp": "30000000", "contig_n50": "250000.0", "assembly_level": "Scaffold", "refseq_category": ""}]
        merged = bp.merge(scan, flags, stats, [{"genome_acc": "G1", "genome_path": "/g/G1.fa.gz", "refset": "ascomycota"}])
        self.assertEqual(len(merged), 1)                                          # G2 has no assembly statistics
        r = merged[0]
        self.assertEqual((r["genome_path"], r["refset"]), ("/g/G1.fa.gz", "ascomycota"))
        self.assertEqual((r["genome_mb"], r["contig_n50"], r["truth_tier"], r["annotation_source"], r["annotation_pubmed"]), (30.0, 250000, "curated+rna", "jgi", "123"))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "p.tsv"
            bp.write_panel([{**r, "panel": "A"}], path)
            back = bp.read_tsv(path)
            self.assertEqual(list(back[0]), bp.COLUMNS)
            self.assertEqual(back[0]["genome_acc"], "G1")

    REPORT = {"assembly_info": {"bioproject_lineage": [{"bioprojects": [{"accession": "PRJNA1"}, {"accession": "PRJNA2"}]}, {"bioprojects": [{"accession": "PRJNA1"}]}],
                                "sequencing_tech": "PacBio", "assembly_method": "Canu"},
              "annotation_info": {"pipeline": "NCBI Eukaryotic Genome Annotation Pipeline", "method": "Best-placed RefSeq; Gnomon"}}

    def test_parse_report(self):
        f = bp.parse_report(self.REPORT)
        self.assertEqual(f["bioproject"], "PRJNA1;PRJNA2")
        self.assertEqual((f["annotation_pipeline"], f["annotation_method"]), ("NCBI Eukaryotic Genome Annotation Pipeline", "Best-placed RefSeq; Gnomon"))
        self.assertEqual(set(bp.parse_report({}).values()), {""})

    def test_add_provenance_tolerates_failures(self):
        rows = [{"panel": "A", "genome_acc": "GCA_1.1"}, {"panel": "A", "genome_acc": "GCA_2.1"}, {"panel": "A", "genome_acc": "Aalte1"}, {"panel": "B", "genome_acc": "GCA_3.1"}]
        calls = []

        def fetch(acc):
            calls.append(acc)
            return self.REPORT if acc == "GCA_1.1" else None

        n = bp.add_provenance(rows, fetch=fetch, only="A")
        self.assertEqual((n, calls), (1, ["GCA_1.1", "GCA_2.1"]))                 # JGI id and panel B skipped
        self.assertEqual(rows[0]["bioproject"], "PRJNA1;PRJNA2")
        self.assertNotIn("bioproject", rows[1])

    def test_refseq_twin_supplies_the_annotation(self):
        genbank = {"paired_accession": "GCF_9.1", "assembly_info": {"bioproject_lineage": [{"bioprojects": [{"accession": "PRJNA7"}]}]}}
        refseq = {"assembly_info": {}, "annotation_info": {"pipeline": "NCBI Eukaryotic Genome Annotation Pipeline", "method": "Gnomon"}}
        rows = [{"panel": "A", "genome_acc": "GCA_9.1", "annotation_source": "refseq"}, {"panel": "A", "genome_acc": "GCA_8.1", "annotation_source": "jgi"}]
        bp.add_provenance(rows, fetch=lambda acc: genbank if acc.startswith("GCA") else refseq)
        self.assertEqual((rows[0]["bioproject"], rows[0]["annotation_method"], rows[0]["annotation_accession"]), ("PRJNA7", "Gnomon", "GCF_9.1"))
        self.assertNotIn("annotation_accession", rows[1])                         # not a RefSeq truth: the GenBank record is not replaced

    def test_fetch_report_retries_then_gives_up(self):
        attempts = []

        def failing(request, timeout):
            attempts.append(1)
            raise OSError("HTTP 500")

        self.assertIsNone(bp.fetch_report("GCA_1.1", retries=3, pause=0, urlopen=failing))
        self.assertEqual(len(attempts), 3)

        def ok(request, timeout):
            return io.BytesIO(json.dumps({"reports": [self.REPORT]}).encode())

        self.assertEqual(bp.fetch_report("GCA_1.1", pause=0, urlopen=ok)["annotation_info"]["pipeline"], self.REPORT["annotation_info"]["pipeline"])


if __name__ == "__main__":
    unittest.main()
