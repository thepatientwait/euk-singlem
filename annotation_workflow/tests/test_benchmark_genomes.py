import csv
import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import benchmark_genomes as bg  # noqa: E402

P10K = [
    {"Accession": "A1", "Scientific name": "Theileria orientalis", "Genome size (Mbp)": "9.2", "GFF": "https://x/a.gff.gz", "Protein": "https://x/a.faa.gz"},
    {"Accession": "A2", "Scientific name": "Babesia bovis", "Genome size (Mbp)": "8.2", "GFF": "https://x/b.gff.gz", "Protein": "https://x/b.faa.gz"},
    {"Accession": "A3", "Scientific name": "Plasmodium vivax", "Genome size (Mbp)": "27", "GFF": "-", "Protein": "-"},         # no annotation
    {"Accession": "A4", "Scientific name": "Huge protist", "Genome size (Mbp)": "900", "GFF": "https://x/c.gff.gz", "Protein": "https://x/c.faa.gz"},
    {"Accession": "A5", "Scientific name": "Tiny thing", "Genome size (Mbp)": "0.003", "GFF": "https://x/d.gff.gz", "Protein": "https://x/d.faa.gz"},
    {"Accession": "A6", "Scientific name": "Navicula pelliculosa", "Genome size (Mbp)": "40", "GFF": "https://x/e.gff.gz", "Protein": "https://x/e.faa.gz"},
]
GENOMES = [{"genome_acc": a, "group": "p10k", "refset": r, "genome_path": f"/g/{a}.fa"} for a, r in
           (("A1", "alveolata"), ("A2", "alveolata"), ("A3", "alveolata"), ("A4", "other"), ("A5", "other"), ("A6", "stramenopiles"), ("Z9", "fungi"))]
SPECIES = [["5874", "5874_0", "Theileria orientalis", "GCA_1", "5000", "4000", "C"], ["5875", "5875_0", "Theileria parva", "GCA_2", "1", "1", "C"],
           ["5866", "5866_0", "Babesia bovis", "GCA_3", "1", "1", "C"], ["5874", "5874_1", "Theileria orientalis strain X", "", "1", "1", "C"],
           ["1", "1_0", "Navicula sp.", "", "1", "1", "C"]]


class TestSelect(unittest.TestCase):
    def test_annotated_genomes_within_size_limits(self):
        rows = bg.select(GENOMES, P10K, per_refset=5, min_mb=5, max_mb=150)
        self.assertEqual(sorted(r["genome_acc"] for r in rows), ["A1", "A2", "A6"])      # A3 no annotation, A4/A5 outside sizes, Z9 not in p10k
        r = [x for x in rows if x["genome_acc"] == "A1"][0]
        self.assertEqual((r["genus"], r["refset"], r["gff_url"]), ("Theileria", "alveolata", "https://x/a.gff.gz"))

    def test_per_refset_limit_is_reproducible(self):
        one = bg.select(GENOMES, P10K, per_refset=1)
        self.assertEqual(one, bg.select(GENOMES, P10K, per_refset=1))
        self.assertEqual(sorted(r["refset"] for r in one), ["alveolata", "stramenopiles"])


class TestFilter(unittest.TestCase):
    def test_organisms_to_drop(self):
        self.assertEqual(bg.organisms_to_drop(SPECIES, "5874", "Theileria orientalis", "species"), {"5874_0", "5874_1"})
        self.assertEqual(bg.organisms_to_drop(SPECIES, "5874", "Theileria orientalis", "genus"), {"5874_0", "5874_1", "5875_0"})

    def test_filter_fasta(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "r.faa").write_text(">5874_0:a1|10at1\nMK\nLL\n>5866_0:b2|10at1\nMM\n>5875_0:c3|11at1\nMC\n")
            kept, dropped = bg.filter_fasta(tmp / "r.faa", tmp / "o.faa", bg.organisms_to_drop(SPECIES, "5874", "Theileria orientalis"))
            self.assertEqual((kept, dropped), (1, 2))
            self.assertEqual((tmp / "o.faa").read_text(), ">5866_0:b2|10at1\nMM\n")


def rs(accession, twin="na", provider="NCBI RefSeq", size="30000000", genes="9000", status="latest", excluded="na", name="Fusarium solani", comp="identical"):
    return {"assembly_accession": accession, "gbrs_paired_asm": twin, "version_status": status, "excluded_from_refseq": excluded, "annotation_provider": provider,
            "annotation_name": f"Annotation submitted by {provider}", "paired_asm_comp": comp, "ftp_path": f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/{accession[4:]}_Asm1",
            "genome_size": size, "protein_coding_gene_count": genes, "organism_name": name, "taxid": "5", "bioproject": "PRJNA1", "pubmed_id": "na"}


FUNGI = [{"genome_acc": "GCA_1.1", "group": "ncbi", "refset": "ascomycota", "genome_path": "/g/a", "taxid": "5"},
         {"genome_acc": "GCF_2.1", "group": "ncbi", "refset": "ascomycota", "genome_path": "/g/b", "taxid": "6"},
         {"genome_acc": "GCA_3.1", "group": "ncbi", "refset": "basidiomycota", "genome_path": "/g/c", "taxid": "7"},
         {"genome_acc": "GCA_4.1", "group": "ncbi", "refset": "basidiomycota", "genome_path": "/g/d", "taxid": "8"},
         {"genome_acc": "GCA_5.1", "group": "ncbi", "refset": "ascomycota", "genome_path": "/g/e", "taxid": "9"},
         {"genome_acc": "GCA_6.1", "group": "ncbi", "refset": "ascomycota", "genome_path": "/g/f", "taxid": "9"}]


class TestRefseq(unittest.TestCase):
    ROWS = [rs("GCF_1.1", twin="GCA_1.1"),                           # listed by the GenBank twin
            rs("GCF_2.1"),                                            # listed by its RefSeq accession
            rs("GCF_3.1", twin="GCA_3.1", size="900000000"),          # too large
            rs("GCF_4.1", twin="GCA_4.1", provider="na"),             # no annotation
            rs("GCF_5.1", twin="GCA_5.1", status="suppressed"),
            rs("GCF_6.1", twin="GCA_6.1", excluded="partial"),
            rs("GCF_7.1", twin="GCA_7.1"),                            # not in the list
            rs("GCF_8.1", twin="GCA_8.1", comp="different")]          # the GenBank sequence differs from the RefSeq one

    def test_both_accession_forms_and_filters(self):
        got = bg.refseq_candidates(FUNGI + [{"genome_acc": "GCA_8.1", "group": "ncbi", "refset": "fungi", "genome_path": "/g/h", "taxid": "1"}], self.ROWS, min_mb=5, max_mb=150)
        self.assertEqual(sorted(got), ["GCA_1.1", "GCF_2.1"])
        r = got["GCA_1.1"]
        self.assertEqual((r["source"], r["annotation_provider"], r["bioproject"], r["pubmed_id"], r["genome_mb"], r["genus"]), ("refseq", "NCBI RefSeq", "PRJNA1", "", 30.0, "Fusarium"))
        self.assertEqual(r["gff_url"], "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/1.1_Asm1/1.1_Asm1_genomic.gff.gz")
        self.assertEqual(r["protein_url"], "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/1.1_Asm1/1.1_Asm1_protein.faa.gz")

    def test_refseq_beats_p10k_and_fungi_are_selected(self):
        both = FUNGI + [{"genome_acc": "A1", "group": "p10k", "refset": "alveolata", "genome_path": "/g/p", "taxid": "1"}]
        rows = bg.select(both, P10K, per_refset=5, refseq_rows=self.ROWS)
        by = {r["genome_acc"]: r for r in rows}
        self.assertEqual(sorted(by), ["A1", "GCA_1.1", "GCF_2.1"])
        self.assertEqual((by["A1"]["source"], by["GCA_1.1"]["source"]), ("p10k", "refseq"))
        self.assertEqual(sorted({r["refset"] for r in rows}), ["alveolata", "ascomycota"])

    def test_phylum_extremes_take_the_highest_and_lowest_n50(self):
        cand = {acc: {"genome_acc": acc, "refset": "ascomycota"} for acc in ("A", "B", "C", "D", "E")}
        taxonomy = [{"acc": "A", "phylum": "P1"}, {"acc": "B", "phylum": "P1"}, {"acc": "C", "phylum": "P1"}, {"acc": "D", "phylum": "P2"}, {"acc": "E", "phylum": ""}]
        stats = [{"genome_acc": "A", "contig_n50": "500"}, {"genome_acc": "B", "contig_n50": "9000"}, {"genome_acc": "C", "contig_n50": "40"},
                 {"genome_acc": "D", "contig_n50": "70"}, {"genome_acc": "E", "contig_n50": "10"}]
        got = {(r["phylum"], r["n50_rank"]): r["genome_acc"] for r in bg.phylum_extremes(cand, stats, taxonomy)}
        self.assertEqual(got, {("P1", "high"): "B", ("P1", "low"): "C", ("P2", "only"): "D"})      # E has no phylum

    def test_rna_seq_extremes(self):
        cand = {acc: {"genome_acc": acc, "refset": "r"} for acc in "ABCDEFGH"}
        taxonomy = [{"acc": a, "phylum": "P1"} for a in "ABCD"] + [{"acc": a, "phylum": "P2"} for a in "EF"] + [{"acc": a, "phylum": "P3"} for a in "GH"]
        stats = [{"genome_acc": a, "contig_n50": str(10 * (i + 1))} for i, a in enumerate("ABCDEFGH")]       # A < B < C < D, E < F, G < H
        has = lambda row: row["genome_acc"] in ("B", "C", "F")              # P1: B and C have RNA-seq (not the extremes A, D); P2: only F; P3: none
        got = {(r["phylum"], r["n50_rank"]): (r["genome_acc"], r["rna_seq"]) for r in bg.phylum_extremes(cand, stats, taxonomy, has)}
        self.assertEqual(got, {("P1", "high"): ("C", "yes"), ("P1", "low"): ("B", "yes"),
                               ("P2", "high"): ("F", "yes"), ("P2", "low"): ("E", "no"),
                               ("P3", "high"): ("H", "no"), ("P3", "low"): ("G", "no")})
        skipped = {(r["phylum"], r["n50_rank"]): r["genome_acc"] for r in bg.phylum_extremes(cand, stats, taxonomy, has, no_rna_phyla=("P1",))}
        self.assertEqual((skipped[("P1", "high")], skipped[("P1", "low")]), ("D", "A"))                     # no RNA-seq preference in an excluded phylum

    def test_the_two_picks_of_a_phylum_are_different_species(self):
        names = {"A": "Giardia duodenalis", "B": "Giardia intestinalis", "C": "Giardia lamblia X", "D": "Giardia duodenalis", "E": "Cercozoa sp. M6", "F": "Cercozoa sp. M7"}
        cand = {acc: {"genome_acc": acc, "refset": "r", "name": name, "taxid": {"B": "9"}.get(acc, "") or ("1" if "duodenalis" in name else "2" if "lamblia" in name else "")} for acc, name in names.items()}
        taxonomy = [{"acc": a, "phylum": "P1"} for a in "ABCD"] + [{"acc": a, "phylum": "P2"} for a in "EF"]
        stats = [{"genome_acc": a, "contig_n50": str(10 * (i + 1))} for i, a in enumerate("ABCDEF")]       # A < B < C < D
        species = {"9": "1"}                                                                      # B is G. duodenalis under another name (same species taxid)
        got = {(r["phylum"], r["n50_rank"]): r["genome_acc"] for r in bg.phylum_extremes(cand, stats, taxonomy, species=species)}
        self.assertEqual((got[("P1", "high")], got[("P1", "low")]), ("D", "C"))      # A, B, D are one species: the lowest other species is C
        self.assertEqual((got[("P2", "high")], got[("P2", "low")]), ("F", "E"))      # two "sp." names are two species
        rna = lambda row: row["genome_acc"] in ("A", "D")                           # RNA-seq only in the one species: another species without RNA-seq beats a same-species partner with it
        got = {(r["phylum"], r["n50_rank"]): (r["genome_acc"], r["rna_seq"]) for r in bg.phylum_extremes(cand, stats, taxonomy, rna, species=species)}
        self.assertEqual((got[("P1", "high")], got[("P1", "low")]), (("D", "yes"), ("C", "no")))

    def test_read_refseq_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "s.txt"
            path.write_text("##  comment\n#assembly_accession\tgbrs_paired_asm\tftp_path\nGCF_1.1\tGCA_1.1\thttps://x/GCF_1.1_A\n")
            rows = bg.read_refseq([path])
            self.assertEqual(rows, [{"assembly_accession": "GCF_1.1", "gbrs_paired_asm": "GCA_1.1", "ftp_path": "https://x/GCF_1.1_A"}])


class TestContigCheck(unittest.TestCase):
    def test_share_of_gff_sequences_in_the_genome(self):
        self.assertEqual(bg.contig_check({"c1", "c2", "c3"}, ["c1", "c2", "c9"])["share"], round(2 / 3, 4))
        self.assertEqual(bg.contig_check({"NW_003163326.1"}, ["GG738845.1"])["share"], 0.0)          # RefSeq GFF, GenBank genome
        self.assertEqual(bg.contig_check(set(), ["c1"])["share"], 0.0)

    def test_files_and_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "g.fa").write_text(">c1 description\nACGT\n>c2\nAC\n")
            (tmp / "a.gff").write_text("##gff-version 3\nc1\tx\tgene\t1\t10\t.\t+\t.\tID=g\nc3\tx\tgene\t1\t10\t.\t+\t.\tID=h\n")
            self.assertEqual(bg.fasta_names(tmp / "g.fa"), ["c1", "c2"])
            self.assertEqual(bg.gff_seqids(tmp / "a.gff"), {"c1", "c3"})
            bg.main(["contigs", str(tmp / "a.gff"), str(tmp / "g.fa"), str(tmp / "o.tsv")])
            row = next(__import__("csv").DictReader(open(tmp / "o.tsv"), delimiter="\t"))
            self.assertEqual((row["gff_contigs"], row["shared"], row["share"]), ("2", "1", "0.5"))


def panel_row(acc, phylum, mb, panel="A"):
    return {"panel": panel, "genome_acc": acc, "group": "ncbi", "refset": "ascomycota", "genome_path": f"/x/{acc}.fa", "phylum": phylum, "genus": "G", "species": f"G {acc}",
            "taxid": "1", "genome_mb": str(mb)}


class TestPanelSelection(unittest.TestCase):
    ROWS = [panel_row("a1", "Ascomycota", 30), panel_row("a2", "Ascomycota", 12), panel_row("a3", "Ascomycota", 80), panel_row("b1", "Basidiomycota", 20),
            panel_row("c1", "Ciliophora", 15), panel_row("e1", "Euglenozoa", 40), panel_row("m1", "Mucoromycota", 90), panel_row("x1", "Ascomycota", 500),
            panel_row("p1", "Ascomycota", 5, panel="B")]
    CANDIDATES = {"a1": {"genome_acc": "a1", "group": "ncbi", "refset": "ascomycota", "genome_path": "/x/a1.fa", "name": "G a1", "taxid": "1", "genus": "G",
                         "genome_mb": 30, "gff_url": "u", "protein_url": "v", "source": "refseq"}}

    def test_one_per_phylum_first_small_genomes(self):
        rows = bg.panel_genomes(self.CANDIDATES, self.ROWS, n=3, max_mb=100, exclude_phyla=["Ciliophora", "Euglenozoa"])
        self.assertEqual(sorted(r["genome_acc"] for r in rows), ["a2", "b1", "m1"])         # one per phylum, the smallest; not B, too large or excluded ones

    def test_annotated_genomes_count_smaller_and_unannotated_are_kept_without_urls(self):
        rows = bg.panel_genomes(self.CANDIDATES, self.ROWS, n=10, max_mb=100, exclude_phyla=["Ciliophora", "Euglenozoa"])
        self.assertEqual(len(rows), 5)                                                       # every eligible panel A genome
        by = {r["genome_acc"]: r for r in rows}
        self.assertEqual(by["a1"]["source"], "refseq")
        self.assertEqual((by["a2"]["source"], by["a2"]["gff_url"], by["a2"]["name"]), ("panel_rna", "", "G a2"))
        self.assertEqual(by["a2"]["phylum"], "Ascomycota")
        self.assertEqual({r["genome_acc"] for r in bg.panel_genomes(self.CANDIDATES, self.ROWS, n=4, max_mb=100, exclude_phyla=["Ciliophora", "Euglenozoa"])},
                         {"a1", "a2", "b1", "m1"})
        rows = [panel_row("s1", "Ascomycota", 30), panel_row("s2", "Ascomycota", 40)]
        annotated = {"s2": {"genome_acc": "s2", "source": "refseq", "genome_mb": 40}}
        self.assertEqual(bg.panel_genomes(annotated, rows, n=1)[0]["genome_acc"], "s2")           # 40 / 1.5 < 30: the annotated genome wins

    def test_cli_writes_the_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "config.yaml").write_text("benchmark: {genomes_per_refset: 1}\n")
            cols = ["group", "genome_acc", "genome_path", "phylum", "tax_status", "refset", "taxid"]
            (tmp / "genomes.tsv").write_text("\t".join(cols) + "\n" + "\t".join(["ncbi", "a1", "/x/a1.fa", "Ascomycota", "complete", "ascomycota", "1"]) + "\n")
            (tmp / "p10k.csv").write_text("Accession,Scientific name,Genome size (Mbp),GFF,Protein\n")
            panel_cols = list(self.ROWS[0])
            (tmp / "panel.tsv").write_text("\t".join(panel_cols) + "\n" + "".join("\t".join(r[c] for c in panel_cols) + "\n" for r in self.ROWS))
            bg.main(["select", str(tmp / "config.yaml"), str(tmp / "genomes.tsv"), str(tmp / "p10k.csv"), str(tmp / "out.tsv"), "--panel", str(tmp / "panel.tsv"),
                     "--panel-n", "2", "--exclude-phyla", "Ciliophora"])
            out = list(csv.DictReader(open(tmp / "out.tsv"), delimiter="\t"))
            self.assertEqual(len(out), 2)
            self.assertIn("phylum", out[0])
            self.assertTrue(all(r["source"] == "panel_rna" for r in out))


REPORT = """# Assembly name:  V1.0
# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\tGenBank-Accn\tRelationship\tRefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name
scaffold_1\tunplaced-scaffold\tna\tna\tGG738845.1\t<>\tNW_003163326.1\tPrimary Assembly\t5000\tna
scaffold_2\tunplaced-scaffold\tna\tna\tGG738846.1\t=\tNW_003163327.1\tPrimary Assembly\t3000\tna
scaffold_3\tunplaced-scaffold\tna\tna\tGG738847.1\t=\tNW_003163328.1\tPrimary Assembly\t3000\tna
"""


class TestFixContigs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        (self.dir / "g.fa").write_text(">GG738845.1 Naegleria\nACGT\n>GG738846.1\nAC\n")
        with gzip.open(self.dir / "a.gff.gz", "wt") as h:
            h.write("##gff-version 3\n##sequence-region NW_003163326.1 1 5000\nNW_003163326.1\tx\tgene\t1\t10\t.\t+\t.\tID=g\n"
                    "NW_003163327.1\tx\tgene\t1\t10\t.\t+\t.\tID=h\nNW_003163328.1\tx\tgene\t1\t10\t.\t+\t.\tID=k\n")
        (self.dir / "report.txt").write_text(REPORT)

    def tearDown(self):
        self.tmp.cleanup()

    def test_report_url(self):
        self.assertEqual(bg.report_url("https://ftp/x/GCF_1.1_V1.0/GCF_1.1_V1.0_genomic.gff.gz"), "https://ftp/x/GCF_1.1_V1.0/GCF_1.1_V1.0_assembly_report.txt")
        self.assertEqual(bg.report_url("https://x/annotation.gff3.gz"), "")

    def test_alias_map_points_to_the_genome_names(self):
        aliases = bg.report_aliases(REPORT.splitlines(True))
        self.assertEqual(aliases[0], ["scaffold_1", "GG738845.1", "NW_003163326.1"])             # "na" is skipped
        mapping = bg.alias_map(aliases, ["GG738845.1", "GG738846.1"])
        self.assertEqual(mapping, {"scaffold_1": "GG738845.1", "NW_003163326.1": "GG738845.1", "scaffold_2": "GG738846.1", "NW_003163327.1": "GG738846.1"})
        self.assertEqual(bg.alias_map(aliases, ["NW_003163326.1"])["GG738845.1"], "NW_003163326.1")    # works the other way round (RefSeq genome, GenBank GFF)

    def test_gff_renamed_with_the_assembly_report(self):
        bg.main(["fix-contigs", str(self.dir / "a.gff.gz"), str(self.dir / "g.fa"), str(self.dir / "o.tsv"), "--report-url", (self.dir / "report.txt").as_uri()])
        row = next(csv.DictReader(open(self.dir / "o.tsv"), delimiter="\t"))
        self.assertEqual((row["share_before"], row["renamed"], row["report_error"]), ("0.0", "2", ""))
        self.assertEqual(row["gff_contigs"], "3")
        self.assertEqual(row["shared"], "2")                                                        # NW_003163328.1 is not in the genome file
        self.assertEqual(bg.gff_seqids(self.dir / "a.gff.gz"), {"GG738845.1", "GG738846.1", "NW_003163328.1"})
        text = gzip.open(self.dir / "a.gff.gz", "rt").read()
        self.assertIn("##sequence-region GG738845.1 1 5000", text)

    def test_matching_names_are_left_alone(self):
        (self.dir / "ok.gff").write_text("GG738845.1\tx\tgene\t1\t10\t.\t+\t.\tID=g\n")
        row = bg.fix_contigs(self.dir / "ok.gff", self.dir / "g.fa", report_source=None)
        self.assertEqual((row["share"], row["renamed"], row["report_error"]), (1.0, 0, ""))

    def test_missing_report_is_reported_not_fatal(self):
        def broken(url, path):
            raise RuntimeError("could not download")
        row = bg.fix_contigs(self.dir / "a.gff.gz", self.dir / "g.fa", "https://nowhere/report.txt", download=broken)
        self.assertEqual(row["share"], 0.0)
        self.assertIn("could not download", row["report_error"])
        self.assertEqual(bg.fix_contigs(self.dir / "a.gff.gz", self.dir / "g.fa", None)["report_error"], "no assembly report URL")


if __name__ == "__main__":
    unittest.main()
