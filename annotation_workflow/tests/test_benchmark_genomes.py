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


if __name__ == "__main__":
    unittest.main()
