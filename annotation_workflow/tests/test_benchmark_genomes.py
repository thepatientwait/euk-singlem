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


if __name__ == "__main__":
    unittest.main()
