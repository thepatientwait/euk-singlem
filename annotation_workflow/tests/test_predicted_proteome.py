import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import predicted_proteome as pp  # noqa: E402

PROTEIN = "MKVLAAGIVGLLWQERTYPDSNHCF"                 # 25 aa
BACK = {aa: c for c, aa in reversed(list(pp.CODON.items())) if aa != "*"}      # one codon per amino acid


def encode(protein, stop=True):
    return "".join(BACK[a] for a in protein) + ("TAA" if stop else "")


def build(tmp):
    """Contig c1: a + strand gene with an intron (exons 11-40 and 101-end), a - strand gene, a gene with an internal stop."""
    cds = encode(PROTEIN)
    e1, e2 = cds[:30], cds[30:]
    seq = list("A" * 400)
    seq[10:40] = e1
    seq[100:100 + len(e2)] = e2
    end_plus = 100 + len(e2)
    minus_cds = encode(PROTEIN[::-1])
    rc = pp.revcomp(minus_cds)
    seq[200:200 + len(rc)] = rc                         # minus strand gene, one exon, 200-based
    minus_end = 200 + len(rc)
    stop_cds = encode(PROTEIN[:10]) + "TGA" + encode(PROTEIN[10:], stop=False)       # internal stop after 10 residues
    seq[300:300 + len(stop_cds)] = stop_cds
    genome = tmp / "g.fa.gz"
    with gzip.open(genome, "wt") as h:
        h.write(">c1 test\n" + "".join(seq) + "\n>c2\n" + "ACGT" * 20 + "\n")
    gff = tmp / "m.gff"
    gff.write_text("\n".join([
        "##gff-version 3",
        f"c1\tt\tgene\t11\t{end_plus}\t.\t+\t.\tID=g1",
        f"c1\tt\tmRNA\t11\t{end_plus}\t.\t+\t.\tID=g1.t1;Parent=g1",
        "c1\tt\tCDS\t11\t40\t.\t+\t0\tID=c1;Parent=g1.t1",
        f"c1\tt\tCDS\t101\t{end_plus}\t.\t+\t0\tID=c2;Parent=g1.t1",
        f"c1\tt\tmRNA\t201\t{minus_end}\t.\t-\t.\tID=g2.t1;Parent=g2",
        f"c1\tt\tCDS\t201\t{minus_end}\t.\t-\t0\tID=c3;Parent=g2.t1",
        f"c1\tt\tmRNA\t301\t{300 + len(stop_cds)}\t.\t+\t.\tID=g3.t1;Parent=g3",
        f"c1\tt\tCDS\t301\t{300 + len(stop_cds)}\t.\t+\t0\tID=c4;Parent=g3.t1",
        "c9\tt\tmRNA\t1\t90\t.\t+\t.\tID=g4.t1;Parent=g4",
        "c9\tt\tCDS\t1\t90\t.\t+\t0\tID=c5;Parent=g4.t1",
    ]) + "\n")
    return genome, gff


class TestTranslate(unittest.TestCase):
    def test_codon_table(self):
        self.assertEqual(pp.translate("ATGAAATAA"), "MK*")
        self.assertEqual(pp.translate("ATGNNNAAAT"), "MXK")          # ambiguous codon -> X, partial last codon dropped
        self.assertEqual(pp.revcomp("AACG"), "CGTT")


class TestProteome(unittest.TestCase):
    def test_models(self):
        with tempfile.TemporaryDirectory() as tmp:
            genome, gff = build(Path(tmp))
            records, stats = pp.proteome(genome, gff, min_aa=5)
            proteins = {h.split()[0]: p for h, p in records}
            self.assertEqual(proteins["g1.t1"], PROTEIN)                  # two exons, terminal stop removed
            self.assertEqual(proteins["g2.t1"], PROTEIN[::-1])            # minus strand
            self.assertEqual(proteins["g3.t1"], PROTEIN[:10])             # cut at the internal stop
            self.assertEqual(stats["internal_stop"], 1)
            self.assertEqual(stats["missing_contig"], 1)                  # c9 is not in the genome
            self.assertEqual(stats["written"], 3)

    def test_short_models_dropped(self):
        with tempfile.TemporaryDirectory() as tmp:
            genome, gff = build(Path(tmp))
            records, stats = pp.proteome(genome, gff, min_aa=20)
            self.assertEqual(sorted(h.split()[0] for h, _ in records), ["g1.t1", "g2.t1"])
            self.assertEqual(stats["short"], 1)

    def test_phase_of_first_exon(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            genome = tmp / "g.fa"
            genome.write_text(">c1\nGG" + encode(PROTEIN) + "\n")
            gff = tmp / "m.gff"
            gff.write_text(f"c1\tt\tmRNA\t1\t{2 + 78}\t.\t+\t.\tID=m1\nc1\tt\tCDS\t1\t{2 + 78}\t.\t+\t2\tParent=m1\n")
            records, _ = pp.proteome(genome, gff, min_aa=5)
            self.assertEqual(records[0][1], PROTEIN)                      # phase 2: the first two bases belong to the previous codon


class TestOverlap(unittest.TestCase):
    def test_keeps_longest_of_overlapping_models(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            genome = tmp / "g.fa"
            genome.write_text(">c1\n" + "ATG" + "GCT" * 60 + "TAA" + "A" * 50 + "\n")
            gff = tmp / "m.gff"
            gff.write_text("\n".join([
                "c1\tt\tmRNA\t1\t186\t.\t+\t.\tID=long", "c1\tt\tCDS\t1\t186\t.\t+\t0\tParent=long",
                "c1\tt\tmRNA\t1\t90\t.\t+\t.\tID=short", "c1\tt\tCDS\t1\t90\t.\t+\t0\tParent=short",
                "c1\tt\tmRNA\t200\t230\t.\t-\t.\tID=far", "c1\tt\tCDS\t200\t229\t.\t-\t0\tParent=far"]) + "\n")
            records, stats = pp.proteome(genome, gff, min_aa=5)
            self.assertEqual(sorted(h.split()[0] for h, _ in records), ["far", "long"])
            records, _ = pp.proteome(genome, gff, min_aa=5, keep_overlapping=True)
            self.assertEqual(len(records), 3)


if __name__ == "__main__":
    unittest.main()
