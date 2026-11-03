import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import gff_models as gm  # noqa: E402

REFSEQ = """##gff-version 3
c1\tGenbank\tgene\t100\t900\t.\t+\t.\tID=gene-A;Name=A
c1\tGenbank\tmRNA\t100\t900\t.\t+\t.\tID=rna-A1;Parent=gene-A
c1\tGenbank\texon\t100\t300\t.\t+\t.\tID=exon-A1-1;Parent=rna-A1
c1\tGenbank\tCDS\t150\t300\t.\t+\t0\tID=cds-PA1;Parent=rna-A1;protein_id=PA1.1
c1\tGenbank\tCDS\t500\t900\t.\t+\t1\tID=cds-PA1;Parent=rna-A1;protein_id=PA1.1
c1\tGenbank\tmRNA\t100\t900\t.\t+\t.\tID=rna-A2;Parent=gene-A
c1\tGenbank\tCDS\t150\t300\t.\t+\t0\tID=cds-PA2;Parent=rna-A2
c1\tGenbank\tgene\t2000\t2500\t.\t-\t.\tID=gene-B
c1\tGenbank\tmRNA\t2000\t2500\t.\t-\t.\tID=rna-B1;Parent=gene-B
c1\tGenbank\tCDS\t2000\t2500\t.\t-\t0\tID=cds-PB1;Parent=rna-B1
c1\tGenbank\ttRNA\t5000\t5070\t.\t+\t.\tID=rna-t1;Parent=gene-t
"""
MINIPROT = """##gff-version 3
##PAF\tx
c1\tminiprot\tmRNA\t150\t900\t200\t+\t.\tID=MP000001;Rank=1;Target=1_0:a|10at2759 1 100
c1\tminiprot\tCDS\t150\t300\t100\t+\t0\tParent=MP000001;Rank=1;Target=1_0:a|10at2759 1 50
c1\tminiprot\tCDS\t500\t900\t100\t+\t1\tParent=MP000001;Rank=1;Target=1_0:a|10at2759 51 100
c1\tminiprot\tstop_codon\t901\t903\t.\t+\t0\tParent=MP000001
"""
METAEUK = """c1\tMetaEuk\tgene\t150\t900\t55\t+\t.\tTarget_ID=x;TCS_ID=x|c1|+|149
c1\tMetaEuk\tmRNA\t150\t900\t55\t+\t.\tTarget_ID=x;TCS_ID=x|c1|+|149_mRNA;Parent=x|c1|+|149
c1\tMetaEuk\texon\t150\t300\t55\t+\t.\tTarget_ID=x;TCS_ID=x|c1|+|149_exon_0;Parent=x|c1|+|149_mRNA
c1\tMetaEuk\tCDS\t150\t300\t55\t+\t.\tTarget_ID=x;TCS_ID=x|c1|+|149_CDS_0;Parent=x|c1|+|149_exon_0
c1\tMetaEuk\texon\t500\t900\t55\t+\t.\tTarget_ID=x;TCS_ID=x|c1|+|149_exon_1;Parent=x|c1|+|149_mRNA
c1\tMetaEuk\tCDS\t500\t900\t55\t+\t.\tTarget_ID=x;TCS_ID=x|c1|+|149_CDS_1;Parent=x|c1|+|149_exon_1
"""
AUGUSTUS = """# start gene g1
c1\tAUGUSTUS\tgene\t150\t900\t0.5\t+\t.\tID=g1
c1\tAUGUSTUS\ttranscript\t150\t900\t0.5\t+\t.\tID=g1.t1;Parent=g1
c1\tAUGUSTUS\tstart_codon\t150\t152\t.\t+\t0\tParent=g1.t1
c1\tAUGUSTUS\tintron\t301\t499\t0.9\t+\t.\tParent=g1.t1
c1\tAUGUSTUS\tCDS\t150\t300\t0.9\t+\t0\tID=g1.t1.cds;Parent=g1.t1
c1\tAUGUSTUS\tCDS\t500\t897\t0.9\t+\t1\tID=g1.t1.cds;Parent=g1.t1
"""


class TestModels(unittest.TestCase):
    def read(self, text, suffix=".gff"):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / f"x{suffix}"
            path.write_text(text)
            return gm.read_models(path)

    def test_refseq_style(self):
        m = self.read(REFSEQ)
        self.assertEqual(set(m), {"rna-A1", "rna-A2", "rna-B1"})           # tRNA has no CDS
        a1 = m["rna-A1"]
        self.assertEqual((a1.contig, a1.strand, a1.gene, a1.exons, a1.proteins), ("c1", "+", "gene-A", [(150, 300), (500, 900)], ["PA1.1"]))
        self.assertEqual(m["rna-A2"].proteins, ["PA2"])                       # protein from ID=cds-PA2
        self.assertEqual(a1.cds_length, 151 + 401)
        self.assertEqual(a1.introns(), [(301, 499)])
        self.assertEqual((a1.start, a1.end), (150, 900))

    def test_longest_per_gene(self):
        best = gm.longest_per_gene(self.read(REFSEQ))
        self.assertEqual({g: x.id for g, x in best.items()}, {"gene-A": "rna-A1", "gene-B": "rna-B1"})

    def test_miniprot_metaeuk_augustus(self):
        for text, expect in ((MINIPROT, [(150, 300), (500, 900)]), (METAEUK, [(150, 300), (500, 900)]), (AUGUSTUS, [(150, 300), (500, 897)])):
            m = self.read(text)
            self.assertEqual(len(m), 1, text[:40])
            self.assertEqual(next(iter(m.values())).exons, expect)

    def test_gzip_and_index(self):
        import gzip
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.gff.gz"
            with gzip.open(path, "wt") as h:
                h.write(REFSEQ)
            idx = gm.index_by_contig(gm.read_models(path).values())
            self.assertEqual([m.start for m in idx["c1"]], [150, 150, 2000])


if __name__ == "__main__":
    unittest.main()
