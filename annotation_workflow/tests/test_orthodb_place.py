import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import orthodb_place as op  # noqa: E402

# miniprot --gff --trans output (shape of the real thing)
GFF = """##gff-version 3
##PAF\t1_0:a|10at2759\t100\t0\t100\t+\tc1\t5000\t999\t1300\t300\t300\t0\tAS:i:200
##STA\tMKKLLAAGG
c1\tminiprot\tmRNA\t1000\t1300\t200\t+\t.\tID=MP000001;Rank=1;Identity=0.5000;Positive=0.7000;Target=1_0:a|10at2759 1 100
c1\tminiprot\tCDS\t1000\t1100\t100\t+\t0\tParent=MP000001;Rank=1;Identity=0.5000;Target=1_0:a|10at2759 1 34
c1\tminiprot\tCDS\t1200\t1300\t100\t+\t1\tParent=MP000001;Rank=1;Identity=0.5000;Target=1_0:a|10at2759 35 100
##PAF\t2_0:a|10at2759\t100\t0\t95\t+\tc1\t5000\t999\t1300\t300\t300\t0\tAS:i:190
##STA\tMKKLLAAGA
c1\tminiprot\tmRNA\t1000\t1300\t190\t+\t.\tID=MP000002;Rank=1;Identity=0.4000;Positive=0.6000;Target=2_0:a|10at2759 1 95
c1\tminiprot\tCDS\t1000\t1300\t190\t+\t0\tParent=MP000002;Rank=1;Identity=0.4000;Target=2_0:a|10at2759 1 95
##PAF\t1_0:b|20at2759\t100\t0\t100\t-\tc2\t5000\t100\t400\t300\t300\t0\tAS:i:150
##STA\tMCCCC
c2\tminiprot\tmRNA\t101\t400\t150\t-\t.\tID=MP000003;Rank=1;Identity=0.6000;Positive=0.8000;Target=1_0:b|20at2759 1 90
c2\tminiprot\tCDS\t101\t400\t150\t-\t0\tParent=MP000003;Rank=1;Identity=0.6000;Target=1_0:b|20at2759 1 90
c3\tminiprot\tmRNA\t2001\t2300\t140\t+\t.\tID=MP000004;Rank=1;Identity=0.6000;Positive=0.8000;Target=1_0:b|20at2759 1 90
c3\tminiprot\tCDS\t2001\t2300\t140\t+\t0\tParent=MP000004;Rank=1;Identity=0.6000;Target=1_0:b|20at2759 1 90
##PAF\t1_0:c|30at2759\t100\t0\t40\t+\tc4\t5000\t0\t120\t300\t300\t0\tAS:i:50
##STA\tMDDD
c4\tminiprot\tmRNA\t1\t120\t50\t+\t.\tID=MP000005;Rank=1;Identity=0.5000;Positive=0.7000;Target=1_0:c|30at2759 1 40
c4\tminiprot\tCDS\t1\t120\t50\t+\t0\tParent=MP000005;Rank=1;Identity=0.5000;StopCodon=1;Target=1_0:c|30at2759 1 40
"""
LENGTHS = {"1_0:a|10at2759": 100, "2_0:a|10at2759": 100, "1_0:b|20at2759": 100, "1_0:c|30at2759": 100, "1_0:d|40at2759": 100}


class TestPlace(unittest.TestCase):
    def setUp(self):
        self.hits = op.parse_miniprot(GFF.splitlines(True))
        self.called = op.call_markers(self.hits, LENGTHS, ["10at2759", "20at2759", "30at2759", "40at2759"])

    def test_parse(self):
        self.assertEqual(len(self.hits), 5)
        first = self.hits[0]
        self.assertEqual((first["contig"], first["start"], first["end"], first["strand"], first["score"]), ("c1", 1000, 1300, "+", 200))
        self.assertEqual(first["exons"], [(1000, 1100), (1200, 1300)])
        self.assertEqual(first["protein"], "MKKLLAAGG")
        self.assertEqual((first["target"], first["tstart"], first["tend"]), ("1_0:a|10at2759", 1, 100))
        self.assertTrue(self.hits[4]["irregular"])

    def test_calls(self):
        c = self.called
        self.assertEqual(c["10at2759"]["status"], "Complete")       # two references hit the same locus: one gene
        self.assertEqual(c["10at2759"]["loci"][0]["target"], "1_0:a|10at2759")   # the better-scoring reference
        self.assertEqual(c["20at2759"]["status"], "Duplicated")      # two loci on different contigs, each 90% of the reference
        self.assertEqual(len(c["20at2759"]["loci"]), 2)
        self.assertEqual(c["30at2759"]["status"], "Fragmented")      # 40% coverage
        self.assertEqual(c["40at2759"]["status"], "Missing")

    def test_write_run_reads_back_like_busco(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "run_orthodb"
            counts = op.write_run(self.called, run)
            self.assertEqual(sum(counts.values()), 4)
            table = (run / "full_table.tsv").read_text().splitlines()
            self.assertTrue(table[0].startswith("#") and table[2].startswith("# Busco id"))
            rows = [l.split("\t") for l in table[3:]]
            self.assertEqual(rows[0][:8], ["10at2759", "Complete", "c1", "1000", "1300", "+", "200", "100"])
            minus = [r for r in rows if r[0] == "20at2759"][0]
            self.assertGreater(int(minus[3]), int(minus[4]))          # minus strand: start > end, as in BUSCO tables
            with gzip.open(run / "proteins.faa.gz", "rt") as h:
                self.assertIn(">10at2759_MP000001|c1:1000-1300|+\nMKKLLAAGG", h.read())
            with gzip.open(run / "models.gff.gz", "rt") as h:
                self.assertIn("Target=10at2759_MP000001 1 100", h.read())

    def test_busco_readers_read_the_run(self):
        sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "metapackage_workflow" / "scripts"))
        import busco_run as br
        import busco_table as bt
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "run_orthodb"
            op.write_run(self.called, run)
            df = bt.read_full_table(run / "full_table.tsv")
            self.assertEqual(df.filter(df["Busco id"] == "10at2759")["Status"][0], "Complete")
            r = br.BuscoRun(run)
            self.assertEqual(r.layout, "condensed")
            models = r.gff_models("10at2759")
            self.assertEqual(models[0].exons, [(1000, 1100), (1200, 1300)])
            rec = r.protein_records("10at2759")[0]
            row = df.filter(df["Busco id"] == "10at2759").row(0, named=True)
            self.assertIsNotNone(bt.match_record([rec], row["Sequence"], row["Gene Start"], row["Gene End"], row["Strand"], set()))


class TestArgs(unittest.TestCase):
    def test_extra_miniprot_args_reach_the_command(self):
        import os
        import stat
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fake = tmp / "miniprot"
            fake.write_text("#!/bin/sh\necho \"$@\" > %s/args.txt\nexit 0\n" % tmp)
            fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
            (tmp / "g.fa").write_text(">c\nACGT\n")
            (tmp / "r.faa").write_text(">x|10at1\nMK\n")
            op.place(tmp / "g.fa", tmp / "r.faa", tmp / "out", miniprot=str(fake), extra_args=("-k", "5", "-M", "0"))
            args = (tmp / "args.txt").read_text().split()
            self.assertEqual(args[:5], ["-t", "4", "-k", "5", "-M"])
            self.assertIn("--gff", args)
            self.assertTrue((tmp / "out" / "run_orthodb" / "full_table.tsv").exists())


if __name__ == "__main__":
    unittest.main()
