import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import orthodb_tables as ot  # noqa: E402

# OG2genes: OG, gene (no header lines)
OG2GENES = [
    "100at2759\t9606_0:001\n",
    "100at2759\t4932_0:002\n",
    "200at2\t562_0:001\n",            # bacterial level: dropped
    "300at33154\t9606_0:009\n",       # opisthokonta level: dropped
    "1000at2759\t7227_0:003\n",
    "12at27590\t1_0:1\n",             # 'at27590' is not 'at2759'
    "5at2759\t9606_0:004\n",
    "7at2759\t9606_0:004\n",          # a gene in two OGs of the level keeps the first
    "9at2759\t8_0:7\n",               # in no sequence file: simply unused
]
# og_aa_fasta: ">gene<TAB>organism", sequences may wrap
FASTA = (">9606_0:001\t9606_0\nMKVL*\n"
         ">4932_0:002\t4932_0\nMKIL\nAAA\n"
         ">562_0:001\t562_0\nMSSS\n"
         ">9606_0:009\t9606_0\nMAAA\n"
         ">7227_0:003\t7227_0\n\n"
         ">9606_0:004\t9606_0\nMGGG\n"
         ">99_0:1\t99_0\nMNNN\n")


def write_gz(path, text):
    with gzip.open(path, "wt") as handle:
        handle.write(text)


class TestTables(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        self.og2genes = self.dir / "OG2genes.tab.gz"
        write_gz(self.og2genes, "".join(OG2GENES))
        self.fasta = self.dir / "og_aa_fasta.gz"
        write_gz(self.fasta, FASTA)

    def test_subset_keeps_only_the_level(self):
        out = self.dir / "o.tab.gz"
        kept, total = ot.subset(self.og2genes, out, 0, 2759)
        self.assertEqual((kept, total), (6, 9))
        with gzip.open(out, "rt") as handle:
            self.assertEqual([l.split("\t")[0] for l in handle],
                             ["100at2759", "100at2759", "1000at2759", "5at2759", "7at2759", "9at2759"])

    def test_wrong_column_is_an_error_not_an_empty_file(self):
        with self.assertRaisesRegex(ValueError, "column 1"):
            ot.subset(self.og2genes, self.dir / "x.gz", 1, 2759)

    def test_other_level(self):
        kept, _ = ot.subset(self.og2genes, self.dir / "x.gz", 0, 2)
        self.assertEqual(kept, 1)

    def test_join_fasta(self):
        out = self.dir / "o.faa"
        written, read, ogs = ot.join_fasta(self.og2genes, self.fasta, out, 2759)
        self.assertEqual((written, read, ogs), (3, 7, 2))   # 7 records read; the empty one and the non-level ones are not written
        self.assertEqual(out.read_text(),
                         ">9606_0:001|100at2759\nMKVL\n"          # '*' removed
                         ">4932_0:002|100at2759\nMKILAAA\n"       # wrapped sequence joined
                         ">9606_0:004|5at2759\nMGGG\n")           # first OG of a gene in two OGs

    def test_join_without_overlap_is_an_error(self):
        other = self.dir / "other.gz"
        write_gz(other, ">1_0:1\t1_0\nMKV\n")
        with self.assertRaisesRegex(ValueError, "same OrthoDB release"):
            ot.join_fasta(self.og2genes, other, self.dir / "x.faa", 2759)

    def test_truncated_gzip(self):
        big = self.dir / "big.gz"
        write_gz(big, "".join(f">9606_0:{i:03d}\t9606_0\nMKV{i}\n" for i in range(1, 5000)))
        raw = big.read_bytes()
        cut = self.dir / "cut.gz"
        cut.write_bytes(raw[: len(raw) // 2])
        og = self.dir / "og.gz"
        write_gz(og, "".join(f"{i}at2759\t9606_0:{i:03d}\n" for i in range(1, 5000)))
        with self.assertRaises(EOFError):
            ot.join_fasta(og, cut, self.dir / "n.faa", 2759)
        written, read, _ = ot.join_fasta(og, cut, self.dir / "t.faa", 2759, allow_truncated=True)
        self.assertTrue(0 < written < 4999)
        text = (self.dir / "t.faa").read_text()
        self.assertTrue(text.endswith("\n") and text.count(">") == written)
        # every record is complete: gene i is followed by its own sequence
        for header, seq in zip(text.split("\n")[0::2], text.split("\n")[1::2]):
            self.assertEqual(seq, "MKV" + str(int(header.split(":")[1].split("|")[0])))

    def test_concatenated_gzip_members_and_plain_files(self):
        multi = self.dir / "multi.tab.gz"
        multi.write_bytes(gzip.compress(b"1at2759\tg1\n") + gzip.compress(b"2at2759\tg2\n3at2\tg3"))
        self.assertEqual([l for l in ot.open_binary(multi)], [b"1at2759\tg1\n", b"2at2759\tg2\n", b"3at2\tg3"])
        plain = self.dir / "p.tab"
        plain.write_text("a\nb\n")
        self.assertEqual([l for l in ot.open_binary(plain)], [b"a\n", b"b\n"])


if __name__ == "__main__":
    unittest.main()
