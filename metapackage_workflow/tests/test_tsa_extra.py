"""Tests for the hand-picked transcriptomes added to the TSA project list (no network)."""
import builtins
import csv
import gzip
import sys
import tempfile
import types
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
builtins.snakemake = types.SimpleNamespace()  # the scripts reference it only inside main()

import discover_tsa as dt  # noqa: E402
import download_tsa as dl  # noqa: E402

FIELDS = ["genome_acc", "tax_id", "original_name", "fetch", "prefix", "version", "url", "member"]


def write_manifest(path, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(dict.fromkeys(FIELDS, "") | row for row in rows)


class ExtraRows(unittest.TestCase):
    def test_each_fetch_kind_and_skips(self):
        with tempfile.TemporaryDirectory() as tmp:
            manifest, genomes = Path(tmp) / "m.tsv", Path(tmp) / "genomes"
            genomes.mkdir()
            (genomes / "EP9.fasta.gz").write_bytes(b"x")
            write_manifest(manifest, [
                {"genome_acc": "EP1", "tax_id": "1", "original_name": "Aa bb", "fetch": "ncbi_tsa", "prefix": "GCRY", "version": "1"},
                {"genome_acc": "EP2", "tax_id": "2", "original_name": "Cc dd", "fetch": "url", "url": "https://x/f.zip", "member": "a.fa"},
                {"genome_acc": "EP3", "tax_id": "3", "original_name": "Ee ff", "fetch": "manual"},
                {"genome_acc": "EP9", "tax_id": "9", "original_name": "Gg hh", "fetch": "manual"},
                {"genome_acc": "EP4", "tax_id": "4", "original_name": "Ii jj", "fetch": "url", "url": "u"},   # covered by taxid
                {"genome_acc": "EP5", "tax_id": "5", "original_name": "Kk ll", "fetch": "url", "url": "u"},   # covered by species
                {"genome_acc": "EP6", "tax_id": "6", "original_name": "Mm nn", "fetch": "ncbi_tsa", "prefix": "ZZZZ", "version": "1"},  # no bulk file
            ])
            rows = dt.extra_rows(manifest, {"GCRY": [("tsa.GCRY.1.fsa_nt.gz", 10)]}, {"4"}, {"kk ll"}, genomes)
        self.assertEqual([r["genome_acc"] for r in rows], ["EP1", "EP2", "EP9"])
        self.assertEqual(rows[0]["parts"], "tsa.GCRY.1.fsa_nt.gz")
        self.assertEqual((rows[1]["source_url"], rows[1]["member"]), ("https://x/f.zip", "a.fa"))
        self.assertEqual(set(rows[0]), set(dt.COLUMNS))


class FastaFromDownload(unittest.TestCase):
    def test_plain_gzip_and_zip_member(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "plain").write_text(">a\nAC\n")
            with gzip.open(tmp / "gz", "wt") as handle:
                handle.write(">b\nGT\n")
            with zipfile.ZipFile(tmp / "zip", "w") as archive:
                archive.writestr("x/Imarina.fa", ">c\nTT\n")
                archive.writestr("x/Other.fa", ">d\nAA\n")
            for name, member, expected in (("plain", "", ">a\nAC\n"), ("gz", "", ">b\nGT\n"), ("zip", "imarina", ">c\nTT\n")):
                dl.fasta_from_download(tmp / name, tmp / "out.gz", member)
                with gzip.open(tmp / "out.gz", "rt") as handle:
                    self.assertEqual(handle.read(), expected)
            with self.assertRaises(RuntimeError):      # two members and no hint
                dl.fasta_from_download(tmp / "zip", tmp / "out.gz")


if __name__ == "__main__":
    unittest.main()
