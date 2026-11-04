"""Genome assembly statistics: Datasets record parsing, JGI/P10K tables, source priority (no network)."""
import builtins
import sys
import tempfile
import types
import unittest
from pathlib import Path

import polars as pl

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"
sys.path.insert(0, str(SCRIPTS))
builtins.snakemake = types.SimpleNamespace()
import genome_assembly_stats as gas  # noqa: E402

RECORD = {
    "accession": "GCA_000222935.2",
    "assembly_info": {"assembly_level": "Contig", "refseq_category": "reference genome"},
    "assembly_stats": {"contig_n50": 40517, "scaffold_n50": 41000, "gc_percent": 40, "number_of_contigs": 3298,
                       "number_of_scaffolds": 3000, "total_sequence_length": "58836405", "total_ungapped_length": "58836000"},
}


class TestAssemblyStats(unittest.TestCase):
    def test_parse_record(self):
        row = gas.parse_datasets_record(RECORD)
        self.assertEqual(row["size_bp"], 58836405)
        self.assertEqual(row["contig_n50"], 40517)
        self.assertEqual(row["n_scaffolds"], 3000)
        self.assertEqual(row["assembly_level"], "Contig")
        self.assertEqual(row["size_source"], "ncbi_datasets")

    def test_parse_record_without_stats(self):
        row = gas.parse_datasets_record({"accession": "GCA_1.1"})
        self.assertIsNone(row["size_bp"])
        self.assertIsNone(row["contig_n50"])

    def test_tables_and_priority(self):
        with tempfile.TemporaryDirectory() as tmp:
            jgi = Path(tmp) / "fungi_meta.csv"
            jgi.write_text("number,name,portal,assembly length\n1,Some fungus,Fungus1,21722586\n2,No length,Fungus2,\n")
            p10k = Path(tmp) / "p10k.csv"
            p10k.write_text("Scientific name,Accession,Assembly level,Genome size (Mbp)\nAmoeba,GCA_5.1,Scaffold,12.5\nOther,GCA_6.1,Contig,-\n")
            jgi_sizes = gas.jgi_sizes([str(jgi)])
            p10k_sizes = gas.p10k_sizes(str(p10k))
        self.assertEqual(jgi_sizes, {"Fungus1": 21722586})
        self.assertEqual(p10k_sizes, {"GCA_5.1": (12500000, "Scaffold")})

        manifest = pl.DataFrame({"genome_acc": ["GCA_000222935.2", "Fungus1", "Fungus2", "GCA_5.1", "GCA_6.1"],
                                 "group": ["ncbi", "fungi", "fungi", "p10k", "p10k"]})
        table = gas.build_table(manifest, {"GCA_000222935.2": gas.parse_datasets_record(RECORD)}, jgi_sizes, p10k_sizes)
        self.assertEqual(table.columns, gas.COLUMNS)
        sources = dict(zip(table["genome_acc"], table["size_source"]))
        self.assertEqual(sources, {"GCA_000222935.2": "ncbi_datasets", "Fungus1": "jgi_metadata", "Fungus2": "missing",
                                   "GCA_5.1": "p10k_metadata", "GCA_6.1": "missing"})
        self.assertEqual(table.filter(pl.col("genome_acc") == "GCA_5.1")["size_bp"][0], 12500000)
        self.assertEqual(table.filter(pl.col("genome_acc") == "Fungus1")["size_bp"][0], 21722586)


if __name__ == "__main__":
    unittest.main()
