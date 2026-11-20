"""External genome sets: genomes from a folder of bins, and the EukCC columns of the tree metadata."""
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "metapackage_workflow" / "scripts"))
import helpers  # noqa: E402
import generate_tree_metadata as gm  # noqa: E402
import build_checkm2_quality_report as qr  # noqa: E402


class TestExternalSets(unittest.TestCase):
    def test_short_summary_beside_the_busco_run(self):
        # the tree workflow keeps BUSCO under output/external/busco/, not outputs/busco/
        table = "output/external/busco/rumen-euks/MAG1/run_eukaryota_odb12/full_table.tsv"
        self.assertEqual(
            qr._get_short_summary_path(table, "MAG1"),
            Path("output/external/busco/rumen-euks/MAG1/short_summary.specific.eukaryota_odb12.MAG1.json"))

    def test_genome_dir_and_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            bins = Path(tmp) / "bins"
            bins.mkdir()
            for name in ("MAG2.fna", "MAG1.fna", "notes.txt"):
                (bins / name).write_text(">c\nACGT\n")
            manifest = Path(tmp) / "extra.paths"
            manifest.write_text("/x/other.fasta\n")
            found = helpers.load_external_genome_map({"genome_dir": str(bins), "genome_manifest": str(manifest)})
            self.assertEqual(found, {"MAG1": str(bins / "MAG1.fna"), "MAG2": str(bins / "MAG2.fna"), "other": "/x/other.fasta"})

    def test_no_sources_is_empty(self):
        # a set without genome_manifest must not read the working directory as a manifest
        self.assertEqual(helpers.load_external_genome_map({}), {})

    def test_eukcc_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "eukcc.tsv"
            table.write_text("MAG_ID\tcompleteness\tcontamination\tncbi-taxon-ID\tNCBI-taxa\n"
                             "putative_euk_MAG13.fna\t61.9\t31.75\t1265909\tcellular_organisms;Eukaryota;Metamonada\n")
            row = gm.read_eukcc(table).row(0, named=True)
            self.assertEqual(row["genome_id"], "putative_euk_MAG13")
            self.assertEqual(row["eukcc_contamination"], 31.75)
            self.assertEqual(row["eukcc_taxid"], "1265909")


if __name__ == "__main__":
    unittest.main()
