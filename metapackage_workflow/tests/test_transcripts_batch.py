"""A batch of genomes goes through extraction, SingleM (a fake) and taxonomy in one job; finished genomes survive a failure."""
import builtins
import os
import stat
import sys
import tempfile
import types
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"
sys.path.insert(0, str(SCRIPTS))
builtins.snakemake = types.SimpleNamespace()
import transcripts_batch as tb  # noqa: E402
from test_extract_transcripts import COLUMNS, HEADER, gff_lines  # noqa: E402

FAKE_SINGLEM = """#!/bin/bash
echo "$@" >> "$CALLS"
while [ $# -gt 0 ]; do
    [ "$1" = "--otu-table" ] && out=$2
    shift
done
if [ -n "$FAIL_ON" ] && [[ "$out" == *"$FAIL_ON"* ]]; then echo boom >&2; exit 1; fi
printf 'gene\\tsequence\\n%s\\tACGT\\n' "$(basename "$out")" > "$out"
"""


class TestBatch(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = root = Path(self.tmp.name)
        bin_dir = root / "bin"
        bin_dir.mkdir()
        fake = bin_dir / "singlem"
        fake.write_text(FAKE_SINGLEM)
        fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
        self.calls = root / "calls.txt"
        self.old_env = {k: os.environ.get(k) for k in ("PATH", "CALLS", "FAIL_ON")}
        os.environ.update(PATH=f"{bin_dir}:{os.environ['PATH']}", CALLS=str(self.calls))
        os.environ.pop("FAIL_ON", None)
        self.addCleanup(self.restore_env)

        self.accessions = ["G1", "G2", "G3"]
        self.genomes, self.tables = [], []
        contig = "".join("ACGT"[i % 4] for i in range(600))
        for acc in self.accessions:
            genome = root / f"{acc}.fasta"
            genome.write_text(f">c1\n{contig}\n")
            run = root / "busco" / "fungi" / acc / "run_x"
            (run / "busco_sequences" / "single_copy_busco_sequences").mkdir(parents=True)
            (run / "full_table.tsv").write_text(HEADER + COLUMNS + "g1\tComplete\tc1\t0\t87\t+\t100.0\t50\n")
            (run / "busco_sequences" / "single_copy_busco_sequences" / "g1.gff").write_text(gff_lines("c1", "+", [(1, 90)]))
            self.genomes.append(genome)
            self.tables.append(run / "full_table.tsv")
        self.mapping = root / "taxonomy.tsv"
        self.mapping.write_text("acc\ttax_status\tparsed_taxon_string\n" + "".join(f"{a}\tcomplete\td__Eukarya;s__{a}\n" for a in self.accessions))
        self.draft = root / "draft.smpkg"
        self.draft.mkdir()
        (self.draft / "CONTENTS.json").write_text("{}")
        self.output = root / "batches" / "0.otu_table.tsv"
        self.output.parent.mkdir()

    def restore_env(self):
        for key, value in self.old_env.items():
            os.environ.pop(key, None) if value is None else os.environ.__setitem__(key, value)

    def run_batch(self):
        tb.run_batch(self.genomes, self.tables, self.accessions, self.draft, self.mapping, self.output,
                     {"taxid_tables": [], "nodes_dmp": "unused"}, min_intron=30, min_exon_nt=20, mode="exon_blocks", threads=2)

    def test_tables_are_joined_with_one_header_and_taxonomy(self):
        self.run_batch()
        rows = self.output.read_text().splitlines()
        self.assertEqual(rows[0], "gene\tsequence\ttaxonomy")
        self.assertEqual(sorted(r.split("\t")[2] for r in rows[1:]), [f"d__Eukarya;s__{a}" for a in self.accessions])
        self.assertIn("--translation-table 1 ", self.calls.read_text())      # no taxid known: standard code

    def test_failure_keeps_the_finished_genomes_for_the_retry(self):
        os.environ["FAIL_ON"] = "G2"
        with self.assertRaisesRegex(RuntimeError, "1 of 3 genomes failed"):
            self.run_batch()
        self.assertFalse(self.output.exists())
        os.environ.pop("FAIL_ON")
        self.calls.unlink()
        self.run_batch()
        self.assertEqual(len(self.calls.read_text().splitlines()), 1)         # only G2 ran again
        self.assertEqual(len(self.output.read_text().splitlines()), 4)

    def test_new_draft_metapackage_discards_the_old_results(self):
        self.run_batch()
        self.calls.unlink()
        os.utime(self.draft / "CONTENTS.json", ns=(1, 1))
        self.run_batch()
        self.assertEqual(len(self.calls.read_text().splitlines()), 3)


if __name__ == "__main__":
    unittest.main()
