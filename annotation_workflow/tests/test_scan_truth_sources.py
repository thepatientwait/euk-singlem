import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import scan_truth_sources as sts  # noqa: E402


def run(platform, bases, study="S1", sample="M1"):
    return {"instrument_platform": platform, "base_count": str(bases), "study_accession": study, "sample_accession": sample}


class TestSummariseRuns(unittest.TestCase):
    def test_short_and_long_reads_are_separated(self):
        runs = [run("ILLUMINA", 2e9, "S1", "M1"), run("ILLUMINA", 1e8, "S2", "M2"), run("OXFORD_NANOPORE", 3e9, "S3", "M3")]
        s = sts.summarise_runs(runs)
        self.assertEqual((s["short_runs"], s["long_runs"]), (2, 1))
        self.assertEqual(s["short_runs_ge_0.5gbp"], 1)
        self.assertEqual(s["short_studies"], 2)
        self.assertAlmostEqual(s["short_gbp"], 2.1)
        self.assertAlmostEqual(s["long_gbp"], 3.0)


class TestReport(unittest.TestCase):
    def test_truth_levels_and_family_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            cand = [dict(genome_acc=a, group="ncbi", taxid=t, phylum="P", **{"class": "C"}, order="O", family=f, genus="G", species="S")
                    for a, t, f in (("G1", "1", "F1"), ("G2", "2", "F1"), ("G3", "3", "F2"))]
            sts.write_tsv(out / "candidates.tsv", cand, list(cand[0].keys()))
            sts.write_tsv(out / "species_of_taxid.tsv", [{"taxid": t, "species_taxid": t} for t in "123"], ["taxid", "species_taxid"])
            ena = [{"species_taxid": "1", "ena_runs": 4, "short_runs_ge_0.5gbp": 3, "short_gbp": 6, "long_runs": 0},
                   {"species_taxid": "2", "ena_runs": 1, "short_runs_ge_0.5gbp": 1, "short_gbp": 2, "long_runs": 0},
                   {"species_taxid": "3", "ena_runs": 0}]
            sts.write_tsv(out / "ena_rnaseq.tsv", ena, ["species_taxid", "ena_runs", "short_runs_ge_0.5gbp", "short_gbp", "long_runs"])
            flags = [{"genome_acc": a, "refseq_pair": r, "p10k_gff": "no", "p10k_refseq_gff": "no", "jgi_published": "no"}
                     for a, r in (("G1", "no"), ("G2", "no"), ("G3", "yes"))]
            sts.write_tsv(out / "annotation_flags.tsv", flags, list(flags[0].keys()))
            sts.stage_report(out, min_runs=2, min_gbp=1.0)
            scan = {r["genome_acc"]: r for r in sts.read_tsv(out / "scan.tsv")}
            self.assertEqual(scan["G1"]["junction_split"], "yes")      # 3 runs >= 0.5 Gbp
            self.assertEqual(scan["G2"]["junction_split"], "no")       # one run cannot be split into train and validation
            self.assertEqual((scan["G3"]["refseq"], scan["G3"]["any_truth"]), ("yes", "yes"))
            fam = {r["family"]: r for r in sts.read_tsv(out / "family_summary.tsv")}
            self.assertEqual((fam["F1"]["genomes"], fam["F1"]["junction_split"]), ("2", "1"))
            self.assertEqual(fam["F2"]["any_truth"], "1")


class TestRefseqAccessions(unittest.TestCase):
    TEXT = ("##  header\n#assembly_accession\tbioproject\tbiosample\twgs_master\trefseq_category\ttaxid\tspecies_taxid\torganism_name\tinfraspecific_name\tisolate\t"
            "version_status\tassembly_level\trelease_type\tgenome_rep\tseq_rel_date\tasm_name\tasm_submitter\tgbrs_paired_asm\n"
            "GCF_000165345.1\tP\tB\tw\tref\t1\t1\tCryptosporidium parvum\t\t\tlatest\tScaffold\tMajor\tFull\t2012\tasm\tsub\tGCA_000165345.1\n"
            "GCF_000002945.2\tP\tB\tw\tref\t2\t2\tSchizosaccharomyces pombe\t\t\tlatest\tChromosome\tMajor\tFull\t2012\tasm\tsub\tna\n")

    def test_both_forms_of_the_accession(self):
        paired, own = sts.refseq_accessions(self.TEXT)
        self.assertEqual(paired, {"GCA_000165345.1"})
        self.assertEqual(own, {"GCF_000165345.1", "GCF_000002945.2"})        # a genome listed under its RefSeq accession has the annotation too


if __name__ == "__main__":
    unittest.main()
