#!/usr/bin/env python3
"""Transcripts, SingleM hits and taxonomy of a batch of genomes (rule ``transcripts_batch``).

For each genome: cut its BUSCO genes at the introns, run `singlem pipe` on the pieces against the draft metapackage with the
genome's own genetic code, and add the genome's taxonomy. The tables of the batch are joined into one. A cluster job per genome
and step (three per genome, ~37,000 in all) spent far more time queued than running, so the genomes of a batch share a job.

Every finished genome is kept in ``<output>.work/``, so a retry after a failure only redoes the failed genomes. The work folder is
discarded when the draft metapackage has changed.
"""
import os
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import yaml

from assign_eukaryotic_taxonomy import assign_taxonomy_to_otu_table, get_taxon_string
from extract_busco_transcripts import extract_busco_transcripts
from log_config import configure_logger
from translation_table import translation_table

logger = configure_logger(__file__)


def process_genome(work, accession, genome, full_table, draft_metapackage, taxonomy_mapping, code_config, min_intron, min_exon_nt, mode):
    """Write ``work/<accession>.taxonomy.tsv`` (empty when the genome has no marker sequences)."""
    done = work / f"{accession}.taxonomy.tsv"
    if done.exists():
        return
    fasta, otu_table = work / f"{accession}.fasta", work / f"{accession}.otu_table.tsv"
    if extract_busco_transcripts(genome, full_table, fasta, min_intron=min_intron, min_exon_nt=min_exon_nt, mode=mode) == 0:
        logger.warning(f"{accession}: no marker sequences")
        done.touch()
        return
    run = subprocess.run(
        ["singlem", "pipe", "--translation-table", str(translation_table(accession, code_config)), "--sequences", str(fasta),
         "--metapackage", str(draft_metapackage), "--no-assign-taxonomy", "--otu-table", str(otu_table), "--threads", "1"],
        capture_output=True, text=True)
    if run.returncode != 0:
        raise RuntimeError(f"singlem pipe failed for {accession}: {run.stderr[-500:]}")
    part = work / f"{accession}.taxonomy.tsv.part"
    assign_taxonomy_to_otu_table(otu_table, get_taxon_string(taxonomy_mapping, accession), part)
    part.rename(done)
    fasta.unlink()
    otu_table.unlink()


def run_batch(genomes, full_tables, accessions, draft_metapackage, taxonomy_mapping, output, code_config,
              min_intron, min_exon_nt, mode, threads):
    work = Path(f"{output}.work")
    stamp = str(os.stat(Path(draft_metapackage) / "CONTENTS.json").st_mtime_ns)
    if not (work / "draft_stamp").exists() or (work / "draft_stamp").read_text() != stamp:
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)
        (work / "draft_stamp").write_text(stamp)

    def one(args):
        accession, genome, full_table = args
        try:
            process_genome(work, accession, genome, full_table, draft_metapackage, taxonomy_mapping, code_config, min_intron, min_exon_nt, mode)
        except Exception as error:  # the other genomes still finish; the batch fails below
            logger.error(f"{accession}: {error}")
            return accession
        return None

    with ThreadPoolExecutor(max(1, threads)) as pool:
        failed = [a for a in pool.map(one, zip(accessions, genomes, full_tables)) if a]
    if failed:
        raise RuntimeError(f"{len(failed)} of {len(accessions)} genomes failed (finished ones are kept for the retry): {failed}")

    header_written = False
    with open(output, "w") as out:
        for accession in accessions:
            lines = (work / f"{accession}.taxonomy.tsv").read_text().splitlines(keepends=True)
            if lines and not header_written:
                out.write(lines[0])
                header_written = True
            out.writelines(lines[1:])
    logger.info(f"{len(accessions)} genomes -> {output}")


def main():
    smk = snakemake  # noqa: F821
    with open(smk.params.config_yaml) as handle:
        code_config = yaml.safe_load(handle)["busco"]["genetic_code"]
    run_batch(smk.params.genomes, smk.params.full_tables, smk.params.accessions, smk.input.draft_metapackage, smk.input.taxonomy_mapping,
              smk.output.table, code_config, int(smk.params.min_intron), int(smk.params.min_exon_nt), smk.params.mode, int(smk.threads))


if __name__ == "__main__":
    main()
