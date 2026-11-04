#!/usr/bin/env python3
"""Assembly statistics (length, contigs, N50, GC) of every genome in the unified manifest.

Reading the FASTA files would mean decompressing several TB, so the numbers come from metadata:

* NCBI Datasets (``datasets summary genome accession``) for every ``GCA_``/``GCF_`` accession (NCBI and P10K genomes);
* the JGI portal tables for fungi and algae (assembly length only);
* the P10K table as a fallback for P10K genomes that Datasets did not return.

The output has one row per genome with ``size_source`` saying where the numbers came from. TSA
transcriptomes have no genome size and are skipped.
"""
import json
import os
import subprocess
import tempfile
from pathlib import Path

import polars as pl

from log_config import configure_logger

logger = configure_logger(__file__)

CA_BUNDLES = ("/etc/pki/tls/certs/ca-bundle.crt", "/etc/ssl/certs/ca-certificates.crt")
COLUMNS = ["genome_acc", "group", "size_bp", "ungapped_bp", "n_contigs", "n_scaffolds", "contig_n50",
           "scaffold_n50", "gc_percent", "assembly_level", "refseq_category", "size_source"]


def _int(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def parse_datasets_record(record: dict) -> dict:
    """Flatten one ``datasets summary genome`` JSON record."""
    stats = record.get("assembly_stats", {}) or {}
    info = record.get("assembly_info", {}) or {}
    return {
        "genome_acc": record["accession"],
        "size_bp": _int(stats.get("total_sequence_length")),
        "ungapped_bp": _int(stats.get("total_ungapped_length")),
        "n_contigs": _int(stats.get("number_of_contigs")),
        "n_scaffolds": _int(stats.get("number_of_scaffolds")),
        "contig_n50": _int(stats.get("contig_n50")),
        "scaffold_n50": _int(stats.get("scaffold_n50")),
        "gc_percent": stats.get("gc_percent"),
        "assembly_level": info.get("assembly_level"),
        "refseq_category": info.get("refseq_category"),
        "size_source": "ncbi_datasets",
    }


def query_datasets(accessions: list[str], batch_size: int) -> dict[str, dict]:
    """Query NCBI Datasets in batches (accessions go through a file: a long URL is rejected)."""
    env = dict(os.environ)
    if "SSL_CERT_FILE" not in env:
        bundle = next((path for path in CA_BUNDLES if Path(path).exists()), None)
        if bundle:
            env["SSL_CERT_FILE"] = bundle
    found = {}
    for start in range(0, len(accessions), batch_size):
        batch = accessions[start:start + batch_size]
        with tempfile.NamedTemporaryFile("w", suffix=".txt") as handle:
            handle.write("\n".join(batch) + "\n")
            handle.flush()
            cmd = ["datasets", "summary", "genome", "accession", "--inputfile", handle.name, "--as-json-lines"]
            for attempt in range(3):
                result = subprocess.run(cmd, capture_output=True, text=True, env=env)
                if result.returncode == 0:
                    break
                logger.warning("datasets failed (attempt %d): %s", attempt + 1, result.stderr.strip()[:300])
            else:
                raise RuntimeError(f"datasets failed three times for the batch starting at {start}")
        for line in result.stdout.splitlines():
            if line.strip():
                row = parse_datasets_record(json.loads(line))
                found[row["genome_acc"]] = row
        logger.info("Datasets: %d of %d accessions done, %d genomes returned", min(start + batch_size, len(accessions)),
                    len(accessions), len(found))
    return found


def jgi_sizes(paths: list[str]) -> dict[str, int]:
    """Assembly length by JGI portal name."""
    sizes = {}
    for path in paths:
        table = pl.read_csv(path, infer_schema_length=0, encoding="utf8-lossy")  # JGI tables are not valid UTF-8
        for portal, length in zip(table["portal"], table["assembly length"]):
            if portal and _int(length):
                sizes[portal] = int(length)
    return sizes


def p10k_sizes(path: str) -> dict[str, tuple[int, str]]:
    """(genome size in bp, assembly level) by accession from the P10K table (size is given in Mbp)."""
    table = pl.read_csv(path, infer_schema_length=0, encoding="utf8-lossy")
    sizes = {}
    for acc, mbp, level in zip(table["Accession"], table["Genome size (Mbp)"], table["Assembly level"]):
        try:
            sizes[acc] = (int(round(float(mbp) * 1e6)), level)
        except (TypeError, ValueError):
            continue
    return sizes


def build_table(manifest: pl.DataFrame, datasets: dict[str, dict], jgi: dict[str, int],
                p10k: dict[str, tuple[int, str]]) -> pl.DataFrame:
    rows = []
    for acc, group in zip(manifest["genome_acc"], manifest["group"]):
        row = {column: None for column in COLUMNS}
        row.update(genome_acc=acc, group=group)
        if acc in datasets:
            row.update(datasets[acc])
        elif acc in jgi:
            row.update(size_bp=jgi[acc], size_source="jgi_metadata")
        elif acc in p10k:
            row.update(size_bp=p10k[acc][0], assembly_level=p10k[acc][1], size_source="p10k_metadata")
        else:
            row.update(size_source="missing")
        rows.append(row)
    schema = {"genome_acc": pl.Utf8, "group": pl.Utf8, "size_bp": pl.Int64, "ungapped_bp": pl.Int64, "n_contigs": pl.Int64,
              "n_scaffolds": pl.Int64, "contig_n50": pl.Int64, "scaffold_n50": pl.Int64, "gc_percent": pl.Float64,
              "assembly_level": pl.Utf8, "refseq_category": pl.Utf8, "size_source": pl.Utf8}
    return pl.DataFrame(rows, schema=schema).select(COLUMNS)


def main():
    manifest = (pl.read_csv(snakemake.input.manifest, separator="\t", infer_schema_length=0)
                .filter(pl.col("group") != "tsa").select("genome_acc", "group"))
    ncbi_accessions = sorted(a for a in manifest["genome_acc"] if a.startswith(("GCA_", "GCF_")))
    datasets = query_datasets(ncbi_accessions, int(snakemake.params.batch_size))
    table = build_table(manifest, datasets, jgi_sizes(list(snakemake.input.jgi)), p10k_sizes(snakemake.input.p10k))
    table.write_csv(snakemake.output.stats, separator="\t")
    logger.info("%d genomes; sources: %s", table.height, dict(table["size_source"].value_counts().iter_rows()))
    missing = table.filter(pl.col("size_source") == "missing")
    if missing.height:
        logger.warning("%d genomes without a size, e.g. %s", missing.height, missing["genome_acc"].head(10).to_list())


if __name__ == "__main__":
    main()
