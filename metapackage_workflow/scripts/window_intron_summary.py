#!/usr/bin/env python3
"""Collect the per-gene window decisions of rule ``intron_window`` into one table.

Logs the genes whose corrected window still crosses an intron in more than ``max_span_fraction``
of the genomes it covers; with ``params.strict`` the run stops there, so a metapackage cannot be
built from such windows unnoticed. Also writes, per phylum, how often the windows can be seen.
"""
from pathlib import Path

import polars as pl

from intron_window import read_phyla
from log_config import configure_logger

logger = configure_logger(__file__)


def phylum_summary(genome_tables, phylum_of: dict, min_genomes: int) -> pl.DataFrame:
    """Per phylum: mean over genes of the fraction of mapped genomes that cover a window without an intron."""
    rows = []
    for path in genome_tables:
        genomes = pl.read_csv(path, separator="\t").filter(pl.col("mapped"))
        rows.append(genomes.select(
            pl.Series("phylum", [phylum_of.get(a, "") for a in genomes["genome_acc"]], dtype=pl.Utf8),
            pl.lit(Path(path).name.split(".")[0]).alias("busco_id"),
            (pl.col("covers_naive") & ~pl.col("spans_naive")).alias("naive"),
            (pl.col("covers_corrected") & ~pl.col("spans_corrected")).alias("corrected")))
    per_gene = (pl.concat(rows).filter(pl.col("phylum") != "").group_by("phylum", "busco_id")
                .agg(pl.len().alias("n"), pl.col("naive").mean(), pl.col("corrected").mean())
                .filter(pl.col("n") >= min_genomes))
    return (per_gene.group_by("phylum")
            .agg(pl.len().alias("n_genes"), pl.col("naive").mean().alias("naive_usable"),
                 pl.col("corrected").mean().alias("corrected_usable"))
            .sort("corrected_usable", "phylum"))


def main():
    frames = [pl.read_csv(path, separator="\t") for path in snakemake.input.choices]
    summary = pl.concat(frames).sort("busco_id")
    summary.write_csv(snakemake.output.summary, separator="\t")
    phyla = phylum_summary(snakemake.input.genomes, read_phyla(snakemake.input.taxonomy), snakemake.params.min_phylum_genomes)
    phyla.write_csv(snakemake.output.phylum_summary, separator="\t")
    if phyla.height:
        logger.info("%d phyla: windows usable on average in %.3f of genomes (naive %.3f); worst phylum %s %.3f", phyla.height,
                    phyla["corrected_usable"].mean(), phyla["naive_usable"].mean(), phyla["phylum"][0], phyla["corrected_usable"][0])

    limit = summary["max_span_fraction"][0]
    naive_over = summary.filter(pl.col("naive_span_fraction") > limit)
    moved = summary.filter(pl.col("corrected_start") != pl.col("naive_start"))
    violations = summary.filter(pl.col("violation"))
    logger.info("%d genes: the naive (best-coverage) window crosses an intron in more than %.0f%% of genomes for %d; "
                "%d corrected windows differ from the naive one; %d genes have a corrected window over the limit",
                len(summary), 100 * limit, len(naive_over), len(moved), len(violations))
    for row in violations.iter_rows(named=True):
        logger.warning("%s: corrected window %d spans an intron in %.1f%% of genomes (limit %.1f%%)", row["busco_id"],
                       row["corrected_start"], 100 * row["corrected_span_fraction"], 100 * row["max_span_fraction"])
    if violations.height and snakemake.params.strict:
        raise RuntimeError(f"{violations.height} genes have a window over the intron limit: "
                           f"{violations['busco_id'].to_list()}")


if __name__ == "__main__":
    main()
