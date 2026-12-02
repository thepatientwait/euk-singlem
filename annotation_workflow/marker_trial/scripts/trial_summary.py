"""
Marker trial summary, one row per genome and search.

Truth = OrthoDB's own table for the genome's species. recall = share of those OGs called Complete or Duplicated. 'extra' = OGs called
Complete or Duplicated that the table does not have, before and after locus competition: paralog hits, or genes the published annotation
missed. copies_agree = share of the truth OGs found Complete or Duplicated whose copy number class (single or several) matches. A search
at depth 1 is listed next to the refined one (pass 1 + pass 2) of the same genome.
"""
# imports
# -------
import csv
import gzip
import os
from collections import defaultdict

import polars   as pl


# logging init
# ------------
from log_config import configure_logger
logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])


# snakefile parameters
# --------------------
RUNS        = snakemake.params['runs']
NAMES       = snakemake.params['names']
CALLS       = snakemake.input['calls']
TIMES       = snakemake.input['times']
TRUTH       = snakemake.input['truth']
OUT         = snakemake.output['summary']


# functions
# ---------

def read_truth(
    path:   str,
    ) ->    dict:
    """acc -> {og: copies} of OrthoDB's table."""

    truth = defaultdict(dict)
    with open(path, newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            truth[row['acc']][row['og']] = int(row['copies'])
    return truth


def read_calls(
    path:   str,
    ) ->    list:
    """Rows of a call table."""

    with gzip.open(path, 'rt', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def found_ogs(
    calls:  list,
    column: str,
    ) ->    dict:
    """OG -> True when it has several loci, for the OGs called Complete or Duplicated."""

    return {row['og']: row[column] == 'Duplicated' for row in calls if row[column] in ('Complete', 'Duplicated')}


def main():
    truth = read_truth(TRUTH)
    rows  = []
    for (acc, label), calls_path, times_path in zip(RUNS, CALLS, TIMES):
        genome  = truth[acc]
        calls   = read_calls(calls_path)
        before  = found_ogs(calls, 'status_before')
        after   = found_ogs(calls, 'status_after')
        shared  = set(genome) & set(after)
        agree   = sum((genome[og] > 1) == after[og] for og in shared)
        time    = pl.read_csv(times_path, separator='\t')
        rows.append({
            'acc':              acc,
            'name':             NAMES[acc],
            'search':           label,
            'cpu_s':            time['cpu_time'][0],
            'wall_s':           time['s'][0],
            'max_rss_mb':       time['max_rss'][0],
            'ogs_orthodb':      len(genome),
            'recall_before':    len(set(genome) & set(before)) / max(1, len(genome)),
            'recall_after':     len(shared) / max(1, len(genome)),
            'extra_before':     len(set(before) - set(genome)),
            'extra_after':      len(set(after) - set(genome)),
            'copies_agree':     agree / max(1, len(shared)),
            })

    summary = pl.DataFrame(rows)
    summary.write_csv(OUT, separator='\t')
    logger.info('Median per search:\n%s', summary.group_by('search').agg(pl.col('recall_before', 'recall_after', 'extra_before', 'extra_after', 'cpu_s').median()))


if __name__ == '__main__':
    main()
