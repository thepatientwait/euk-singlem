"""
Call OGs from the raw miniprot output of one or more searches of a genome.

An OG is Complete (one locus covered by at least min_coverage of a reference), Duplicated (two or more), Fragmented or Missing. Called
twice: 'before' treats every OG alone, 'after' gives each locus to one OG only: hits are taken best score first and a hit that overlaps
a locus already taken by another OG is dropped. Searches of a second pass are simply added to the hits of the first.
"""
# imports
# -------
import csv
import gzip
import os
from collections import defaultdict


# logging init
# ------------
from log_config import configure_logger
logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])


# snakefile parameters
# --------------------
RAW             = snakemake.input['raw']
REFS            = snakemake.input['refs']
MIN_COVERAGE    = snakemake.params['min_coverage']
MIN_FRAGMENT    = snakemake.params['min_fragment']
CALLS_OUT       = snakemake.output['calls']


# constants
# ---------
# hits sharing more than this fraction of the shorter one are the same locus
LOCUS_OVERLAP   = 0.5
# width of the position bins that find overlapping hits without comparing all pairs
BIN             = 100_000


# functions
# ---------

def reference_lengths(
    paths:  list,
    ) ->    dict:
    """Length of every reference protein."""

    lengths, name = {}, None
    for path in paths:
        with open(path) as handle:
            for line in handle:
                if line.startswith('>'):
                    name = line[1:].split()[0]
                    lengths[name] = 0
                else:
                    lengths[name] += len(line.strip())
    return lengths


def read_hits(
    paths:      list,
    lengths:    dict,
    ) ->        list:
    """Hits (og, contig, strand, start, end, score, coverage) of miniprot's GFF output that cover at least min_fragment of their reference."""

    hits = []
    for path in paths:
        with gzip.open(path, 'rt') as handle:
            for line in handle:
                if '\tmRNA\t' not in line:
                    continue
                fields      = line.rstrip('\n').split('\t')
                target      = fields[8].split('Target=', 1)[1].split(';', 1)[0].split()
                length      = lengths.get(target[0])
                coverage    = (int(target[2]) - int(target[1]) + 1) / length if length else 0
                if coverage >= MIN_FRAGMENT:
                    hits.append((target[0].rpartition('|')[2], fields[0], fields[6], int(fields[3]), int(fields[4]),
                                 int(float(fields[5])), coverage))
    return hits


def overlaps(
    first:  tuple,
    second: tuple,
    ) ->    bool:
    """Do two hits of the same contig and strand share more than LOCUS_OVERLAP of the shorter one?"""

    shared  = min(first[4], second[4]) - max(first[3], second[3]) + 1
    shorter = min(first[4] - first[3], second[4] - second[3]) + 1
    return shared > LOCUS_OVERLAP * shorter


def distinct_loci(
    hits:   list,
    alone:  bool,
    ) ->    list:
    """Hits with one per locus, best score first; `alone` compares hits of the same OG only, else every hit competes."""

    taken   = defaultdict(list)
    kept    = []
    for hit in sorted(hits, key=lambda h: (-h[5], h[1], h[3], h[0])):
        keys    = [(hit[0] if alone else '', hit[1], hit[2], b) for b in range(hit[3] // BIN, hit[4] // BIN + 1)]
        rivals  = {id(other): other for key in keys for other in taken[key]}.values()
        if any(overlaps(hit, other) for other in rivals):
            continue
        for key in keys:
            taken[key].append(hit)
        kept.append(hit)
    return kept


def statuses(
    loci:   list,
    ) ->    dict:
    """OG -> (status, number of Complete loci, best hit)."""

    per_og = defaultdict(list)
    for hit in loci:
        per_og[hit[0]].append(hit)
    called = {}
    for og, found in per_og.items():
        good    = [hit for hit in found if hit[6] >= MIN_COVERAGE]
        status  = 'Duplicated' if len(good) > 1 else 'Complete' if good else 'Fragmented'
        called[og] = (status, len(good), (good or found)[0])
    return called


def main():
    logger.info('Reading reference lengths...')
    lengths = reference_lengths(REFS)

    logger.info('Reading the hits...')
    hits = read_hits(RAW, lengths)
    logger.info('%d hits over the minimum', len(hits))

    logger.info('Calling the OGs...')
    before = statuses(distinct_loci(hits, alone=True))
    after  = statuses(distinct_loci(hits, alone=False))

    with gzip.open(CALLS_OUT, 'wt', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['og', 'status_before', 'loci_before', 'status_after', 'loci_after', 'contig', 'strand', 'start', 'end', 'score', 'coverage'])
        for og in sorted(before):
            status, n_loci, hit = before[og]
            status_after, n_after, _ = after.get(og, ('Missing', 0, None))
            writer.writerow([og, status, n_loci, status_after, n_after, *hit[1:6], round(hit[6], 3)])
    logger.info('%d OGs called, %d after competition', len(before), len(after))


if __name__ == '__main__':
    main()
