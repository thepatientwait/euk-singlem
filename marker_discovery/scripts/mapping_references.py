"""
Reference proteins to map extra proteomes onto OrthoDB OGs: up to N genes per OG, spread over phyla, for every OG at
Eukaryota and at each level an extra proteome falls under.

Headers carry every OG the gene belongs to at those levels (>gene|level:og,level:og), so a DIAMOND hit says which OG
the query lands in at each level without a lookup table.
"""
# imports
# -------
import csv
import gzip
import os
from collections import defaultdict
from itertools import groupby

from discovery_lib import choose_references, lineage, read_taxonomy


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
TAXDUMP         = os.path.dirname(snakemake.input['taxdump'])
OG_GENES        = snakemake.input['og_genes']
SEQUENCES       = snakemake.input['sequences']
EXTRA           = snakemake.input['extra']
REFS_PER_OG     = snakemake.params['refs_per_og']
OUT_FASTA       = snakemake.output['references']
OUT_STATS       = snakemake.output['stats']

# constants
# ---------
EUKARYOTA       = '2759'


# functions
# ---------

def wanted_levels(
    extra_table:    str,
    ) ->            set:
    """Eukaryota plus every OrthoDB level an extra proteome falls under."""

    levels = {EUKARYOTA}
    with open(extra_table) as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            levels.update(level for level in row['orthodb_levels'].split(',') if level)
    return levels


def level_of(
    og:     str,
    ) ->    str:
    """The level an OG was built on: its id ends in 'at<level taxid>'."""

    return og.rsplit('at', 1)[1]


def read_og_genes(
    og_genes:   str,
    levels:     set,
    ):
    """(og, [genes]) for each OG at the wanted levels; OG2genes is grouped by OG."""

    with gzip.open(og_genes, 'rt') as handle:
        rows = (line.rstrip('\n').split('\t')[:2] for line in handle)
        for og, members in groupby(rows, key=lambda row: row[0]):
            if level_of(og) in levels:
                yield og, [gene for _, gene in members]


def pick_references(
    og_genes:   str,
    levels:     set,
    phylum_of,
    n_refs:     int,
    ) ->        set:
    """Pass 1: the reference genes of every OG."""

    chosen, n_ogs = set(), 0
    for _, genes in read_og_genes(og_genes, levels):
        chosen.update(choose_references(genes, phylum_of, n_refs))
        n_ogs += 1
    logger.info('%d OGs, %d reference genes', n_ogs, len(chosen))
    return chosen


def memberships(
    og_genes:   str,
    levels:     set,
    chosen:     set,
    ) ->        dict:
    """Pass 2: every wanted-level OG each reference gene belongs to, {gene: {level: og}}."""

    ogs_of = defaultdict(dict)
    for og, genes in read_og_genes(og_genes, levels):
        for gene in genes:
            if gene in chosen:
                ogs_of[gene][level_of(og)] = og
    return ogs_of


def write_references(
    sequences:  str,
    ogs_of:     dict,
    out_fasta:  str,
    ) ->        int:
    """Pass over the sequence file: the reference genes, with their OGs in the header."""

    written, keep = 0, False
    with gzip.open(sequences, 'rt') as handle, open(out_fasta, 'w') as out:
        for line in handle:
            if line.startswith('>'):
                gene = line[1:].split(None, 1)[0]
                # a gene listed twice would be two references
                keep = gene in ogs_of
                if keep:
                    labels = ','.join(f'{level}:{og}' for level, og in sorted(ogs_of.pop(gene).items()))
                    out.write(f'>{gene}|{labels}\n')
                    written += 1
            elif keep:
                out.write(line)
    return written


def main():
    levels                      = wanted_levels(EXTRA)
    logger.info('Reading the taxonomy (%d wanted OrthoDB levels)...', len(levels))
    parent, rank, _, _, merged  = read_taxonomy(TAXDUMP)
    phylum_cache                = {}

    def phylum_of(organism):
        if organism not in phylum_cache:
            phylum_cache[organism] = lineage(organism.split('_')[0], parent, rank, merged).get('phylum')
        return phylum_cache[organism]

    logger.info('Choosing up to %d references per OG...', REFS_PER_OG)
    chosen = pick_references(OG_GENES, levels, phylum_of, REFS_PER_OG)

    logger.info('Collecting their OGs at the wanted levels...')
    ogs_of = memberships(OG_GENES, levels, chosen)

    logger.info('Writing reference sequences...')
    written = write_references(SEQUENCES, ogs_of, OUT_FASTA)
    if ogs_of:
        raise ValueError(f'{len(ogs_of)} reference genes have no sequence: is the sequence file from the same release?')

    with open(OUT_STATS, 'w') as handle:
        handle.write(f'levels\t{len(levels)}\nreference_genes\t{written}\n')
    logger.info('%d references written', written)


if __name__ == '__main__':
    main()
