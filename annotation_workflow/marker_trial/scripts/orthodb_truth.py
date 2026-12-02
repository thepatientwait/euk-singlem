"""What OrthoDB's own table says: the OGs of each trial genome's species and their copy numbers."""
# imports
# -------
import csv
import gzip
import os
from collections import Counter, defaultdict


# logging init
# ------------
from log_config import configure_logger
logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

from taxonomy import lineage, organism_taxid, read_nodes


# snakefile parameters
# --------------------
OG_GENES    = snakemake.input['og_genes']
NODES       = snakemake.input['nodes']
GENOMES     = snakemake.params['genomes']
OUT         = snakemake.output['truth']


# functions
# ---------

def species_of(
    taxid:      str,
    parents:    dict,
    ranks:      dict,
    ) ->        str:
    """Species taxid of a strain (or the taxid itself)."""

    return lineage(taxid, parents, ranks).get('species', taxid)


def main():
    parents, ranks  = read_nodes(os.path.expanduser(NODES))
    trial           = {species_of(str(genome['taxid']), parents, ranks): genome['acc'] for genome in GENOMES}
    organisms       = {}

    logger.info('Reading the OG members of %d species...', len(trial))
    copies = defaultdict(Counter)
    with gzip.open(OG_GENES, 'rt') as handle:
        for line in handle:
            og, gene = line.rstrip('\n').split('\t')[:2]
            taxid    = organism_taxid(gene)
            if taxid not in organisms:
                organisms[taxid] = trial.get(species_of(taxid, parents, ranks))
            if organisms[taxid]:
                copies[organisms[taxid]][og] += 1

    with open(OUT, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['acc', 'og', 'copies'])
        for acc in sorted(copies):
            writer.writerows([acc, og, count] for og, count in sorted(copies[acc].items()))
            logger.info('%s: %d OGs', acc, len(copies[acc]))


if __name__ == '__main__':
    main()
