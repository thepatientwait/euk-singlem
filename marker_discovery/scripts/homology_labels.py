"""
The OrthoDB v12 Eukaryota-level OG of each gene of the trial organisms: the yardstick the clusterings are scored on.
"""
# imports
# -------
import gzip
import os

from homology_lib import species_of


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
OG_GENES        = snakemake.input['og_genes']
ORGANISMS       = set(snakemake.params['organisms'])
OUT             = snakemake.output['labels']

# constants
# ---------
# v12's Eukaryota OGs are joined across kingdoms (v13's are not: MEMORY.md, 2026-11-26)
EUKARYOTA_SUFFIX = 'at2759'


def main():
    logger.info('Reading Eukaryota-level OGs of %d organisms...', len(ORGANISMS))
    labelled = 0
    with gzip.open(OG_GENES, 'rt') as handle, open(OUT, 'w') as out:
        for line in handle:
            og, gene = line.rstrip('\n').split('\t')[:2]
            if og.endswith(EUKARYOTA_SUFFIX) and species_of(gene) in ORGANISMS:
                # (cluster, gene), as MMseqs2 clusterings
                out.write(f'{og}\t{gene}\n')
                labelled += 1
    logger.info('%d genes labelled', labelled)


if __name__ == '__main__':
    main()
