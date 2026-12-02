"""
Count, for every OrthoDB organism, its genes in eukaryote-level OGs and how many of the near-universal OGs it has.

The near-universal OGs (in >= MIN_SPECIES organisms) are a completeness score for each proteome.
"""
# imports
# -------
import gzip
import os
from collections import Counter


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
OG_GENES        = snakemake.input['og_genes']
MIN_SPECIES     = snakemake.params['min_species']
OUT             = snakemake.output['stats']

# constants
# ---------
# eukaryote-level OG ids end in this
EUK_SUFFIX      = 'at2759'


# functions
# ---------

def count_organisms(
    og_genes:       str,
    min_species:    int,
    ) ->            tuple:
    """(genes per organism, near-universal OGs per organism, number of near-universal OGs)."""

    genes, core   = Counter(), Counter()
    n_core        = 0
    current_og    = None
    members       = set()

    def close_og():
        nonlocal n_core
        if len(members) >= min_species:
            n_core += 1
            core.update(members)

    # OG2genes is grouped by OG, so each OG's organisms are complete when the OG id changes
    with gzip.open(og_genes, 'rt') as handle:
        for line in handle:
            og, gene = line.rstrip('\n').split('\t')[:2]
            if not og.endswith(EUK_SUFFIX):
                continue
            if og != current_og:
                close_og()
                current_og, members = og, set()
            organism = gene.split(':')[0]
            genes[organism] += 1
            members.add(organism)
    close_og()

    return genes, core, n_core


def main():
    logger.info('Counting genes and near-universal OGs per organism...')
    genes, core, n_core = count_organisms(OG_GENES, MIN_SPECIES)
    logger.info('%d organisms, %d OGs in >= %d organisms', len(genes), n_core, MIN_SPECIES)

    with open(OUT, 'w') as handle:
        handle.write('organism\tgenes\tcore_ogs\tcore_share\n')
        for organism in sorted(genes):
            handle.write(f'{organism}\t{genes[organism]}\t{core[organism]}\t{core[organism] / n_core:.3f}\n')


if __name__ == '__main__':
    main()
