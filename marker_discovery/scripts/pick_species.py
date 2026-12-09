"""
Pick the discovery species: 2-5 per order, spread over families and genera, from OrthoDB proteomes and EukProt data
sets of species OrthoDB lacks. Species NCBI has no order for (unclassified protists, unranked clades) are grouped
by their class, phylum or clade and get the maximum: novel and rare lineages are weighted up, not down.
"""
# imports
# -------
import csv
import os
import collections

from discovery_lib import eukprot_candidates, group_of, lineage, orthodb_candidates, pick_group, read_taxonomy


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
TAXDUMP         = os.path.dirname(snakemake.input['taxdump'])
ORTHODB_SPECIES = snakemake.input['orthodb_species']
ORTHODB_STATS   = snakemake.input['orthodb_stats']
EUKPROT_TABLE   = snakemake.input['eukprot_table']
OUR_GENOMES     = snakemake.input['our_genomes']
MIN_CORE        = snakemake.params['min_core']
MIN_PER         = snakemake.params['min_per_group']
MAX_PER         = snakemake.params['max_per_group']
OUT             = snakemake.output['species']

# constants
# ---------
COLUMNS         = ['group_rank', 'group', 'kingdom', 'order', 'source', 'id', 'taxid', 'name', 'data_type',
                   'assembly', 'genes', 'core_share', 'our_genomes_in_group']


# functions
# ---------

def our_genomes_per_group(
    genomes_table:  str,
    taxonomy:       tuple,
    ) ->            collections.Counter:
    """Our genomes in each group, to show which groups the discovery set leaves out."""

    parent, rank, _, _, merged = taxonomy
    counts = collections.Counter()
    with open(genomes_table) as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['taxid']:
                counts[group_of(lineage(row['taxid'], parent, rank, merged))] += 1
    return counts


def main():
    logger.info('Reading the taxonomy...')
    taxonomy    = read_taxonomy(TAXDUMP)
    name        = taxonomy[2]

    logger.info('Reading OrthoDB and EukProt...')
    orthodb     = orthodb_candidates(ORTHODB_SPECIES, ORTHODB_STATS, taxonomy, MIN_CORE)
    in_orthodb  = {c['lin'].get('species', c['taxid']) for c in orthodb}
    eukprot     = eukprot_candidates(EUKPROT_TABLE, taxonomy, in_orthodb)

    groups = collections.defaultdict(list)
    for candidate in orthodb + eukprot:
        groups[group_of(candidate['lin'])].append(candidate)

    logger.info('Picking species in %d groups...', len(groups))
    picked = [(group, member) for group, members in groups.items() for member in pick_group(
        members, MIN_PER if group[0] == 'order' else MAX_PER, MAX_PER)]
    ours   = our_genomes_per_group(OUR_GENOMES, taxonomy)

    with open(OUT, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(COLUMNS)
        for (group_rank, group), m in sorted(picked, key=lambda pair: (name.get(pair[0][1], ''), pair[1]['name'])):
            writer.writerow([group_rank, name.get(group, group), name.get(m['lin'].get('kingdom'), ''),
                             name.get(m['lin'].get('order'), ''), m['source'], m['id'], m['taxid'], m['name'],
                             m['data_type'], m['assembly'], m['genes'], m['core_share'], ours[(group_rank, group)]])

    missing = sorted((name.get(group[1], group[1]), count) for group, count in ours.items() if group not in groups)
    logger.info('Picked %d species (%d OrthoDB, %d EukProt)', len(picked),
                sum(m['source'] == 'orthodb_v12' for _, m in picked), sum(m['source'] == 'eukprot_v3' for _, m in picked))
    logger.info('Groups of our genomes with no discovery species: %s', missing)


if __name__ == '__main__':
    main()
