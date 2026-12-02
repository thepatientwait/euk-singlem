"""
Propose the extra proteomes to map onto OrthoDB OGs: EukProt sets of species OrthoDB lacks, and our genomes with an
NCBI annotation. Each row carries the OrthoDB levels (clades with OGs) its species falls under, so mapping jobs need
no taxonomy.
"""
# imports
# -------
import csv
import gzip
import os

from discovery_lib import eukprot_candidates, lineage, orthodb_candidates, orthodb_levels_of, read_taxonomy


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
TAXDUMP         = os.path.dirname(snakemake.input['taxdump'])
ORTHODB_SPECIES = snakemake.input['orthodb_species']
ORTHODB_STATS   = snakemake.input['orthodb_stats']
LEVEL2SPECIES   = snakemake.input['level2species']
EUKPROT_TABLE   = snakemake.input['eukprot_table']
OUR_GENOMES     = snakemake.input['our_genomes']
OUR_PRIORITY    = snakemake.input['our_priority']
OUT             = snakemake.output['extra']

# constants
# ---------
COLUMNS         = ['id', 'source', 'taxid', 'name', 'data_type', 'orthodb_levels']
# our genomes whose NCBI assembly has a protein annotation (our_priority: status column)
NCBI_ANNOTATED  = 'ncbi_annotated'


# functions
# ---------

def eukaryote_levels(
    level2species:  str,
    ) ->            set:
    """All OrthoDB levels under Eukaryota: the union of every eukaryote organism's level list."""

    levels = set()
    with gzip.open(level2species, 'rt') as handle:
        for top, _, _, path in csv.reader(handle, delimiter='\t'):
            if top == '2759':
                levels.update(path.strip('{}').split(','))
    return levels


def our_annotated_genomes(
    priority_table: str,
    genomes_table:  str,
    ) ->            list:
    """(accession, taxid, species) of our priority genomes with an NCBI protein annotation."""

    with open(genomes_table) as handle:
        taxid_of = {row['genome_acc']: row['taxid'] for row in csv.DictReader(handle, delimiter='\t')}
    with open(priority_table) as handle:
        rows = [row for row in csv.DictReader(handle, delimiter='\t') if row['status'] == NCBI_ANNOTATED]
    return [(row['acc'], taxid_of[row['acc']], row['species']) for row in rows]


def main():
    logger.info('Reading the taxonomy and OrthoDB levels...')
    taxonomy                        = read_taxonomy(TAXDUMP)
    parent, rank, _, _, merged      = taxonomy
    levels                          = eukaryote_levels(LEVEL2SPECIES)

    logger.info('Finding EukProt sets of species OrthoDB lacks...')
    orthodb     = orthodb_candidates(ORTHODB_SPECIES, ORTHODB_STATS, taxonomy, min_core=0)
    in_orthodb  = {c['lin'].get('species', c['taxid']) for c in orthodb}
    eukprot     = eukprot_candidates(EUKPROT_TABLE, taxonomy, in_orthodb)

    rows = [[c['id'], 'eukprot_v3', c['taxid'], c['name'], c['data_type'], ','.join(orthodb_levels_of(c['lin'], levels))]
            for c in eukprot]
    for accession, taxid, species in our_annotated_genomes(OUR_PRIORITY, OUR_GENOMES):
        lin = lineage(taxid, parent, rank, merged)
        rows.append([accession, 'ncbi', taxid, species, 'genome', ','.join(orthodb_levels_of(lin, levels))])

    with open(OUT, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(COLUMNS)
        writer.writerows(rows)
    logger.info('%d extra proteomes (%d EukProt, %d NCBI)', len(rows), len(eukprot), len(rows) - len(eukprot))


if __name__ == '__main__':
    main()
