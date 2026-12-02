#!/usr/bin/env python3
"""
One table of the dereplicated reference genomes (metapackage workflow, dereplicate_genomes) plus the Bin Chicken
genomes placed in the bc-euks tree: accession, tree taxonomy, original taxonomy, nucleotide FASTA, type, source and
BUSCO completeness. Written for sharing (first copy: ~/m/share/for_ben_from_josh/derep_euks.tsv, 2026-12-02).

taxonomy_source says where `taxonomy` comes from:
  tree_reference  NCBI taxonomy revised against the tree (taxonomy.revised_reference.tsv)
  tree_placed     named by the tree's placement (target_novelty_taxonomy.tsv): Bin Chicken genomes, and published
                  genomes with no usable NCBI lineage (tax_status unresolved, run through the tree as targets)
  ncbi            not in the tree (fewer than min_genes_per_genome single-copy BUSCO genes): NCBI taxonomy as is
original_taxonomy is NCBI's lineage for published genomes and EukCC's NCBI lineage for Bin Chicken genomes.
Rows missing a taxonomy, a FASTA file or a BUSCO count are left out (logged).

Run from tree_workflow/: python scripts/derep_table.py --output derep_euks.tsv
"""
# imports
# -------
import argparse
import csv
import logging
import os

# logging init
# ------------
logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s: %(message)s')
logger = logging.getLogger('derep_table')

# constants
# ---------
ES              = '/work/microbiome/msingle/josh/euk-singlem'
META            = f'{ES}/metapackage_workflow/outputs/metadata'
BC_EUKS         = f'{ES}/tree_workflow/output/bc-euks'
TAXONOMY        = f'{BC_EUKS}/derep/single/taxonomy'
BIN_CHICKEN     = '/work/microbiome/binchicken/DeepOceanEukaryotes'
# metapackage download groups: fungi and algae come from JGI's MycoCosm and PhycoCosm portals
SOURCE          = {'ncbi': 'ncbi', 'tsa': 'ncbi_tsa', 'fungi': 'jgi_mycocosm', 'algae': 'jgi_phycocosm', 'p10k': 'p10k'}
N_MARKERS       = 129   # eukaryota_odb12
RANK_PREFIX     = {'domain': 'd', 'phylum': 'p', 'class': 'c', 'order': 'o', 'family': 'f', 'genus': 'g', 'species': 's'}
COLUMNS         = ['acc', 'taxonomy', 'original_taxonomy', 'path', 'type', 'taxonomy_source', 'genome_source',
                   'busco_completeness']


# functions
# ---------

def read_table(
    path:   str,
    ) ->    list:
    """Rows of a tab-separated table with a header."""

    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def completeness(
    count:  str,
    ) ->    str:
    """BUSCO complete (single + duplicated) as % of the eukaryota_odb12 markers; '' when unknown."""

    return f'{100 * int(count) / N_MARKERS:.1f}' if count else ''


def eukcc_taxonomy(
    lineage:    str,
    names:      dict,
    ) ->        str:
    """d__;p__;...;s__ string of an EukCC lineage (taxid path ending at its deepest taxid); '' when unknown."""

    deepest = lineage.rsplit('-', 1)[-1] if lineage else ''
    if deepest not in names:
        return ''
    ranked  = {}
    for name, rank in names[deepest]:
        if rank in RANK_PREFIX:
            ranked[rank] = 'Eukarya' if name == 'Eukaryota' else name
    return ';'.join(f'{prefix}__{ranked.get(rank, "")}' for rank, prefix in RANK_PREFIX.items())


def bin_chicken_lineages(
    metadata:       str,
    ncbi_taxonomy:  str,
    ) ->            dict:
    """{genome: EukCC taxonomy string} from the Bin Chicken project's tables."""

    names = {}
    with open(ncbi_taxonomy) as handle:
        for taxid, lineage, ranks in csv.reader(handle, delimiter='\t'):
            names[taxid] = list(zip(lineage.split(';'), ranks.split(';')))
    return {row['genome']: eukcc_taxonomy(row['eukcc_ncbi_lng'], names) for row in read_table(metadata)}


def build_rows(
    ) ->    list:
    """Every candidate row, complete or not."""

    reference   = {r['genome_id']: r['taxonomy'] for r in read_table(f'{TAXONOMY}/taxonomy.revised_reference.tsv')}
    placed      = {r['genome_id']: r['taxonomy'] for r in read_table(f'{TAXONOMY}/target_novelty_taxonomy.tsv')}
    ncbi        = {r['acc']: r['parsed_taxon_string'] for r in read_table(f'{META}/taxonomy/taxonomy_mapping.tsv')}
    bc_paths    = {r['genome_acc']: r['genome_path'] for r in read_table(f'{BC_EUKS}/metadata/external_genomes.tsv')}
    bc_complete = {r['genome_acc']: r['complete_count']
                   for r in read_table(f'{BC_EUKS}/metadata/busco_quality_control_results.tsv')}
    bc_original = bin_chicken_lineages(f'{BIN_CHICKEN}/genome_metadata.tsv', f'{BIN_CHICKEN}/ncbi_taxonomy.tsv')

    rows = []
    for r in read_table(f'{META}/qc/busco_quality_control_dereplicated.tsv'):
        acc = r['genome_acc']
        if acc in reference:
            taxonomy, source = reference[acc], 'tree_reference'
        elif acc in placed:
            taxonomy, source = placed[acc], 'tree_placed'
        else:
            taxonomy, source = ncbi.get(acc, ''), 'ncbi'
        rows.append([acc, taxonomy, ncbi.get(acc, ''),
                     f'{ES}/metapackage_workflow/outputs/genomes/{r["group"]}/{acc}.fasta.gz',
                     'tsa' if r['group'] == 'tsa' else 'genome', source, SOURCE[r['group']],
                     completeness(r['complete_count'])])
    for acc, path in bc_paths.items():
        rows.append([acc, placed.get(acc, ''), bc_original.get(acc, ''), path, 'bin_chicken', 'tree_placed',
                     'bin_chicken', completeness(bc_complete.get(acc))])
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--output', required=True, help='output TSV')
    args = parser.parse_args()

    kept, dropped = [], []
    for row in build_rows():
        (kept if row[1] and row[7] and os.path.exists(row[3]) else dropped).append(row)
    with open(args.output, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(COLUMNS)
        writer.writerows(kept)

    logger.info('%d genomes written to %s', len(kept), args.output)
    for kind in ('genome', 'tsa', 'bin_chicken'):
        missing = [row[0] for row in dropped if row[4] == kind]
        if missing:
            logger.info('%d %s left out (no tree taxonomy, FASTA or BUSCO count), e.g. %s', len(missing), kind,
                        ', '.join(missing[:3]))


if __name__ == '__main__':
    main()
