"""
Score each clustering of the trial organisms against OrthoDB v12 Eukaryota OGs, with OrthoDB itself as the baseline
row: gene-pair precision and recall, intact OGs, pure clusters, family sizes, and the universal single-copy (USC)
groups that are marker candidates.
"""
# imports
# -------
import collections
import csv
import os

from homology_lib import dominant, pair_scores, read_clusters, universal_single_copy


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
LABELS          = snakemake.input['labels']
CLUSTERINGS     = snakemake.input['clusterings']
NAMES           = snakemake.params['names']
N_SPECIES       = snakemake.params['n_species']
USC             = snakemake.params['usc']
OUT             = snakemake.output['summary']

# constants
# ---------
# an OG is intact, or a cluster pure, when one counterpart holds this share of its genes
MAJORITY        = 0.9
COLUMNS         = ['clustering', 'groups', 'largest', 'genes_in_groups_over_500', 'pair_precision', 'pair_recall',
                   'og_intact', 'cluster_pure', 'usc', 'usc_orthodb_recovered', 'usc_orthodb_main_piece', 'usc_new']


# functions
# ---------

def score(
    clustering: dict,
    labels:     dict,
    orthodb_usc: set,
    ) ->        list:
    """One summary row (without the name)."""

    sizes           = collections.Counter(clustering.values())
    precision, recall = pair_scores(clustering, labels)
    labelled        = {gene: cluster for gene, cluster in clustering.items() if gene in labels}
    og_home         = dominant(labels, clustering, MAJORITY)
    cluster_source  = dominant(labelled, labels, MAJORITY)
    multi_ogs       = [og for og, n in collections.Counter(labels.values()).items() if n > 1]
    multi_clusters  = [c for c, n in collections.Counter(labelled.values()).items() if n > 1]
    usc             = universal_single_copy(clustering, N_SPECIES, USC['min_species'], USC['min_single'], USC['max_copies'])
    recovered       = sum(og_home.get(og) in usc for og in orthodb_usc)
    # also counts OGs whose largest piece is a USC group though a gene or two sit elsewhere: still a usable marker
    main_piece      = dominant(labels, clustering, 0)
    near            = sum(main_piece.get(og) in usc for og in orthodb_usc)
    new             = sum(cluster_source.get(cluster) not in orthodb_usc for cluster in usc)
    return [len(sizes), max(sizes.values()), sum(n for n in sizes.values() if n > 500),
            round(precision, 4), round(recall, 4),
            round(sum(og in og_home for og in multi_ogs) / len(multi_ogs), 4),
            round(sum(c in cluster_source for c in multi_clusters) / len(multi_clusters), 4),
            len(usc), recovered, near, new]


def main():
    labels      = read_clusters(LABELS)
    orthodb_usc = universal_single_copy(labels, N_SPECIES, USC['min_species'], USC['min_single'], USC['max_copies'])
    logger.info('%d labelled genes, %d universal single-copy OrthoDB OGs', len(labels), len(orthodb_usc))

    rows = [['orthodb_at2759'] + score(labels, labels, orthodb_usc)]
    for name, path in zip(NAMES, CLUSTERINGS):
        logger.info('Scoring %s...', name)
        rows.append([name] + score(read_clusters(path), labels, orthodb_usc))

    with open(OUT, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(COLUMNS)
        writer.writerows(rows)


if __name__ == '__main__':
    main()
