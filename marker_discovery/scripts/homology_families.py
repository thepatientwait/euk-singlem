"""
Deep families from the HMM searches within superclusters, two ways:
  plover:  single linkage over HMM-to-consensus hits passing Plover's thresholds (its full_homolog_clusters.tsv)
  attach:  each satellite cluster (few species) joins the core cluster (many species) it hits best; cores never
           merge, so old paralogs stay apart while diverged copies rejoin their orthologs
"""
# imports
# -------
import collections
import os

from homology_lib import attach, components, read_clusters, species_of


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
CLUSTERS        = snakemake.input['clusters']
FASTA_DIR       = snakemake.params['fasta_dir']
MIN_SCORE       = snakemake.params['min_score']
MAX_EVALUE      = snakemake.params['max_evalue']
MIN_COVERAGE    = snakemake.params['min_coverage']
MIN_CORE        = snakemake.params['min_core_species']
OUT_PLOVER      = snakemake.output['plover']
OUT_ATTACH      = snakemake.output['attach']


# functions
# ---------

def hmm_edges(
    domtbl:         str,
    min_score:      float,
    max_evalue:     float,
    min_coverage:   float,
    ) ->            dict:
    """{(hmm cluster, consensus cluster): best sequence score} of passing domain lines (Plover's filter: score,
    E-value, and the smaller of HMM and consensus coverage)."""

    edges = {}
    with open(domtbl) as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields  = line.split(maxsplit=22)
            target  = fields[0].removesuffix('-consensus')
            query   = fields[3]
            score   = float(fields[7])
            cover   = min((float(fields[16]) - float(fields[15]) + 1) / float(fields[5]),
                          (float(fields[18]) - float(fields[17]) + 1) / float(fields[2]))
            if target != query and score > min_score and float(fields[6]) < max_evalue and cover >= min_coverage:
                edges[(query, target)] = max(score, edges.get((query, target), score))
    return edges


def write_families(
    clusters:   dict,
    family_of:  dict,
    out:        str,
    ):
    """family, gene table."""

    with open(out, 'w') as handle:
        handle.writelines(f'{family_of[cluster]}\t{gene}\n' for gene, cluster in clusters.items())


def main():
    clusters        = read_clusters(CLUSTERS)
    cluster_species = collections.defaultdict(set)
    for gene, cluster in clusters.items():
        cluster_species[cluster].add(species_of(gene))

    edges = {}
    for supercluster in os.listdir(FASTA_DIR):
        edges.update(hmm_edges(f'{FASTA_DIR}/{supercluster}/hits.domtbl', MIN_SCORE, MAX_EVALUE, MIN_COVERAGE))
    logger.info('%d passing HMM links', len(edges))

    plover = components(cluster_species, edges)
    write_families(clusters, plover, OUT_PLOVER)
    attached = attach(cluster_species, [(a, b, score) for (a, b), score in edges.items()], MIN_CORE)
    write_families(clusters, attached, OUT_ATTACH)
    logger.info('%d clusters -> %d plover families, %d attach families',
                len(cluster_species), len(set(plover.values())), len(set(attached.values())))


if __name__ == '__main__':
    main()
