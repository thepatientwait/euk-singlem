"""
Deep families from the candidate pairs (homology_pairs.py), one table per variant (method, evidence, coverage):
  evidence  foldseek: the pair's Foldseek bit score; hmm: HMM-to-consensus hits passing Plover's thresholds
  coverage  pairs whose Foldseek alignment covers >= this share of both representatives
  method    linkage: single linkage (Plover's full_homolog_clusters.tsv, kept to show how far it chains)
            merge:   core clusters (many species) that are each other's best hit and share <= max_shared species
                     merge (orthologs split by lineage), then each satellite joins its best core's family; old
                     paralogs, present in the same species, stay apart
"""
# imports
# -------
import collections
import os

from homology_lib import components, merge_and_attach, read_clusters, species_of


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
CLUSTERS        = snakemake.input['clusters']
PAIRS           = snakemake.input['pairs']
HMM_HITS        = snakemake.input['hmm_hits']
VARIANTS        = snakemake.params['variants']
MIN_SCORE       = snakemake.params['min_score']
MAX_EVALUE      = snakemake.params['max_evalue']
MIN_COVERAGE    = snakemake.params['min_coverage']
MIN_CORE        = snakemake.params['min_core_species']
MAX_SHARED      = snakemake.params['max_shared_species']
OUTS            = snakemake.output['families']


# functions
# ---------

def hmm_edges(
    domtbl:         str,
    min_score:      float,
    max_evalue:     float,
    min_coverage:   float,
    ) ->            dict:
    """{(a, b) sorted: best score} of passing domain lines in either direction (Plover's filter: score, E-value, and
    the smaller of HMM and consensus coverage)."""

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
                key         = tuple(sorted((query, target)))
                edges[key]  = max(score, edges.get(key, score))
    return edges


def main():
    clusters        = read_clusters(CLUSTERS)
    cluster_species = collections.defaultdict(set)
    for gene, cluster in clusters.items():
        cluster_species[cluster].add(species_of(gene))

    pairs = {}
    with open(PAIRS) as handle:
        for line in handle:
            a, b, bits, coverage = line.rstrip('\n').split('\t')
            pairs[(a, b)] = (float(bits), float(coverage))
    hmm = hmm_edges(HMM_HITS, MIN_SCORE, MAX_EVALUE, MIN_COVERAGE)
    logger.info('%d Foldseek pairs, %d passing HMM links', len(pairs), len(hmm))

    for (method, evidence, coverage), out in zip(VARIANTS, OUTS):
        edges = [(a, b, hmm[(a, b)] if evidence == 'hmm' else bits) for (a, b), (bits, cover) in pairs.items()
                 if cover >= coverage and (evidence == 'foldseek' or (a, b) in hmm)]
        if method == 'linkage':
            family_of = components(cluster_species, ((a, b) for a, b, _ in edges))
        else:
            family_of = merge_and_attach(cluster_species, edges, MIN_CORE, MAX_SHARED)
        with open(out, 'w') as handle:
            handle.writelines(f'{family_of[cluster]}\t{gene}\n' for gene, cluster in clusters.items())
        sizes = collections.Counter(family_of[cluster] for cluster in clusters.values())
        logger.info('%s %s c%s: %d edges, %d families, largest %d genes',
                    method, evidence, coverage, len(edges), len(sizes), max(sizes.values()))


if __name__ == '__main__':
    main()
