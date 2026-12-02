"""
Superclusters (Plover's "PLM groups"): MMseqs2 clusters whose representatives' ProstT5/Foldseek hits link them, as
single linkage over hits passing Plover's thresholds. Writes each supercluster's member clusters as FASTA files,
one folder per supercluster, for the HMM step.
"""
# imports
# -------
import collections
import os

from homology_lib import components, read_clusters


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
HITS            = snakemake.input['hits']
CLUSTERS        = snakemake.input['clusters']
PROTEOME        = snakemake.input['proteome']
MAX_EVALUE      = snakemake.params['max_evalue']
MIN_BITS        = snakemake.params['min_bits']
OUT_MAP         = snakemake.output['supercluster_map']
OUT_DIR         = snakemake.output['fasta_dir']


# functions
# ---------

def passing_links(
    hits:       str,
    max_evalue: float,
    min_bits:   float,
    ):
    """(query, target) of Foldseek hits (convertalis default columns) between different representatives."""

    with open(hits) as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if fields[0] != fields[1] and float(fields[10]) < max_evalue and float(fields[11]) > min_bits:
                yield fields[0], fields[1]


def read_fasta(
    path:   str,
    ) ->    dict:
    """{id: sequence}."""

    sequences, name = {}, None
    with open(path) as handle:
        for line in handle:
            if line.startswith('>'):
                name            = line[1:].split(None, 1)[0]
                sequences[name] = []
            else:
                sequences[name].append(line.strip())
    return {name: ''.join(parts) for name, parts in sequences.items()}


def main():
    clusters    = read_clusters(CLUSTERS)
    members     = collections.defaultdict(list)
    for gene, cluster in clusters.items():
        members[cluster].append(gene)

    logger.info('Linking %d clusters by structure hits...', len(members))
    root        = components(members, passing_links(HITS, MAX_EVALUE, MIN_BITS))
    groups      = collections.defaultdict(list)
    for cluster, top in root.items():
        groups[top].append(cluster)
    supers      = [sorted(group) for group in groups.values() if len(group) > 1]
    logger.info('%d superclusters of %d clusters', len(supers), sum(map(len, supers)))

    sequences   = read_fasta(PROTEOME)
    os.makedirs(OUT_DIR, exist_ok=True)
    with open(OUT_MAP, 'w') as out_map:
        for index, group in enumerate(supers):
            os.makedirs(f'{OUT_DIR}/{index}')
            for cluster in group:
                out_map.write(f'{index}\t{cluster}\n')
                with open(f'{OUT_DIR}/{index}/{cluster}.faa', 'w') as out:
                    out.writelines(f'>{gene}\n{sequences[gene]}\n' for gene in members[cluster])


if __name__ == '__main__':
    main()
