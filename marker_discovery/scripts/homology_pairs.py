"""
Candidate pairs for the deep level: MMseqs2 clusters whose representatives' ProstT5/Foldseek hits pass Plover's
thresholds and cover most of both proteins. Replaces Plover's superclusters (single linkage over the same hits), which
in eukaryotes chained thousands of unrelated families into one component (2026-12-07: 60% of the trial's proteins,
35,574 OrthoDB OGs). Writes the pairs, and for every paired cluster its FASTA and its partners for the HMM step.
"""
# imports
# -------
import collections
import os

from homology_lib import foldseek_pairs, read_clusters


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
HITS            = snakemake.input['hits']
CLUSTERS        = snakemake.input['clusters']
REPS            = snakemake.input['reps']
PROTEOME        = snakemake.input['proteome']
MAX_EVALUE      = snakemake.params['max_evalue']
MIN_BITS        = snakemake.params['min_bits']
MIN_COVERAGE    = snakemake.params['min_coverage']
OUT_PAIRS       = snakemake.output['pairs']
OUT_DIR         = snakemake.output['cluster_dir']


# functions
# ---------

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
    lengths     = {name: len(sequence) for name, sequence in read_fasta(REPS).items()}
    logger.info('Reading Foldseek hits of %d representatives...', len(lengths))
    with open(HITS) as handle:
        pairs   = foldseek_pairs(handle, lengths, MAX_EVALUE, MIN_BITS, MIN_COVERAGE)
    partners    = collections.defaultdict(list)
    for a, b in pairs:
        partners[a].append(b)
        partners[b].append(a)
    logger.info('%d pairs of %d clusters', len(pairs), len(partners))

    with open(OUT_PAIRS, 'w') as out:
        out.writelines(f'{a}\t{b}\t{bits}\t{coverage}\n' for (a, b), (bits, coverage) in pairs.items())

    members     = collections.defaultdict(list)
    for gene, cluster in read_clusters(CLUSTERS).items():
        if cluster in partners:
            members[cluster].append(gene)
    sequences   = read_fasta(PROTEOME)
    os.makedirs(OUT_DIR, exist_ok=True)
    for cluster, genes in members.items():
        with open(f'{OUT_DIR}/{cluster}.faa', 'w') as out:
            out.writelines(f'>{gene}\n{sequences[gene]}\n' for gene in genes)
        with open(f'{OUT_DIR}/{cluster}.partners', 'w') as out:
            out.writelines(f'{partner}\n' for partner in partners[cluster])


if __name__ == '__main__':
    main()
