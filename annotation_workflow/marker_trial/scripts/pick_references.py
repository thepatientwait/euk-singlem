"""
Reference proteins of one exclusion setting: up to N proteins per OG, for every OG of OrthoDB.

An OG's members are dealt one phylum at a time, so the references of an OG are as spread across the tree as they can be and the first of
the 2 is the 1. With 'family' or 'class', proteins of the trial genomes' own family or class are left out.
"""
# imports
# -------
import gzip
import os
import random
import subprocess
from itertools import groupby


# logging init
# ------------
from log_config import configure_logger
logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

from taxonomy import lineage, organism_taxid, read_nodes, taxon_at_or_above


# snakefile parameters
# --------------------
OG_GENES        = snakemake.input['og_genes']
SEQUENCES       = snakemake.input['sequences']
NODES           = snakemake.input['nodes']
EXCLUDE         = snakemake.wildcards['exclude']
TRIAL_TAXIDS    = [str(taxid) for taxid in snakemake.params['taxids']]
DEPTHS          = snakemake.params['depths']
SEED            = snakemake.params['seed']
REFS_OUT        = snakemake.output['refs']


# constants
# ---------
# members kept per OG before the length filter; leaves room for fragments and fusions to be dropped
POOL_SIZE       = 12
# references this far from the OG's median length are fragments or fusions
LENGTH_RANGE    = (0.6, 1.6)


# functions
# ---------

def excluded_taxa(
    parents:    dict,
    ranks:      dict,
    ) ->        set:
    """Families (or classes) of the trial genomes; empty for 'none'."""

    if EXCLUDE == 'none':
        return set()
    return {taxon_at_or_above(lineage(taxid, parents, ranks), EXCLUDE) or taxid for taxid in TRIAL_TAXIDS}


def deal_by_phylum(
    genes:      list,
    phylum_of:  dict,
    rng:        random.Random,
    ) ->        list:
    """Genes one phylum at a time, phyla and the genes within them in random order."""

    by_phylum = {}
    for gene in genes:
        by_phylum.setdefault(phylum_of[organism_taxid(gene)], []).append(gene)
    queues = [by_phylum[phylum] for phylum in sorted(by_phylum)]
    rng.shuffle(queues)
    for queue in queues:
        rng.shuffle(queue)
    dealt = []
    while queues and len(dealt) < POOL_SIZE:
        dealt  += [queue.pop() for queue in queues]
        queues  = [queue for queue in queues if queue]
    return dealt[:POOL_SIZE]


def deal_references(
    parents:    dict,
    ranks:      dict,
    rng:        random.Random,
    ) ->        dict:
    """Gene -> OG of the dealt pool, in the dealt order (the table is grouped by OG, so it is streamed)."""

    skipped     = excluded_taxa(parents, ranks)
    info        = {}    # organism taxid -> (kept, phylum)
    phylum_of   = {}
    dealt       = {}

    def organism_info(taxid):
        if taxid not in info:
            found           = lineage(taxid, parents, ranks)
            keep            = not (EXCLUDE != 'none' and (taxon_at_or_above(found, EXCLUDE) or taxid) in skipped)
            info[taxid]     = keep
            phylum_of[taxid]= found.get('phylum', '')
        return info[taxid]

    with gzip.open(OG_GENES, 'rt') as handle:
        rows = (line.rstrip('\n').split('\t')[:2] for line in handle)
        for og, group in groupby(rows, key=lambda row: row[0]):
            genes = [gene for _, gene in group if organism_info(organism_taxid(gene))]
            for gene in deal_by_phylum(sorted(genes), phylum_of, rng):
                dealt[gene] = og
    return dealt


def read_sequences(
    path:   str,
    wanted: dict,
    ) ->    dict:
    """Sequences of the wanted genes: one pass over the whole OrthoDB FASTA (36 GB compressed)."""

    sequences, name = {}, None
    process = subprocess.Popen(['zcat', path], stdout=subprocess.PIPE)
    for line in process.stdout:
        if line.startswith(b'>'):
            gene = line[1:].split(None, 1)[0].decode()
            name = gene if gene in wanted else None
            if name:
                sequences[name] = []
        elif name:
            sequences[name].append(line.strip())
    if process.wait() != 0:
        raise RuntimeError(f'zcat failed on {path}')
    return {gene: b''.join(parts).decode() for gene, parts in sequences.items()}


def write_references(
    dealt:      dict,
    sequences:  dict,
    ) ->        None:
    """One FASTA per depth, '>gene|og'; within an OG only proteins near the median length."""

    outputs = [open(path, 'w') for path in REFS_OUT]
    for og, genes in groupby(dealt, key=dealt.get):
        genes = [gene for gene in genes if gene in sequences]
        if not genes:
            continue
        median  = sorted(len(sequences[gene]) for gene in genes)[len(genes) // 2]
        typical = [gene for gene in genes if LENGTH_RANGE[0] <= len(sequences[gene]) / median <= LENGTH_RANGE[1]]
        for depth, handle in zip(DEPTHS, outputs):
            for gene in typical[:depth]:
                handle.write(f'>{gene}|{og}\n{sequences[gene]}\n')
    for handle in outputs:
        handle.close()


def main():
    logger.info('Reading the NCBI taxonomy...')
    parents, ranks = read_nodes(os.path.expanduser(NODES))

    logger.info('Dealing references (exclude: %s)...', EXCLUDE)
    dealt = deal_references(parents, ranks, random.Random(SEED))
    logger.info('%d proteins of %d OGs dealt', len(dealt), len(set(dealt.values())))

    logger.info('Reading their sequences out of the OrthoDB FASTA...')
    sequences = read_sequences(SEQUENCES, dealt)
    logger.info('%d of %d found', len(sequences), len(dealt))

    write_references(dealt, sequences)


if __name__ == '__main__':
    main()
