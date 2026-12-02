"""
Assign each protein of one extra proteome to an OrthoDB OG at every OrthoDB level its species falls under, from its
DIAMOND hits against the mapping references (headers >gene|level:og,...).
"""
# imports
# -------
import gzip
import os
from collections import Counter
from itertools import groupby

from discovery_lib import assign_gene


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
HITS            = snakemake.input['hits']
LEVELS          = [level for level in snakemake.params['levels'].split(',') if level]
OUT_GENES       = snakemake.output['genes']
OUT_COPIES      = snakemake.output['copies']


# functions
# ---------

def parse_reference(
    sseqid:     str,
    ) ->        dict:
    """{level: og} from a reference header 'gene|level:og,level:og'."""

    labels = sseqid.split('|', 1)[1]
    return dict(label.split(':', 1) for label in labels.split(','))


def read_hits(
    hits_path:  str,
    ):
    """(query, [(bitscore, {level: og})]) per query; DIAMOND writes each query's hits together."""

    with gzip.open(hits_path, 'rt') as handle:
        rows = (line.rstrip('\n').split('\t') for line in handle)
        for query, query_hits in groupby(rows, key=lambda row: row[0]):
            yield query, [(float(row[2]), parse_reference(row[1])) for row in query_hits]


def main():
    logger.info('Assigning proteins at %d levels...', len(LEVELS))
    copies     = Counter()
    n_proteins = 0

    with gzip.open(OUT_GENES, 'wt') as out:
        out.write('protein\tlevel\tog\tbitscore\n')
        for query, hits in read_hits(HITS):
            n_proteins += 1
            for level, (og, bitscore) in assign_gene(hits, LEVELS).items():
                out.write(f'{query}\t{level}\t{og}\t{bitscore}\n')
                copies[(level, og)] += 1

    with open(OUT_COPIES, 'w') as out:
        out.write('level\tog\tcopies\n')
        for (level, og), count in sorted(copies.items()):
            out.write(f'{level}\t{og}\t{count}\n')
    logger.info('%d proteins with hits, %d level-OG pairs', n_proteins, len(copies))


if __name__ == '__main__':
    main()
