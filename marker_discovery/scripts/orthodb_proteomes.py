"""
Write the proteome of each picked OrthoDB organism from OrthoDB's sequence file, in one pass over it.

Headers become the gene id alone (OrthoFinder keeps the first word; the dump adds the organism after a tab).
"""
# imports
# -------
import gzip
import os


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
SEQUENCES       = snakemake.input['sequences']
FOREIGN         = snakemake.input.get('foreign')      # not in the homology trial
ORGANISMS       = snakemake.params['organisms']
OUT_DIR         = snakemake.params['out_dir']
OUTPUTS         = snakemake.output['proteomes']


# functions
# ---------

def split_proteomes(
    sequences:  str,
    organisms:  list,
    out_dir:    str,
    foreign:    set,
    ) ->        dict:
    """Write {out_dir}/{organism}.faa for each organism, without the foreign proteins; returns the proteins written per
    organism."""

    handles     = {organism: open(f'{out_dir}/{organism}.faa', 'w') for organism in organisms}
    written     = {organism: 0 for organism in organisms}
    seen        = set()
    current     = None

    with gzip.open(sequences, 'rt') as handle:
        for line in handle:
            if line.startswith('>'):
                gene     = line[1:].split(None, 1)[0]
                organism = gene.split(':')[0]
                # a gene listed twice would be two proteins to OrthoFinder
                current  = handles.get(organism) if gene not in seen and gene not in foreign else None
                if current:
                    seen.add(gene)
                    written[organism] += 1
                    current.write(f'>{gene}\n')
            elif current:
                current.write(line)

    for handle in handles.values():
        handle.close()
    return written


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    foreign = set()
    if FOREIGN:
        with gzip.open(FOREIGN, 'rt') as handle:
            foreign = set(handle.read().split())
    logger.info('Splitting %d proteomes out of %s...', len(ORGANISMS), SEQUENCES)
    written = split_proteomes(SEQUENCES, ORGANISMS, OUT_DIR, foreign)

    empty = [organism for organism, count in written.items() if count == 0]
    if empty:
        raise ValueError(f'no sequences for {empty}: is the sequence file from the same OrthoDB release as the tables?')
    logger.info('%d proteins in total', sum(written.values()))


if __name__ == '__main__':
    main()
