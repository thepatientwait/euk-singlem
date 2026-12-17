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
FOREIGN_DIR     = snakemake.params.get('foreign_dir')
OUTPUTS         = snakemake.output['proteomes']


# functions
# ---------

def split_proteomes(
    sequences:  str,
    organisms:  list,
    out_dir:    str,
    foreign:    set = frozenset(),
    foreign_dir: str = None,
    ) ->        dict:
    """Write {out_dir}/{organism}.faa for each organism, with the foreign proteins in {foreign_dir} instead; returns the
    proteins written per organism."""

    handles     = {organism: open(f'{out_dir}/{organism}.faa', 'w') for organism in organisms}
    removed     = {organism: open(f'{foreign_dir}/{organism}.faa', 'w') for organism in organisms} if foreign else {}
    written     = {organism: 0 for organism in organisms}
    seen        = set()
    current     = None

    with gzip.open(sequences, 'rt') as handle:
        for line in handle:
            if line.startswith('>'):
                gene     = line[1:].split(None, 1)[0]
                organism = gene.split(':')[0]
                # a gene listed twice would be two proteins to OrthoFinder
                current  = (removed if gene in foreign else handles).get(organism) if gene not in seen else None
                if current:
                    seen.add(gene)
                    written[organism] += gene not in foreign
                    current.write(f'>{gene}\n')
            elif current:
                current.write(line)

    for handle in [*handles.values(), *removed.values()]:
        handle.close()
    return written


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    foreign = set()
    if FOREIGN:
        with gzip.open(FOREIGN, 'rt') as handle:
            foreign = set(handle.read().split())
        os.makedirs(FOREIGN_DIR, exist_ok=True)
    logger.info('Splitting %d proteomes out of %s...', len(ORGANISMS), SEQUENCES)
    written = split_proteomes(SEQUENCES, ORGANISMS, OUT_DIR, foreign, FOREIGN_DIR)

    empty = [organism for organism, count in written.items() if count == 0]
    if empty:
        raise ValueError(f'no sequences for {empty}: is the sequence file from the same OrthoDB release as the tables?')
    logger.info('%d proteins in total', sum(written.values()))


if __name__ == '__main__':
    main()
