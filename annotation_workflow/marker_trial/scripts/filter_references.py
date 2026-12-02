"""Reference proteins of the OGs a first pass found (Fragmented counts), for the second pass."""
# imports
# -------
import csv
import gzip
import os


# logging init
# ------------
from log_config import configure_logger
logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])


# snakefile parameters
# --------------------
CALLS       = snakemake.input['calls']
REFS        = snakemake.input['refs']
OUT         = snakemake.output['refs']


def main():
    with gzip.open(CALLS, 'rt', newline='') as handle:
        found = {row['og'] for row in csv.DictReader(handle, delimiter='\t')}

    kept, keep = 0, False
    with open(REFS) as source, open(OUT, 'w') as out:
        for line in source:
            if line.startswith('>'):
                keep  = line.rstrip('\n').rpartition('|')[2] in found
                kept += keep
            if keep:
                out.write(line)
    logger.info('%d references of %d OGs', kept, len(found))


if __name__ == '__main__':
    main()
