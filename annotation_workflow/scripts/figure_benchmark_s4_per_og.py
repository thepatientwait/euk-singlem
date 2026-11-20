"""
Supplementary figure S4 of the annotator benchmark: which marker OGs each tool finds, genome by genome. One panel per genome, a row per tool,
a column per reference marker OG, ordered so the OGs that tools miss are together on the right.
"""
# imports
# -------
import logging
import math
import sys

import polars               as pl
import numpy                as np
import matplotlib.pyplot    as plt

from matplotlib.colors      import ListedColormap

# logging init
# ------------
logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
logger = logging.getLogger('figure_benchmark_s4_per_og')

# snakefile parameters
# --------------------
PER_OG              = snakemake.input['per_og']
SCRIPTS_DIR         = snakemake.params['scripts_dir']
OUTPUT_PATTERN      = snakemake.params['output_pattern']

sys.path.insert(0, SCRIPTS_DIR)
import figure_benchmark_lib     as fl

# constants
# ---------
COLUMNS         = 3     # genome panels per row

# functions
# ---------
def found_matrix(
    per_og:         pl.DataFrame,
    genome:         str,
    ) ->            np.ndarray:
    """Tool x OG matrix of 0/1 (marker found), OGs sorted by how many tools find them, most first."""
    mine = (
        per_og
        .filter(pl.col('genome_acc') == genome)
        .group_by('og', 'tool')
        .agg(pl.col('found').max())
        )
    wide = (
        mine
        .pivot(on='tool', index='og', values='found')
        .with_columns(pl.sum_horizontal([pl.col(t) for t in fl.ALL_TOOLS if t in mine['tool'].unique()]).alias('n_found'))
        .sort('n_found', descending=True)
        )
    return np.array([wide[tool].fill_null(0).to_numpy() if tool in wide.columns else np.zeros(len(wide)) for tool in fl.ALL_TOOLS])


def make_figure(
    per_og:         pl.DataFrame,
    palette:        dict,
    ) ->            plt.Figure:
    """A grid of small found / missed maps, one per genome."""
    genomes = (
        per_og
        .select('genome_acc', 'refset', 'name')
        .unique()
        .sort('refset', 'name')
        )
    rows = math.ceil(len(genomes) / COLUMNS)
    fig, axes = plt.subplots(rows, COLUMNS, figsize=(13, 2.1 * rows), squeeze=False)
    cmap = ListedColormap(['#eeeeee', palette['tool']['miniprot']])
    for axis, row in zip(axes.flat, genomes.iter_rows(named=True)):
        matrix = found_matrix(per_og, row['genome_acc'])
        axis.imshow(matrix, cmap=cmap, vmin=0, vmax=1, aspect='auto', interpolation='nearest')
        axis.set_yticks(range(len(fl.ALL_TOOLS)))
        axis.set_yticklabels(fl.ALL_TOOLS, fontsize=6)
        axis.set_xticks([])
        axis.set_title(f"{' '.join(row['name'].split('#')[0].split()[:2])} ({row['refset']}): {matrix.shape[1]} OGs", fontsize=7.5, style='italic')
    for axis in list(axes.flat)[len(genomes):]:
        axis.axis('off')
    fig.tight_layout()
    fig.text(0.5, -0.01, 'coloured: marker found; grey: missed (a genome where every tool misses everything has contig names that do not match: S5)', ha='center', fontsize=7, color='#555555')
    return fig


def main() -> None:
    logger.info('Reading the benchmark tables...')
    per_og      = fl.read_table(PER_OG)
    for style, palette in fl.STYLES.items():
        logger.info(f'Drawing the {style} version...')
        fl.save_figure(make_figure(per_og, palette), OUTPUT_PATTERN, style)


if __name__ == '__main__':
    main()
