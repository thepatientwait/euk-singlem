"""
Supplementary figure S1 of the annotator benchmark: every genome x every metric for every tool, the whole summary table in one view.
"""
# imports
# -------
import logging
import sys

import polars               as pl
import numpy                as np
import matplotlib.pyplot    as plt

# logging init
# ------------
logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
logger = logging.getLogger('figure_benchmark_s1_heatmap')

# snakefile parameters
# --------------------
SUMMARY             = snakemake.input['summary']
BUSCO               = snakemake.input['busco']
PER_OG              = snakemake.input['per_og']
NO_INTRON_GENOMES   = snakemake.params['no_intron_genomes']
SCRIPTS_DIR         = snakemake.params['scripts_dir']
OUTPUT_PATTERN      = snakemake.params['output_pattern']

sys.path.insert(0, SCRIPTS_DIR)
import figure_benchmark_lib     as fl

# constants
# ---------

# column of the metric table -> label; every metric is a fraction between 0 and 1 (BUSCO is rescaled)
METRICS         = [
    ('recall',              'marker recall'),
    ('mean_cds_overlap',    'CDS overlap'),
    ('intron_sensitivity',  'intron sens.'),
    ('intron_precision',    'intron prec.'),
    ('gene_precision',      'gene prec.'),
    ('locus_precision',     'locus prec.'),
    ('gw_junction_recall',  'RNA junction recall'),
    ('gw_intron_precision', 'RNA intron prec.'),
    ('busco_complete',      'BUSCO complete'),
    ]

# the intron metrics of these genomes cannot be judged (essentially intronless, or introns below the aligner's minimum)
INTRON_COLUMNS  = ['intron_sensitivity', 'intron_precision', 'gw_junction_recall', 'gw_intron_precision']

# functions
# ---------
def tool_matrix(
    table:          pl.DataFrame,
    tool:           str,
    genomes:        list,
    ) ->            np.ndarray:
    """Genome x metric matrix of one tool (NaN where a metric does not exist or cannot be judged)."""
    mine = table.filter(pl.col('tool') == tool)
    matrix = np.full((len(genomes), len(METRICS)), np.nan)
    for i, genome in enumerate(genomes):
        rows = mine.filter(pl.col('genome_acc') == genome).to_dicts()
        for j, (column, _) in enumerate(METRICS):
            if rows and rows[0][column] is not None:
                matrix[i, j] = rows[0][column] / (100 if column == 'busco_complete' else 1)
                if column in INTRON_COLUMNS and rows[0]['no_intron_metrics']:
                    matrix[i, j] = np.nan
    return matrix


def make_figure(
    table:          pl.DataFrame,
    palette:        dict,
    ) ->            plt.Figure:
    """One heatmap per tool, genomes in rows, metrics in columns."""
    names = (
        table
        .select('genome_acc', 'refset', 'name')
        .unique()
        .sort('refset', 'name')
        )
    genomes = names['genome_acc'].to_list()
    tools = fl.ALL_TOOLS
    fig, axes = plt.subplots(1, len(tools), figsize=(16, 4.8), sharey=True)
    cmap = plt.get_cmap(palette['cmap']).copy()
    cmap.set_bad('#eeeeee')
    for axis, tool in zip(axes, tools):
        matrix = tool_matrix(table, tool, genomes)
        image = axis.imshow(np.ma.masked_invalid(matrix), cmap=cmap, vmin=0, vmax=1, aspect='auto')
        for (i, j), value in np.ndenumerate(matrix):
            if not np.isnan(value):
                axis.text(j, i, f'{value:.2f}', ha='center', va='center', fontsize=5.5, color='white' if value < 0.5 and palette['clade'] else 'black')
        axis.set_xticks(range(len(METRICS)))
        axis.set_xticklabels([label for _, label in METRICS], rotation=60, ha='right', fontsize=6.5)
        axis.set_title(tool, fontsize=9, color=palette['tool'][tool])
    axes[0].set_yticks(range(len(genomes)))
    axes[0].set_yticklabels([f"{name.split('#')[0]} ({refset})" for name, refset in zip(names['name'], names['refset'])], fontsize=7, style='italic')
    fig.colorbar(image, ax=axes, fraction=0.012, pad=0.01, label='fraction')
    fig.subplots_adjust(bottom=0.32)
    fig.text(0.01, 0.01, 'grey: not defined (no reference or RNA truth, or introns that cannot be judged)', fontsize=6.5, color='#777777')
    return fig


def main() -> None:
    logger.info('Reading the benchmark tables...')
    summary     = fl.read_table(SUMMARY)
    busco       = fl.read_table(BUSCO)
    table       = fl.metric_table(summary, busco, fl.no_intron_genomes(fl.read_table(PER_OG), NO_INTRON_GENOMES))
    for style, palette in fl.STYLES.items():
        logger.info(f'Drawing the {style} version...')
        fl.save_figure(make_figure(table, palette), OUTPUT_PATTERN, style)


if __name__ == '__main__':
    main()
