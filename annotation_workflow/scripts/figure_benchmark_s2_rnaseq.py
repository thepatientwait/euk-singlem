"""
Supplementary figure S2 of the annotator benchmark: the genome-wide RNA-seq check. Junction recall by expression bin (a), and intron precision against
the RNA-seq junctions (b), which is the only intron truth for a genome without a published annotation.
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
logger = logging.getLogger('figure_benchmark_s2_rnaseq')

# snakefile parameters
# --------------------
SUMMARY             = snakemake.input['summary']
BUSCO               = snakemake.input['busco']
PER_OG              = snakemake.input['per_og']
GENOMES             = snakemake.input['genomes']
DB_STATS            = snakemake.params['db_stats']
DB_TAXONOMY         = snakemake.params['db_taxonomy']
NO_INTRON_GENOMES   = snakemake.params['no_intron_genomes']
SCRIPTS_DIR         = snakemake.params['scripts_dir']
TAXA_DIR            = snakemake.params['taxa_dir']
OUTPUT_PATTERN      = snakemake.params['output_pattern']

sys.path.insert(0, SCRIPTS_DIR)
import figure_benchmark_lib     as fl

# constants
# ---------

# expression bins of the RNA-seq junctions (reads supporting the junction); a junction with few reads is the hard one
BINS            = [
    ('gw_junction_recall_in_loci_3_9',      '3-9'),
    ('gw_junction_recall_in_loci_10_99',    '10-99'),
    ('gw_junction_recall_in_loci_100plus',  '100+'),
    ]

# functions
# ---------
def rna_genomes(
    table:          pl.DataFrame,
    ) ->            pl.DataFrame:
    """Rows of the genomes whose RNA-seq truth has junctions and whose introns can be judged; no genome is hollow here, the RNA numbers do not depend on a published annotation."""
    return (
        table
        .filter(pl.col('gw_truth_junctions') > 0, ~pl.col('no_intron_metrics'))
        .with_columns(pl.lit(False).alias('failed'))
        )


def panel_bins(
    axes:           list,
    table:          pl.DataFrame,
    palette:        dict,
    info:           pl.DataFrame,
    ) ->            None:
    """a: one panel per tool, each genome a line over the three expression bins."""
    colour_of = dict(zip(info['genome_acc'], info['colour']))
    for axis, tool in zip(axes, fl.TOOLS):
        mine = table.filter(pl.col('tool') == tool)
        for row in mine.iter_rows(named=True):
            values = [row[column] for column, _ in BINS]
            colour = colour_of[row['genome_acc']] if palette['clade'] else '#555555'
            axis.plot(range(len(BINS)), [np.nan if v is None else v for v in values], '-o', color=colour, ms=4, lw=1, alpha=0.9)
        medians = [mine[column].drop_nulls().median() for column, _ in BINS]
        axis.plot(range(len(BINS)), medians, color='#111111', lw=2.5, zorder=4)
        axis.set_xticks(range(len(BINS)))
        axis.set_xticklabels([label for _, label in BINS], fontsize=7)
        axis.set_title(tool, fontsize=8.5, color=palette['tool'][tool])
        axis.set_ylim(-0.04, 1.04)
    axes[0].set_ylabel('junction recall in predicted loci', fontsize=8)
    for axis in axes:
        axis.set_xlabel('reads supporting the junction', fontsize=7)
    for axis in axes[1:]:
        axis.set_yticklabels([])


def make_figure(
    table:          pl.DataFrame,
    palette:        dict,
    info:           pl.DataFrame,
    ) ->            plt.Figure:
    """Lay out a (three tools) and b (intron precision against the RNA-seq junctions)."""
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.6), gridspec_kw={'width_ratios': [1, 1, 1, 1.2], 'wspace': 0.12})
    data = rna_genomes(table)
    panel_bins(axes[:3], data, palette, info)
    fl.strip(axes[3], data.filter(pl.col('tool').is_in(fl.TOOLS)), 'gw_intron_precision', fl.TOOLS, palette, info)
    axes[3].set_title('intron precision vs RNA-seq', fontsize=8.5)
    axes[3].set_ylim(-0.04, 1.04)
    for axis, letter in zip([axes[0], axes[3]], 'ab'):
        axis.text(-0.12, 1.1, letter, transform=axis.transAxes, fontsize=14, fontweight='bold')
    return fig


def main() -> None:
    logger.info('Reading the benchmark tables...')
    summary     = fl.read_table(SUMMARY)
    busco       = fl.read_table(BUSCO)
    info        = fl.genome_info(fl.read_table(GENOMES), DB_TAXONOMY, DB_STATS, TAXA_DIR)
    table       = fl.metric_table(summary, busco, fl.no_intron_genomes(fl.read_table(PER_OG), NO_INTRON_GENOMES))
    for style, palette in fl.STYLES.items():
        logger.info(f'Drawing the {style} version...')
        fl.save_figure(make_figure(table, palette, info), OUTPUT_PATTERN, style)


if __name__ == '__main__':
    main()
