"""
Supplementary figure S3 of the annotator benchmark: miniprot against miniprot_sensitive. What the extra sensitivity gains in marker recall, and what it costs in CPU time.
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
logger = logging.getLogger('figure_benchmark_s3_sensitive')

# snakefile parameters
# --------------------
SUMMARY             = snakemake.input['summary']
RUNTIME             = snakemake.input['runtime']
GENOMES             = snakemake.input['genomes']
DB_STATS            = snakemake.params['db_stats']
DB_TAXONOMY         = snakemake.params['db_taxonomy']
SCRIPTS_DIR         = snakemake.params['scripts_dir']
TAXA_DIR            = snakemake.params['taxa_dir']
OUTPUT_PATTERN      = snakemake.params['output_pattern']

sys.path.insert(0, SCRIPTS_DIR)
import figure_benchmark_lib     as fl

# constants
# ---------
BASE            = 'miniprot'
SENSITIVE       = 'miniprot_sensitive'

# functions
# ---------
def paired_table(
    summary:        pl.DataFrame,
    runtime:        pl.DataFrame,
    ) ->            pl.DataFrame:
    """One row per genome: recall and CPU seconds of both settings, without the genomes where miniprot found no marker (contig names that do not match)."""
    def one_tool(tool, suffix):
        cost = runtime.filter(pl.col('tool') == tool).select('genome_acc', cpu=pl.col('cpu_seconds'))
        return (
            summary
            .filter(pl.col('tool') == tool)
            .select('genome_acc', 'refset', 'name', recall=pl.col('recall'))
            .join(cost, on='genome_acc')
            .rename({'recall': f'recall_{suffix}', 'cpu': f'cpu_{suffix}'})
            )
    paired = (
        one_tool(BASE, 'base')
        .join(one_tool(SENSITIVE, 'sensitive').drop('refset', 'name'), on='genome_acc')
        .filter(pl.col('recall_base') + pl.col('recall_sensitive') > 0)
        .with_columns(
            (pl.col('recall_sensitive') - pl.col('recall_base')).alias('recall_gain'),
            (pl.col('cpu_sensitive') / pl.col('cpu_base')).alias('cpu_ratio'),
            )
        )
    return paired


def make_figure(
    paired:         pl.DataFrame,
    palette:        dict,
    info:           pl.DataFrame,
    ) ->            plt.Figure:
    """a: recall of both settings per genome; b: recall gain against the extra cost."""
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8))
    colour_of = dict(zip(info['genome_acc'], info['colour']))
    for row in paired.iter_rows(named=True):
        colour = colour_of[row['genome_acc']] if palette['clade'] else '#555555'
        axes[0].plot([0, 1], [row['recall_base'], row['recall_sensitive']], '-o', color=colour, ms=4)
        axes[1].scatter(100 * row['recall_gain'], row['cpu_ratio'], color=colour, s=30, zorder=3)
        axes[1].annotate(' '.join(row['name'].split('#')[0].split()[:2]), (100 * row['recall_gain'], row['cpu_ratio']),
                         xytext=(4, 3), textcoords='offset points', fontsize=6, style='italic')
    axes[0].set_xticks([0, 1])
    axes[0].set_xticklabels([BASE, SENSITIVE], fontsize=8)
    axes[0].set_xlim(-0.3, 1.3)
    axes[0].set_ylabel('marker recall', fontsize=8)
    axes[1].axvline(0, color='#bbbbbb', lw=0.8)
    axes[1].set_yscale('log')
    axes[1].set_xlabel('recall gain of the sensitive setting (percentage points)', fontsize=8)
    axes[1].set_ylabel('CPU time, sensitive / default', fontsize=8)
    axes[1].axhline(paired['cpu_ratio'].median(), color='#111111', lw=1, ls=':')
    axes[1].text(0.02, paired['cpu_ratio'].median(), f"median {paired['cpu_ratio'].median():.0f}x", transform=axes[1].get_yaxis_transform(),
                 ha='left', va='bottom', fontsize=7)
    for axis, letter in zip(axes, 'ab'):
        axis.text(-0.12, 1.06, letter, transform=axis.transAxes, fontsize=14, fontweight='bold')
    return fig


def main() -> None:
    logger.info('Reading the benchmark tables...')
    summary     = fl.read_table(SUMMARY)
    runtime     = fl.read_table(RUNTIME)
    info        = fl.genome_info(fl.read_table(GENOMES), DB_TAXONOMY, DB_STATS, TAXA_DIR)
    paired      = paired_table(summary, runtime)
    for style, palette in fl.STYLES.items():
        logger.info(f'Drawing the {style} version...')
        fl.save_figure(make_figure(paired, palette, info), OUTPUT_PATTERN, style)


if __name__ == '__main__':
    main()
