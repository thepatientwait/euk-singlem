"""
Supplementary figure S7 of the annotator benchmark: marker recall of the homology-based tools against the number of reference proteins they were given.
The runs given as extra runs (the full marker references) are drawn next to this one, so the test subset and the full references share one axis.
"""
# imports
# -------
import logging
import sys

import polars               as pl
import matplotlib.pyplot    as plt

# logging init
# ------------
logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
logger = logging.getLogger('figure_benchmark_s7_references')

# snakefile parameters
# --------------------
SUMMARY             = snakemake.input['summary']
RUNTIME             = snakemake.input['runtime']
EXTRA_SUMMARIES     = snakemake.input['extra_summaries']
EXTRA_RUNTIMES      = snakemake.input['extra_runtimes']
RUN_LABEL           = snakemake.params['run_label']
EXTRA_LABELS        = snakemake.params['extra_labels']
SCRIPTS_DIR         = snakemake.params['scripts_dir']
OUTPUT_PATTERN      = snakemake.params['output_pattern']

sys.path.insert(0, SCRIPTS_DIR)
import figure_benchmark_lib     as fl

# constants
# ---------

# the tools that are given reference proteins (Augustus is not), and one marker per run
HOMOLOGY_TOOLS  = ['metaeuk', 'miniprot', 'miniprot_sensitive']
RUN_MARKERS     = ['o', 's', '^', 'D']
REFERENCE_TICKS = [50, 100, 200, 500, 1000, 2000, 5000]

# functions
# ---------
def recall_by_references(
    summary:        pl.DataFrame,
    runtime:        pl.DataFrame,
    ) ->            pl.DataFrame:
    """Recall and reference count per genome and homology tool; a genome with recall 0 is a contig-name failure and says nothing about the references."""
    return (
        summary
        .filter(pl.col('tool').is_in(HOMOLOGY_TOOLS), pl.col('recall') > fl.FAILED_RECALL)
        .select('genome_acc', 'tool', 'recall')
        .join(runtime.select('genome_acc', 'tool', 'n_refs'), on=['genome_acc', 'tool'])
        .drop_nulls('n_refs')
        )


def make_figure(
    runs:           dict,
    palette:        dict,
    ) ->            plt.Figure:
    """Recall against the number of reference proteins (log), tool by colour and run by marker."""
    fig, axis = plt.subplots(figsize=(5.6, 3.9))
    for marker, (label, table) in zip(RUN_MARKERS, runs.items()):
        for tool in HOMOLOGY_TOOLS:
            mine = table.filter(pl.col('tool') == tool)
            axis.scatter(mine['n_refs'], mine['recall'], s=28, marker=marker, color=palette['tool'][tool], label=f'{tool}, {label}', zorder=3)
    axis.set_xscale('log')
    axis.set_xticks(REFERENCE_TICKS)
    axis.set_xticklabels(REFERENCE_TICKS)
    axis.minorticks_off()
    axis.set_xlabel('reference proteins given to the tool', fontsize=8)
    axis.set_ylabel('marker recall', fontsize=8)
    axis.set_ylim(-0.04, 1.08)
    axis.legend(fontsize=6, frameon=False, loc='lower right')
    return fig


def main() -> None:
    logger.info('Reading the benchmark tables...')
    runs = {RUN_LABEL: recall_by_references(fl.read_table(SUMMARY), fl.read_table(RUNTIME))}
    for label, summary, runtime in zip(EXTRA_LABELS, EXTRA_SUMMARIES, EXTRA_RUNTIMES):
        runs[label] = recall_by_references(fl.read_table(summary), fl.read_table(runtime))
    for style, palette in fl.STYLES.items():
        logger.info(f'Drawing the {style} version...')
        fl.save_figure(make_figure(runs, palette), OUTPUT_PATTERN, style)


if __name__ == '__main__':
    main()
