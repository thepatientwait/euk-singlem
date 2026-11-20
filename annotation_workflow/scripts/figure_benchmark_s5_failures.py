"""
Supplementary figure S5 of the annotator benchmark: the failure cases, each with its cause. Contig names that do not match (a, with the runs given as
extra runs shown next to this one, e.g. before and after the fix), a tool that fails on one genome (b), and a genome with almost no introns (c).
"""
# imports
# -------
import logging
import sys
import textwrap

import polars               as pl
import numpy                as np
import matplotlib.pyplot    as plt

# logging init
# ------------
logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
logger = logging.getLogger('figure_benchmark_s5_failures')

# snakefile parameters
# --------------------
SUMMARY             = snakemake.input['summary']
BUSCO               = snakemake.input['busco']
PER_OG              = snakemake.input['per_og']
EXTRA_SUMMARIES     = snakemake.input['extra_summaries']
RUN_LABEL           = snakemake.params['run_label']
EXTRA_LABELS        = snakemake.params['extra_labels']
NO_INTRON_GENOMES   = snakemake.params['no_intron_genomes']
SCRIPTS_DIR         = snakemake.params['scripts_dir']
OUTPUT_PATTERN      = snakemake.params['output_pattern']

sys.path.insert(0, SCRIPTS_DIR)
import figure_benchmark_lib     as fl

# constants
# ---------

# below this share of the published annotation's sequence names found in the genome, the published-annotation numbers of the genome mean nothing
MISMATCH_BELOW  = 0.5

# what is known of each cause (the benchmark's own notes); b has no known cause yet
CAUSES          = {
    'a': 'contig names of the published annotation do not match the genome (RefSeq vs GenBank); the `fix-contigs` step renames them',
    'b': 'cause not known yet: the species model does not fit, or the run failed',
    'c': 'essentially intronless genomes: intron precision and sensitivity are not defined',
    }

# functions
# ---------
def contig_shares(
    runs:           dict,
    ) ->            pl.DataFrame:
    """Share of the published sequence names found in the genome, per genome and run (one row of each genome: the share does not depend on the tool)."""
    frames = []
    for label, summary in runs.items():
        frames.append(
            summary
            .filter(pl.col('tool') == 'miniprot')
            .select('genome_acc', 'name', 'reference_contig_share')
            .with_columns(pl.lit(label).alias('run'))
            )
    return pl.concat(frames)


def panel_contigs(
    axis,
    shares:         pl.DataFrame,
    palette:        dict,
    ) ->            None:
    """a: contig share per genome and run."""
    runs = shares['run'].unique(maintain_order=True).to_list()
    genomes = shares['name'].unique(maintain_order=True).to_list()
    width = 0.8 / len(runs)
    for k, run in enumerate(runs):
        mine = shares.filter(pl.col('run') == run)
        values = [mine.filter(pl.col('name') == name)['reference_contig_share'].to_list() for name in genomes]
        axis.bar(np.arange(len(genomes)) + k * width, [v[0] if v else 0 for v in values], width,
                 color=palette['tool']['miniprot'] if k == 0 else '#999999', label=run)
    for i, name in enumerate(genomes):
        share = shares.filter(pl.col('name') == name)['reference_contig_share'][0]
        if share < MISMATCH_BELOW:
            axis.scatter([i], [0.02], marker='x', color='#111111', s=30, zorder=4)
    axis.axhline(MISMATCH_BELOW, color='#111111', lw=0.8, ls=':')
    axis.set_xticks(np.arange(len(genomes)) + 0.4 - width / 2)
    axis.set_xticklabels([' '.join(name.split('#')[0].split()[:2]) for name in genomes], rotation=45, ha='right', fontsize=6.5, style='italic')
    axis.set_ylabel('share of published contig names in the genome', fontsize=7)
    axis.legend(fontsize=6.5, frameon=False)


def panel_tool_failures(
    axis,
    table:          pl.DataFrame,
    ) ->            None:
    """b: the tool that found none of the markers on a genome with matching contig names: its predicted gene models on every genome, the failed one marked."""
    failed = (
        table
        .filter(pl.col('recall') <= fl.FAILED_RECALL, pl.col('reference_contig_share') >= MISMATCH_BELOW)
        .select('genome_acc', 'name', 'tool')
        )
    if failed.is_empty():
        axis.text(0.5, 0.5, 'no tool failed on a genome with matching contig names', transform=axis.transAxes, ha='center', fontsize=8)
        axis.axis('off')
        return
    tool = failed['tool'][0]
    mine = (
        table
        .filter(pl.col('tool') == tool)
        .sort('predicted_models')
        )
    is_failed = [acc in failed['genome_acc'].to_list() for acc in mine['genome_acc']]
    axis.barh(range(len(mine)), mine['predicted_models'], color=['#D55E00' if f else '#999999' for f in is_failed])
    axis.set_xscale('log')
    axis.set_yticks(range(len(mine)))
    axis.set_yticklabels([' '.join(name.split('#')[0].split()[:2]) for name in mine['name']], fontsize=6.5, style='italic')
    for i, row in enumerate(mine.iter_rows(named=True)):
        if is_failed[i]:
            axis.text(row['predicted_models'], i, f" BUSCO {row['busco_complete']:.0f}%", va='center', fontsize=6.5)
    axis.set_xlabel(f'gene models predicted by {tool}', fontsize=7)


def panel_introns(
    axis,
    per_og:         pl.DataFrame,
    no_intron:      list,
    ) ->            None:
    """c: introns per published marker gene, per genome: the excluded genomes have almost none."""
    perg = (
        per_og
        .filter(pl.col('tool') == 'miniprot')
        .group_by('genome_acc', 'name')
        .agg(pl.col('ref_introns').mean().alias('introns_per_gene'))
        .sort('introns_per_gene')
        )
    colours = ['#D55E00' if acc in no_intron else '#999999' for acc in perg['genome_acc']]
    axis.barh(range(len(perg)), perg['introns_per_gene'], color=colours)
    axis.set_yticks(range(len(perg)))
    axis.set_yticklabels([' '.join(name.split('#')[0].split()[:2]) for name in perg['name']], fontsize=6.5, style='italic')
    axis.set_xlabel('introns per published marker gene', fontsize=7)


def make_figure(
    runs:           dict,
    table:          pl.DataFrame,
    per_og:         pl.DataFrame,
    palette:        dict,
    no_intron:      list,
    ) ->            plt.Figure:
    """The three failure cases with their cause above each."""
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4), gridspec_kw={'wspace': 0.45})
    panel_contigs(axes[0], contig_shares(runs), palette)
    panel_tool_failures(axes[1], table)
    panel_introns(axes[2], per_og, no_intron)
    for axis, letter in zip(axes, 'abc'):
        axis.text(-0.1, 1.24, letter, transform=axis.transAxes, fontsize=14, fontweight='bold')
        axis.text(0, 1.03, textwrap.fill(CAUSES[letter], 55), transform=axis.transAxes, fontsize=6.5, va='bottom', color='#555555')
    return fig


def main() -> None:
    logger.info('Reading the benchmark tables...')
    summary     = fl.read_table(SUMMARY)
    busco       = fl.read_table(BUSCO)
    per_og      = fl.read_table(PER_OG)
    no_intron   = fl.no_intron_genomes(per_og, NO_INTRON_GENOMES)
    table       = fl.metric_table(summary, busco, no_intron)
    runs        = {RUN_LABEL: summary} | {label: fl.read_table(path) for label, path in zip(EXTRA_LABELS, EXTRA_SUMMARIES)}
    for style, palette in fl.STYLES.items():
        logger.info(f'Drawing the {style} version...')
        fl.save_figure(make_figure(runs, table, per_og, palette, no_intron), OUTPUT_PATTERN, style)


if __name__ == '__main__':
    main()
