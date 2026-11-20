"""
Main figure of the annotator benchmark: design (a), accuracy (b), cost (c), accuracy against cost (d) and BUSCO on the predicted proteomes (e).
Panel a is a schematic tree of the phyla of the benchmark genomes (any number of genomes per phylum, with the contig N50 of each), so the same script draws the
test subset, the per-phylum run (two genomes per phylum) and any other run.

Reads the tables of one benchmark run (summary, runtime, busco_proteins, genomes) and writes the figure twice, a colour version ('print') and a
two-colour version ('duotone'), each as png and pdf. The run is only a path, so the same script plots the test subset, panel A or the full references.
"""
# imports
# -------
import logging
import sys

import polars               as pl
import numpy                as np
import matplotlib.pyplot    as plt

from matplotlib.gridspec    import GridSpec, GridSpecFromSubplotSpec
from pathlib                import Path

# logging init
# ------------
logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s')
logger = logging.getLogger('figure_benchmark_main')

# snakefile parameters
# --------------------
SUMMARY             = snakemake.input['summary']
RUNTIME             = snakemake.input['runtime']
BUSCO               = snakemake.input['busco']
GENOMES             = snakemake.input['genomes']
PER_OG              = snakemake.input['per_og']
DB_STATS            = snakemake.params['db_stats']
DB_TAXONOMY         = snakemake.params['db_taxonomy']
SKIP_PHYLA          = snakemake.params['skip_phyla']
NO_INTRON_GENOMES   = snakemake.params['no_intron_genomes']
SCRIPTS_DIR         = snakemake.params['scripts_dir']
TAXA_DIR            = snakemake.params['taxa_dir']
TEST_SUBSET         = snakemake.params['test_subset']
OUTPUT_PATTERN      = snakemake.params['output_pattern']

sys.path.insert(0, SCRIPTS_DIR)
import benchmark_cost           as bc
import figure_benchmark_lib     as fl

# constants
# ---------

# schematic eukaryote tree over the phyla (not a measured tree; the groups are those of fl.MAJOR_GROUPS): the order of the rows in panel a
FUNGI           = ((('Ascomycota', 'Basidiomycota'), 'Mucoromycota'), ('Chytridiomycota', 'Microsporidia'))
SAR             = ((('Bacillariophyta', 'Oomycota'), ('Apicomplexa', 'Ciliophora', 'Perkinsozoa')), ('Cercozoa', 'Endomyxa', 'Foraminifera'))
TREE            = (((FUNGI, ('Evosea', 'Discosea')), ('Chlorophyta', ('Haptophyta', SAR))), (('Euglenozoa', 'Heterolobosea'), ('Fornicata', 'Parabasalia', 'Preaxostyla')))

# panel a, axes coordinates
LEAF_X          = 0.20      # where the tree's tips end
TREE_STEP       = 0.028     # horizontal distance between a node and its children
DOT_X           = 0.22      # dot of each genome
ROW_HEIGHT      = 0.19      # inches per genome row of panel a, which sets the height of the figure

# genome-to-genome spread of a point in panel d: the interquartile range
SPREAD          = (25, 75)

# functions
# ---------
def tree_order(
    node,
    ) ->            list:
    """The phyla of the tree, left to right."""
    return [node] if isinstance(node, str) else [leaf for part in node for leaf in tree_order(part)]


def genome_rows(
    info:           pl.DataFrame,
    summary:        pl.DataFrame,
    ) ->            list:
    """Benchmark genomes in tree order, with the truth sources that exist for them; a phylum that is not in the tree goes last."""
    order = tree_order(TREE)
    # RNA-seq truth that failed its checks has no junctions (Synchytrium): it judges nothing
    has_rna = set(summary.filter(pl.col('gw_truth_junctions') > 0)['genome_acc'])
    rows = [{**row, 'published': bool(row['gff_url']), 'rna': row['genome_acc'] in has_rna} for row in info.iter_rows(named=True)]
    return sorted(rows, key=lambda row: (order.index(row['phylum']) if row['phylum'] in order else len(order), -(row['contig_n50'] or 0)))


def draw_tree(
    axis,
    node,
    leaf_y:         dict,
    ) ->            tuple:
    """Draw the clade `node` and return (y, x) of its root; a refset without a genome is skipped."""
    if isinstance(node, str):
        return (leaf_y[node], LEAF_X) if node in leaf_y else None
    children = [child for child in (draw_tree(axis, part, leaf_y) for part in node) if child]
    if len(children) < 2:
        return children[0] if children else None
    x = min(child_x for _, child_x in children) - TREE_STEP
    ys = [child_y for child_y, _ in children]
    axis.plot([x, x], [min(ys), max(ys)], color='#555555', lw=1)
    for child_y, child_x in children:
        axis.plot([x, child_x], [child_y, child_y], color='#555555', lw=1)
    return float(np.mean(ys)), x


def draw_major_groups(
    axis,
    rows:           list,
    ) ->            None:
    """Name the major groups: a bracket left of the tree spanning the rows of each group."""
    for group, phyla in fl.MAJOR_GROUPS.items():
        members = [i for i, row in enumerate(rows) if row['phylum'] in phyla]
        if not members:
            continue
        axis.plot([-0.01, -0.01], [min(members) - 0.35, max(members) + 0.35], color='#333333', lw=1.5)
        axis.text(-0.03, float(np.mean(members)), group, ha='right', va='center', fontsize=7.5, fontweight='bold', color='#333333')


def kilobases(
    bases:          float,
    ) ->            str:
    """Contig N50 as a short label."""
    if not bases:
        return 'n/a'
    return f'{bases / 1e6:.1f} Mb' if bases >= 1e6 else f'{bases / 1e3:.0f} kb'


def panel_design(
    axis,
    rows:           list,
    palette:        dict,
    ) ->            None:
    """a: the genomes on a schematic tree of their phyla, with size, contig N50 and truth sources; the triangle marks the lowest N50 genome of a phylum."""
    axis.set_xlim(-0.30, 1.15)
    axis.set_ylim(len(rows) + 1.0, -2.2)
    axis.axis('off')
    leaf_y = {}
    for phylum in {row['phylum'] for row in rows}:
        ys = [i for i, row in enumerate(rows) if row['phylum'] == phylum]
        leaf_y[phylum] = float(np.mean(ys))
        axis.plot([LEAF_X, LEAF_X], [min(ys), max(ys)], color='#555555', lw=1)
        axis.text(0.61, leaf_y[phylum], phylum, va='center', fontsize=6.3, color='#555555')
    draw_tree(axis, TREE, leaf_y)
    draw_major_groups(axis, rows)
    for i, row in enumerate(rows):
        colour = row['colour'] if palette['clade'] else '#555555'
        axis.plot([LEAF_X, DOT_X], [i, i], color='#555555', lw=1)
        axis.scatter([DOT_X], [i], s=34, color=colour, marker=row['marker'], zorder=3)
        axis.text(DOT_X + 0.025, i, ' '.join(row['name'].split('#')[0].split()[:2]), va='center', fontsize=6.3, style='italic')
        axis.text(0.85, i, f"{row['genome_mb']:.0f}", va='center', ha='right', fontsize=6)
        axis.text(0.96, i, kilobases(row['contig_n50']), va='center', ha='right', fontsize=6)
        for x, has in ((1.03, row['published']), (1.10, row['rna'])):
            axis.scatter([x], [i], s=16, facecolor='#222222' if has else 'none', edgecolor='#222222', lw=0.7)
    for x, label in ((0.85, 'Mb'), (0.96, 'N50'), (1.03, 'pub.'), (1.10, 'RNA')):
        axis.text(x, -0.9, label, ha='right' if x < 1.0 else 'center', va='bottom', fontsize=6.5)
    axis.text(0.04, -0.9, 'schematic tree', fontsize=6, color='#777777', va='bottom')
    if any(row['marker'] == 'v' for row in rows):
        axis.text(0.0, len(rows) + 0.2, '\u25cf highest contig N50 of the phylum    \u25bc lowest', fontsize=6.5, color='#333333', va='center')


def panel_accuracy(
    axes:           list,
    table:          pl.DataFrame,
    palette:        dict,
    info:           pl.DataFrame,
    ) ->            None:
    """b: four accuracy metrics per tool; the intron metrics leave out the genomes whose introns cannot be judged."""
    facets = [
        ('recall',             'marker recall',      False),
        ('mean_cds_overlap',   'CDS overlap',        False),
        ('intron_precision',   'intron precision',   True),
        ('intron_sensitivity', 'intron sensitivity', True),
        ]
    for axis, (column, title, is_intron) in zip(axes, facets):
        data = table.filter(~pl.col('no_intron_metrics')) if is_intron else table
        fl.strip(axis, data.filter(pl.col('tool').is_in(fl.TOOLS)), column, fl.TOOLS, palette, info)
        axis.set_title(title, fontsize=8.5)
        axis.set_ylim(-0.04, 1.08)
    axes[0].set_ylabel('fraction', fontsize=8)
    for axis in axes[1:]:
        axis.set_yticklabels([])


def draw_cost(
    axis,
    runtime:        pl.DataFrame,
    models:         dict,
    palette:        dict,
    ) ->            None:
    """c: CPU-seconds against genome size, log-log, one fitted line per tool (dotted beyond the measured sizes)."""
    for tool in fl.TOOLS:
        mine = runtime.filter(pl.col('tool') == tool)
        colour = palette['tool'][tool]
        axis.scatter(mine['genome_mb'], mine['cpu_seconds'], s=18, color=colour, label=tool, zorder=3)
        model = models[tool]
        measured = np.linspace(model['min_mb_measured'], model['max_mb_measured'], 20)
        beyond   = np.geomspace(model['max_mb_measured'], 1000, 20)
        axis.plot(measured, [bc.predicted(model, mb) for mb in measured], color=colour, lw=1.2)
        axis.plot(beyond,   [bc.predicted(model, mb) for mb in beyond],   color=colour, lw=1.0, ls=':')
    axis.set_xscale('log')
    axis.set_yscale('log')
    axis.set_xlabel('genome size (Mb)', fontsize=8)
    axis.set_ylabel('CPU-seconds per genome', fontsize=8)
    axis.legend(fontsize=7, frameon=False, loc='upper left')


def draw_projection(
    axis,
    models:         dict,
    palette:        dict,
    ) ->            None:
    """Projected CPU-hours of tier A and of the whole database without animals and land plants (the fits, extrapolated)."""
    db = bc.db_genomes(bc.read_tsv(DB_STATS), bc.read_tsv(DB_TAXONOMY), SKIP_PHYLA)
    sets = {'tier A': [mb for _, mb, tier, _ in db if tier == 'A'], 'whole DB': [mb for _, mb, _, microbial in db if microbial]}
    width = 0.8 / len(fl.TOOLS)
    for k, tool in enumerate(fl.TOOLS):
        hours = [sum(bc.predicted(models[tool], mb) for mb in sizes) / 3600 for sizes in sets.values()]
        axis.bar(np.arange(len(sets)) + k * width, hours, width, color=palette['tool'][tool])
    axis.set_yscale('log')
    axis.set_xticks(np.arange(len(sets)) + width)
    axis.set_xticklabels([f'{name}\n{len(sizes):,}' for name, sizes in sets.items()], fontsize=7)
    axis.set_ylabel('projected CPU-hours', fontsize=8)
    axis.set_title('projection (genomes)', fontsize=8.5)


def panel_cost(
    axes:           list,
    runtime:        pl.DataFrame,
    palette:        dict,
    ) ->            None:
    """c: cost against genome size, and next to it the projection to the database."""
    models = bc.cost_models(runtime.to_dicts())
    draw_cost(axes[0], runtime, models, palette)
    if Path(DB_STATS).is_file() and Path(DB_TAXONOMY).is_file():
        draw_projection(axes[1], models, palette)
    else:
        logger.info('No database tables next to this run: panel c has no projection')
        axes[1].axis('off')


def panel_tradeoff(
    axis,
    table:          pl.DataFrame,
    runtime:        pl.DataFrame,
    palette:        dict,
    ) ->            None:
    """d: median intron precision against median CPU-seconds per Mb; the cross is the interquartile range over genomes."""
    cost = runtime.select('genome_acc', 'tool', cpu_per_mb=pl.col('cpu_seconds') / pl.col('genome_mb'))
    joined = (
        table
        .filter(pl.col('tool').is_in(fl.TOOLS), ~pl.col('failed'), ~pl.col('no_intron_metrics'))
        .join(cost, on=['genome_acc', 'tool'])
        .drop_nulls('intron_precision')
        )
    for tool in fl.TOOLS:
        mine = joined.filter(pl.col('tool') == tool)
        x, y = mine['cpu_per_mb'].to_numpy(), mine['intron_precision'].to_numpy()
        colour = palette['tool'][tool]
        axis.scatter(x, y, s=12, color=colour, alpha=0.35, zorder=2)
        x_low, x_median, x_high = np.percentile(x, [SPREAD[0], 50, SPREAD[1]])
        y_low, y_median, y_high = np.percentile(y, [SPREAD[0], 50, SPREAD[1]])
        axis.errorbar(x_median, y_median, xerr=[[x_median - x_low], [x_high - x_median]], yerr=[[y_median - y_low], [y_high - y_median]],
                      color=colour, lw=1.4, marker='o', ms=8, mec='white', zorder=4)
        axis.annotate(tool, (x_median, y_median), xytext=(6, -12), textcoords='offset points', fontsize=7.5, color=colour)
    axis.set_xscale('log')
    axis.set_xlim(0.03, 400)       # room for the label of the slowest tool
    axis.set_xlabel('CPU-seconds per Mb (cheaper to the left)', fontsize=8)
    axis.set_ylabel('intron precision', fontsize=8)
    axis.set_ylim(-0.04, 1.08)


def panel_busco(
    axis,
    table:          pl.DataFrame,
    palette:        dict,
    info:           pl.DataFrame,
    ) ->            None:
    """e: BUSCO completeness of each tool's predicted proteome next to the published proteome."""
    # a BUSCO of 0 is a failed run (Augustus on Bathycoccus); the contig-name failures of the marker benchmark do not affect BUSCO
    data = table.with_columns((pl.col('busco_complete') == 0).alias('failed'))
    fl.strip(axis, data, 'busco_complete', fl.TOOLS + ['published'], palette, info)
    axis.set_ylabel('BUSCO complete (%)', fontsize=8)
    axis.set_ylim(-4, 108)
    if TEST_SUBSET:
        axis.text(0.5, 0.5, 'test-subset references:\nnot representative', transform=axis.transAxes, ha='center', va='center',
                  fontsize=9, color='#999999', rotation=15, alpha=0.8)


def make_figure(
    rows:           list,
    table:          pl.DataFrame,
    runtime:        pl.DataFrame,
    palette:        dict,
    info:           pl.DataFrame,
    ) ->            plt.Figure:
    """Lay out the five panels: the tall design panel on the left, the others on the right."""
    fig = plt.figure(figsize=(17, max(7.6, ROW_HEIGHT * len(rows) + 1.6)))
    grid = GridSpec(2, 18, figure=fig, hspace=0.35, wspace=1.3, left=0.03, right=0.99, top=0.96, bottom=0.07)
    axis_design = fig.add_subplot(grid[:, 0:6])
    grid_accuracy = GridSpecFromSubplotSpec(1, 4, subplot_spec=grid[0, 7:18], wspace=0.25)
    axes_accuracy = [fig.add_subplot(grid_accuracy[0, k]) for k in range(4)]
    axes_cost = [fig.add_subplot(grid[1, 7:10]), fig.add_subplot(grid[1, 10:13])]
    axis_tradeoff = fig.add_subplot(grid[1, 13:16])
    axis_busco = fig.add_subplot(grid[1, 16:18])
    panel_design(axis_design, rows, palette)
    panel_accuracy(axes_accuracy, table, palette, info)
    panel_cost(axes_cost, runtime, palette)
    panel_tradeoff(axis_tradeoff, table, runtime, palette)
    panel_busco(axis_busco, table, palette, info)
    for axis, letter in zip([axis_design, axes_accuracy[0], axes_cost[0], axis_tradeoff, axis_busco], 'abcde'):
        axis.text(-0.08, 1.04, letter, transform=axis.transAxes, fontsize=14, fontweight='bold')
    return fig


def main() -> None:
    logger.info('Reading the benchmark tables...')
    summary     = fl.read_table(SUMMARY)
    runtime     = fl.read_table(RUNTIME)
    busco       = fl.read_table(BUSCO)
    genomes     = fl.read_table(GENOMES)
    info        = fl.genome_info(genomes, DB_TAXONOMY, DB_STATS, TAXA_DIR)
    table       = fl.metric_table(summary, busco, fl.no_intron_genomes(fl.read_table(PER_OG), NO_INTRON_GENOMES))
    rows        = genome_rows(info, summary)
    for style, palette in fl.STYLES.items():
        logger.info(f'Drawing the {style} version...')
        fl.save_figure(make_figure(rows, table, runtime, palette, info), OUTPUT_PATTERN, style)


if __name__ == '__main__':
    main()
