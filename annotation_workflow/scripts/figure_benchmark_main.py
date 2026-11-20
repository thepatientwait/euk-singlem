"""
Main figure of the annotator benchmark: design (a), accuracy (b), cost (c), accuracy against cost (d) and BUSCO on the predicted proteomes (e).

Reads the tables of one benchmark run (summary, runtime, busco_proteins, genomes) and writes the figure twice, a colour version ('print') and a
two-colour version ('duotone'), each as png and pdf. The run is only a path, so the same script plots the test subset, panel A or the full references.
"""
# imports
# -------
import logging
import sys

import polars               as pl
import numpy                as np
import matplotlib           as mpl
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
DB_STATS            = snakemake.params['db_stats']
DB_TAXONOMY         = snakemake.params['db_taxonomy']
SKIP_PHYLA          = snakemake.params['skip_phyla']
NO_INTRON_GENOMES   = snakemake.params['no_intron_genomes']
SCRIPTS_DIR         = snakemake.params['scripts_dir']
TAXA_DIR            = snakemake.params['taxa_dir']
TEST_SUBSET         = snakemake.params['test_subset']
OUTPUT_PATTERN      = snakemake.params['output_pattern']

sys.path.insert(0, SCRIPTS_DIR)
sys.path.insert(0, TAXA_DIR)
import benchmark_cost       as bc
from taxa                   import style

# constants
# ---------

# the three tools of the decision; miniprot_sensitive is only in supplementary figure S3
TOOLS           = ['augustus', 'metaeuk', 'miniprot']

# schematic eukaryote tree over the refsets (not a measured tree): the order of the rows in panel a
TREE            = ((((('ascomycota', 'basidiomycota'), 'fungi'), 'amoebozoa'), ('chlorophyta', 'rhodophyta')),
                   (('stramenopiles', 'alveolata'), ('euglenozoa', 'other')))

# major groups named next to the tree (Amoebozoa and Opisthokonta together are Amorphea); a refset in none of them is simply not labelled
MAJOR_GROUPS    = {
    'Opisthokonta':   ('ascomycota', 'basidiomycota', 'fungi'),
    'Amoebozoa':      ('amoebozoa',),
    'Archaeplastida': ('chlorophyta', 'rhodophyta'),
    'SAR':            ('stramenopiles', 'alveolata'),
    'Discoba':        ('euglenozoa', 'other'),
    }

# refset -> phylum colour of the tree figures (taxa.style), so a clade has one colour in every figure;
# 'fungi' (the non-Dikarya fungi) borrows Mucoromycota's, and groups without a phylum colour are grey
REFSET_GROUP    = {
    'ascomycota':    'Ascomycota',
    'basidiomycota': 'Basidiomycota',
    'fungi':         'Mucoromycota',
    'chlorophyta':   'Chlorophyta',
    'stramenopiles': 'Oomycota',
    'alveolata':     'Ciliophora',
    'euglenozoa':    'Euglenozoa',
    'amoebozoa':     'Evosea',
    }

# one colour per tool in the colour version; the duotone version is grey plus one accent for the tool the benchmark picks
STYLES          = {
    'print':   {'tool': {'augustus': '#CC79A7', 'metaeuk': '#56B4E9', 'miniprot': '#D55E00', 'published': '#333333'}, 'clade': True},
    'duotone': {'tool': {'augustus': '#999999', 'metaeuk': '#999999', 'miniprot': '#D55E00', 'published': '#333333'}, 'clade': False},
    }

# a tool that finds none of the reference markers of a genome has failed there (contig names that do not match, a species model that does not fit):
# the dot is drawn hollow and the genome is left out of that tool's median instead of dragging it to 0
FAILED_RECALL   = 0.0

# genome-to-genome spread of a point in panel d: the interquartile range
SPREAD          = (25, 75)

# functions
# ---------
def read_table(
    path:           str,
    ) ->            pl.DataFrame:
    """Read a tab-separated benchmark table."""
    return pl.read_csv(path, separator='\t', infer_schema_length=10000)


def clade_colour(
    refset:         str,
    ) ->            str:
    """Colour of a refset in the tree figures."""
    return style.group_colour(REFSET_GROUP.get(refset))


def failed_pairs(
    summary:        pl.DataFrame,
    ) ->            set:
    """(genome, tool) pairs where the tool found none of the reference markers."""
    failed = (
        summary
        .filter(pl.col('recall') <= FAILED_RECALL)
        )
    return set(zip(failed['genome_acc'], failed['tool']))


def metric_table(
    summary:        pl.DataFrame,
    busco:          pl.DataFrame,
    failed:         set,
    ) ->            pl.DataFrame:
    """One row per genome x tool (BUSCO's 'published' as a fourth tool) with every plotted metric and a `failed` flag."""
    published = (
        busco
        .filter(pl.col('tool') == 'published')
        .select('genome_acc', 'refset', 'tool', busco_complete=pl.col('complete_pct'))
        )
    predicted = (
        summary
        .join(busco.select('genome_acc', 'tool', busco_complete=pl.col('complete_pct')), on=['genome_acc', 'tool'], how='left')
        )
    table = pl.concat([predicted, published], how='diagonal')
    return table.with_columns(
        pl.struct('genome_acc', 'tool').map_elements(lambda row: (row['genome_acc'], row['tool']) in failed, return_dtype=pl.Boolean).alias('failed'),
        pl.col('genome_acc').is_in(NO_INTRON_GENOMES).alias('no_intron_metrics'),
        )


def genome_rows(
    genomes:        pl.DataFrame,
    summary:        pl.DataFrame,
    ) ->            list:
    """Benchmark genomes in tree order with the truth sources that exist for them."""
    order = [refset for refset in str(TREE).replace('(', '').replace(')', '').replace("'", '').replace(' ', '').split(',') if refset]
    has_rna = set(summary.filter(pl.col('gw_pred_introns').is_not_null())['genome_acc'])
    rows = []
    for row in genomes.iter_rows(named=True):
        rows.append({
            'acc':       row['genome_acc'],
            'refset':    row['refset'],
            'name':      row['name'],
            'mb':        row['genome_mb'],
            'published': True,
            'rna':       row['genome_acc'] in has_rna,
            })
    return sorted(rows, key=lambda row: (order.index(row['refset']) if row['refset'] in order else len(order), row['name']))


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


LEAF_X      = 0.30      # panel a, axes coordinates: where the tree's tips end
TREE_STEP   = 0.045     # panel a: horizontal distance between a node and its children
DOT_X       = 0.33      # panel a: clade dot of each genome


def draw_major_groups(
    axis,
    rows:           list,
    ) ->            None:
    """Name the major groups: a bracket left of the tree spanning the rows of each group."""
    for group, refsets in MAJOR_GROUPS.items():
        members = [i for i, row in enumerate(rows) if row['refset'] in refsets]
        if not members:
            continue
        axis.plot([-0.01, -0.01], [min(members) - 0.35, max(members) + 0.35], color='#333333', lw=1.5)
        axis.text(-0.03, float(np.mean(members)), group, ha='right', va='center', fontsize=7.5, fontweight='bold', color='#333333')


def panel_design(
    axis,
    rows:           list,
    palette:        dict,
    ) ->            None:
    """a: the genomes on a schematic tree with their size and truth sources, and the tools."""
    axis.set_xlim(-0.2, 1.08)
    axis.set_ylim(len(rows) + 2.6, -1.4)
    axis.axis('off')
    leaf_y = {}
    for refset in {row['refset'] for row in rows}:
        ys = [i for i, row in enumerate(rows) if row['refset'] == refset]
        leaf_y[refset] = float(np.mean(ys))
        axis.plot([LEAF_X, LEAF_X], [min(ys), max(ys)], color='#555555', lw=1)
    draw_tree(axis, TREE, leaf_y)
    draw_major_groups(axis, rows)
    max_mb = max(row['mb'] for row in rows)
    for i, row in enumerate(rows):
        colour = clade_colour(row['refset']) if palette['clade'] else '#555555'
        axis.plot([LEAF_X, DOT_X], [i, i], color='#555555', lw=1)
        axis.scatter([DOT_X], [i], s=45, color=colour, zorder=3)
        axis.text(DOT_X + 0.03, i, ' '.join(row['name'].split('#')[0].split()[:2]), va='center', fontsize=7.5, style='italic')
        axis.barh(i, 0.12 * row['mb'] / max_mb, left=0.72, height=0.55, color='#BBBBBB')
        axis.text(0.72 + 0.12 * row['mb'] / max_mb + 0.01, i, f"{row['mb']:.0f}", va='center', fontsize=6.5)
        for x, has in ((0.91, row['published']), (1.03, row['rna'])):
            axis.scatter([x], [i], s=22, facecolor='#222222' if has else 'none', edgecolor='#222222', lw=0.8)
    for x, label in ((0.78, 'size (Mb)'), (0.91, 'published'), (1.03, 'RNA-seq')):
        axis.text(x, -0.8, label, ha='center', va='bottom', fontsize=6.5)
    axis.text(0.04, -0.8, 'schematic tree', fontsize=6.5, color='#777777', va='bottom')
    for k, tool in enumerate(TOOLS):
        axis.scatter([0.02 + 0.33 * k], [len(rows) + 1.2], s=45, marker='s', color=palette['tool'][tool])
        axis.text(0.05 + 0.33 * k, len(rows) + 1.2, tool, va='center', fontsize=7.5)


def strip(
    axis,
    table:          pl.DataFrame,
    column:         str,
    categories:     list,
    palette:        dict,
    ) ->            None:
    """One dot per genome at each category (coloured by clade), failed ones hollow, and the median of the others as a bar."""
    genomes = sorted(table['genome_acc'].unique())
    offsets = dict(zip(genomes, np.linspace(-0.27, 0.27, len(genomes))))
    for i, category in enumerate(categories):
        mine = table.filter(pl.col('tool') == category)
        for row in mine.iter_rows(named=True):
            value = row[column]
            if value is None or np.isnan(value):
                continue
            colour = clade_colour(row['refset']) if palette['clade'] else '#555555'
            axis.scatter(i + offsets[row['genome_acc']], value, s=22, zorder=3,
                         facecolor='none' if row['failed'] else colour, edgecolor=colour if row['failed'] else 'white', lw=0.8 if row['failed'] else 0.4)
        valid = mine.filter(~pl.col('failed'))[column].drop_nulls().drop_nans()
        if len(valid):
            axis.plot([i - 0.38, i + 0.38], [valid.median()] * 2, color='#111111', lw=2, zorder=4)
    axis.set_xticks(range(len(categories)))
    axis.set_xticklabels(categories, rotation=35, ha='right', fontsize=7)
    axis.set_xlim(-0.6, len(categories) - 0.4)


def panel_accuracy(
    axes:           list,
    table:          pl.DataFrame,
    palette:        dict,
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
        strip(axis, data.filter(pl.col('tool').is_in(TOOLS)), column, TOOLS, palette)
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
    """c: CPU-seconds against genome size, log-log, one fitted line per tool (dashed beyond the measured sizes)."""
    for tool in TOOLS:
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
    """Inset of c: projected CPU-hours of tier A and of the whole database without animals and land plants."""
    db = bc.db_genomes(bc.read_tsv(DB_STATS), bc.read_tsv(DB_TAXONOMY), SKIP_PHYLA)
    sets = {'tier A': [mb for _, mb, tier, _ in db if tier == 'A'], 'whole DB': [mb for _, mb, _, microbial in db if microbial]}
    width = 0.8 / len(TOOLS)
    for k, tool in enumerate(TOOLS):
        hours = [sum(bc.predicted(models[tool], mb) for mb in sizes) / 3600 for sizes in sets.values()]
        axis.bar(np.arange(len(sets)) + k * width, hours, width, color=palette['tool'][tool])
    axis.set_yscale('log')
    axis.set_xticks(np.arange(len(sets)) + width)
    axis.set_xticklabels([f'{name}\n{len(sizes):,} genomes' for name, sizes in sets.items()], fontsize=6)
    axis.set_ylabel('projected CPU-h', fontsize=6.5)
    axis.tick_params(labelsize=6)


def panel_cost(
    axis,
    runtime:        pl.DataFrame,
    palette:        dict,
    ) ->            None:
    """c: cost against genome size with the projection to the database as an inset."""
    models = bc.cost_models(runtime.to_dicts())
    draw_cost(axis, runtime, models, palette)
    if Path(DB_STATS).is_file() and Path(DB_TAXONOMY).is_file():
        draw_projection(axis.inset_axes([0.60, 0.07, 0.38, 0.36]), models, palette)
    else:
        logger.info('No database tables next to this run: panel c has no projection inset')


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
        .filter(pl.col('tool').is_in(TOOLS), ~pl.col('failed'), ~pl.col('no_intron_metrics'))
        .join(cost, on=['genome_acc', 'tool'])
        .drop_nulls('intron_precision')
        )
    for tool in TOOLS:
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
    axis.set_xlabel('CPU-seconds per Mb (cheaper to the left)', fontsize=8)
    axis.set_ylabel('intron precision', fontsize=8)
    axis.set_xlim(0.03, 400)       # room for the label of the slowest tool
    axis.set_ylim(-0.04, 1.08)


def panel_busco(
    axis,
    table:          pl.DataFrame,
    palette:        dict,
    ) ->            None:
    """e: BUSCO completeness of each tool's predicted proteome next to the published proteome."""
    # a BUSCO of 0 is a failed run (Augustus on Bathycoccus); the contig-name failures of the marker benchmark do not affect BUSCO
    data = table.with_columns((pl.col('busco_complete') == 0).alias('failed'))
    strip(axis, data, 'busco_complete', TOOLS + ['published'], palette)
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
    ) ->            plt.Figure:
    """Lay out the five panels."""
    fig = plt.figure(figsize=(13, 7.6))
    grid = GridSpec(2, 12, figure=fig, hspace=0.50, wspace=1.2, left=0.04, right=0.99, top=0.95, bottom=0.10)
    axis_design = fig.add_subplot(grid[0, 0:5])
    grid_accuracy = GridSpecFromSubplotSpec(1, 4, subplot_spec=grid[0, 5:12], wspace=0.25)
    axes_accuracy = [fig.add_subplot(grid_accuracy[0, k]) for k in range(4)]
    axis_cost = fig.add_subplot(grid[1, 0:5])
    axis_tradeoff = fig.add_subplot(grid[1, 5:9])
    axis_busco = fig.add_subplot(grid[1, 9:12])
    panel_design(axis_design, rows, palette)
    panel_accuracy(axes_accuracy, table, palette)
    panel_cost(axis_cost, runtime, palette)
    panel_tradeoff(axis_tradeoff, table, runtime, palette)
    panel_busco(axis_busco, table, palette)
    for axis, letter in zip([axis_design, axes_accuracy[0], axis_cost, axis_tradeoff, axis_busco], 'abcde'):
        axis.text(-0.08, 1.08, letter, transform=axis.transAxes, fontsize=14, fontweight='bold')
    return fig


def main() -> None:
    logger.info('Reading the benchmark tables...')
    summary     = read_table(SUMMARY)
    runtime     = read_table(RUNTIME)
    busco       = read_table(BUSCO)
    genomes     = read_table(GENOMES)
    failed      = failed_pairs(summary)
    table       = metric_table(summary, busco, failed)
    rows        = genome_rows(genomes, summary)
    for name, palette in STYLES.items():
        logger.info(f'Drawing the {name} version...')
        fig = make_figure(rows, table, runtime, palette)
        for extension in ('png', 'pdf'):
            path = Path(OUTPUT_PATTERN.format(style=name, extension=extension))
            path.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(path, dpi=200, bbox_inches='tight')
        plt.close(fig)


if __name__ == '__main__':
    main()
