"""
Shared pieces of the benchmark figure scripts: tools, palettes, reading the tables, failed runs, the dot-per-genome strip, saving.
"""
# imports
# -------
import sys

import polars               as pl
import numpy                as np
import matplotlib.pyplot    as plt

from pathlib                import Path

# constants
# ---------

# the three tools of the decision; miniprot_sensitive only appears where a figure is about it
TOOLS           = ['augustus', 'metaeuk', 'miniprot']
ALL_TOOLS       = TOOLS + ['miniprot_sensitive']

# major group -> its phyla, in the order of the schematic tree (a phylum in none of them is drawn grey, without a group name)
MAJOR_GROUPS    = {
    'Opisthokonta':   ['Ascomycota', 'Basidiomycota', 'Mucoromycota', 'Chytridiomycota', 'Microsporidia'],
    'Amoebozoa':      ['Evosea', 'Discosea'],
    'Archaeplastida': ['Chlorophyta'],
    'Haptista':       ['Haptophyta'],
    'SAR':            ['Bacillariophyta', 'Oomycota', 'Apicomplexa', 'Ciliophora', 'Perkinsozoa', 'Cercozoa', 'Endomyxa', 'Foraminifera'],
    'Discoba':        ['Euglenozoa', 'Heterolobosea'],
    'Metamonada':     ['Fornicata', 'Parabasalia', 'Preaxostyla'],
    }

# the colour of a major group is the colour that one of its phyla has in the tree figures (taxa.style, one palette for every figure);
# Haptista and Metamonada have no phylum of the 12 coloured ones, so they borrow the colours of two phyla that this benchmark does not use as such
GROUP_COLOUR_OF = {
    'Opisthokonta': 'Ascomycota', 'Amoebozoa': 'Evosea', 'Archaeplastida': 'Chlorophyta', 'SAR': 'Ciliophora', 'Discoba': 'Euglenozoa',
    'Haptista': 'Bacillariophyta', 'Metamonada': 'Mortierellomycota',
    }

# one colour per tool in the colour version; the duotone version is grey plus one accent for the tool the benchmark picks
STYLES          = {
    'print':   {'tool': {'augustus': '#CC79A7', 'metaeuk': '#56B4E9', 'miniprot': '#D55E00', 'miniprot_sensitive': '#E69F00', 'published': '#333333'},
                'clade': True,  'cmap': 'viridis'},
    'duotone': {'tool': {'augustus': '#999999', 'metaeuk': '#999999', 'miniprot': '#D55E00', 'miniprot_sensitive': '#E8A27A', 'published': '#333333'},
                'clade': False, 'cmap': 'Greys'},
    }

# a genome whose published marker genes have fewer introns than this on average is treated as intronless (Trypanosoma cruzi: 0; the lowest genome with introns of the test subset: 0.4)
INTRONLESS_BELOW = 0.1

# a tool that finds none of the reference markers of a genome has failed there (contig names that do not match, a species model that does not fit):
# the dot is drawn hollow and the genome is left out of that tool's median instead of dragging it to 0
FAILED_RECALL   = 0.0

# functions
# ---------
def read_table(
    path:           str,
    ) ->            pl.DataFrame:
    """Read a tab-separated benchmark table."""
    return pl.read_csv(path, separator='\t', infer_schema_length=10000)


def genome_info(
    genomes:        pl.DataFrame,
    taxonomy_path:  str,
    stats_path:     str,
    taxa_dir:       str,
    ) ->            pl.DataFrame:
    """Benchmark genomes with their phylum, major group, group colour, contig N50 and the marker of their N50 rank (circle: highest or not ranked, triangle: lowest)."""
    sys.path.insert(0, taxa_dir)
    from taxa import style
    group_of = {phylum: group for group, phyla in MAJOR_GROUPS.items() for phylum in phyla}
    taxonomy = read_table(taxonomy_path).select(genome_acc=pl.col('acc'), phylum=pl.col('phylum'))
    stats = read_table(stats_path).select('genome_acc', 'contig_n50')
    ranked = 'n50_rank' in genomes.columns
    info = (
        genomes
        .select('genome_acc', 'name', 'refset', 'genome_mb', 'gff_url', *(['n50_rank'] if ranked else []))
        .join(taxonomy, on='genome_acc', how='left')
        .join(stats, on='genome_acc', how='left')
        )
    return info.with_columns(
        pl.col('phylum').replace_strict(group_of, default=None).alias('major'),
        (pl.col('n50_rank') if ranked else pl.lit('only')).alias('n50_rank'),
        ).with_columns(
        pl.col('major').map_elements(lambda g: style.group_colour(GROUP_COLOUR_OF.get(g)), return_dtype=pl.String).alias('colour'),
        pl.when(pl.col('n50_rank') == 'low').then(pl.lit('v')).otherwise(pl.lit('o')).alias('marker'),
        )


def no_intron_genomes(
    per_og:         pl.DataFrame,
    configured:     list,
    ) ->            list:
    """Genomes whose introns cannot be judged: the configured ones (RNA-seq cannot judge them) and every genome whose published marker genes have almost no introns."""
    intronless = (
        per_og
        .filter(pl.col('tool') == 'miniprot')
        .group_by('genome_acc')
        .agg(pl.col('ref_introns').mean().alias('introns_per_gene'))
        .filter(pl.col('introns_per_gene') < INTRONLESS_BELOW)
        )
    return sorted(set(configured) | set(intronless['genome_acc']))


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
    no_intron:      list,
    ) ->            pl.DataFrame:
    """One row per genome x tool (BUSCO's 'published' as one more tool) with every plotted metric, a `failed` flag and the intron exclusion."""
    failed = failed_pairs(summary)
    published = (
        busco
        .filter(pl.col('tool') == 'published')
        .select('genome_acc', 'refset', 'name', 'genome_mb', 'tool', busco_complete=pl.col('complete_pct'))
        )
    predicted = (
        summary
        .join(busco.select('genome_acc', 'tool', busco_complete=pl.col('complete_pct')), on=['genome_acc', 'tool'], how='left')
        )
    table = pl.concat([predicted, published], how='diagonal')
    return table.with_columns(
        pl.struct('genome_acc', 'tool').map_elements(lambda row: (row['genome_acc'], row['tool']) in failed, return_dtype=pl.Boolean).alias('failed'),
        pl.col('genome_acc').is_in(no_intron).alias('no_intron_metrics'),
        )


def strip(
    axis,
    table:          pl.DataFrame,
    column:         str,
    categories:     list,
    palette:        dict,
    info:           pl.DataFrame,
    ) ->            None:
    """One dot per genome at each category (its group colour and N50 marker), failed ones hollow, and the median of the others as a bar."""
    colour_of = dict(zip(info['genome_acc'], info['colour']))
    marker_of = dict(zip(info['genome_acc'], info['marker']))
    genomes = sorted(table['genome_acc'].unique())
    offsets = dict(zip(genomes, np.linspace(-0.27, 0.27, len(genomes))))
    for i, category in enumerate(categories):
        mine = table.filter(pl.col('tool') == category)
        for row in mine.iter_rows(named=True):
            value = row[column]
            if value is None or np.isnan(value):
                continue
            colour = colour_of[row['genome_acc']] if palette['clade'] else '#555555'
            axis.scatter(i + offsets[row['genome_acc']], value, s=22, zorder=3, marker=marker_of[row['genome_acc']],
                         facecolor='none' if row['failed'] else colour, edgecolor=colour if row['failed'] else 'white', lw=0.8 if row['failed'] else 0.4)
        valid = mine.filter(~pl.col('failed'))[column].drop_nulls().drop_nans()
        if len(valid):
            axis.plot([i - 0.38, i + 0.38], [valid.median()] * 2, color='#111111', lw=2, zorder=4)
    axis.set_xticks(range(len(categories)))
    axis.set_xticklabels(categories, rotation=35, ha='right', fontsize=7)
    axis.set_xlim(-0.6, len(categories) - 0.4)
    if palette['clade']:
        for label, category in zip(axis.get_xticklabels(), categories):
            label.set_color(palette['tool'][category])


def save_figure(
    fig,
    pattern:        str,
    style:          str,
    ) ->            None:
    """Write the figure as png and pdf to `pattern` (with {style} and {extension} to fill in)."""
    for extension in ('png', 'pdf'):
        path = Path(pattern.format(style=style, extension=extension))
        path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(path, dpi=200, bbox_inches='tight')
    plt.close(fig)
