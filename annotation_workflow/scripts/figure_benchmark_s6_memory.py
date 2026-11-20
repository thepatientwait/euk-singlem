"""
Supplementary figure S6 of the annotator benchmark: peak memory of each tool against genome size. Memory does not limit any tool.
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
logger = logging.getLogger('figure_benchmark_s6_memory')

# snakefile parameters
# --------------------
RUNTIME             = snakemake.input['runtime']
SCRIPTS_DIR         = snakemake.params['scripts_dir']
OUTPUT_PATTERN      = snakemake.params['output_pattern']

sys.path.insert(0, SCRIPTS_DIR)
import figure_benchmark_lib     as fl

# functions
# ---------
def make_figure(
    runtime:        pl.DataFrame,
    palette:        dict,
    ) ->            plt.Figure:
    """Peak resident memory (GB) against genome size, one colour per tool."""
    fig, axis = plt.subplots(figsize=(5.2, 3.8))
    for tool in fl.ALL_TOOLS:
        mine = runtime.filter(pl.col('tool') == tool)
        axis.scatter(mine['genome_mb'], mine['max_rss_mb'] / 1024, s=22, color=palette['tool'][tool], label=tool, zorder=3)
    peak = runtime['max_rss_mb'].max() / 1024
    axis.axhline(peak, color='#999999', lw=0.8, ls=':')
    axis.text(0.02, peak, f'highest peak {peak:.1f} GB', transform=axis.get_yaxis_transform(), va='bottom', fontsize=7, color='#555555')
    axis.set_xlabel('genome size (Mb)', fontsize=8)
    axis.set_ylabel('peak memory (GB)', fontsize=8)
    axis.set_ylim(0, peak * 1.25)
    axis.legend(fontsize=7, frameon=False, loc='lower right')
    return fig


def main() -> None:
    logger.info('Reading the benchmark tables...')
    runtime     = fl.read_table(RUNTIME)
    for style, palette in fl.STYLES.items():
        logger.info(f'Drawing the {style} version...')
        fl.save_figure(make_figure(runtime, palette), OUTPUT_PATTERN, style)


if __name__ == '__main__':
    main()
