#!/usr/bin/env python3
"""Score a tool's gene models against the RNA-seq junction truth only (genomes with no published annotation).

    score_rna_only.py PREDICTED.gff[.gz] TRUTH_JUNCTIONS.tsv --tool NAME --out-summary summary.tsv --out-per-og per_og.tsv [--out-per-model per_model.tsv]

The benchmark genomes of panel A that have no published annotation (``source`` = ``panel_rna`` in ``genomes.tsv``) have no marker truth, so ``compare_models.py``
cannot run. This writes the same output files with the genome-wide metrics only (``gw_*`` of ``rnaseq_truth.genome_wide_junction_metrics``: intron precision,
junction recall inside predicted genes, by junction depth) and ``reference_markers`` = 0; the per-marker tables are empty (header only). The notebook uses rows with
``reference_markers`` >= ``MIN_REFERENCE`` for the marker sections and every row with ``gw_*`` values for the RNA-seq section.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_models import PER_MODEL_COLUMNS, PER_OG_COLUMNS, write_tsv  # noqa: E402
from gff_models import read_models  # noqa: E402
from rnaseq_truth import JunctionIndex, genome_wide_junction_metrics, read_tsv  # noqa: E402


def score(predicted_models, junction_rows, tool):
    summary = {"tool": tool, "reference_markers": 0, "found": 0, "recall": 0.0, "predicted_models": len(predicted_models)}
    summary.update(genome_wide_junction_metrics(predicted_models, JunctionIndex(junction_rows), "gw"))
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("predicted"); parser.add_argument("junctions")
    parser.add_argument("--tool", required=True)
    parser.add_argument("--out-summary", required=True); parser.add_argument("--out-per-og", required=True); parser.add_argument("--out-per-model", default=None)
    args = parser.parse_args(argv)
    summary = score(read_models(args.predicted), read_tsv(args.junctions), args.tool)
    write_tsv([summary], args.out_summary, list(summary))
    write_tsv([], args.out_per_og, PER_OG_COLUMNS)
    if args.out_per_model:
        write_tsv([], args.out_per_model, PER_MODEL_COLUMNS)
    print(f"{args.tool}: no published annotation; RNA-seq genome-wide: intron precision {summary['gw_intron_precision']}, recall in loci {summary['gw_junction_recall_in_loci']} "
          f"({summary['gw_pred_introns']} predicted introns)")


if __name__ == "__main__":
    main()
