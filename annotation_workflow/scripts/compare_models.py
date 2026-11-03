#!/usr/bin/env python3
"""Compare predicted gene models with a reference annotation, at the marker genes.

    compare_models.py REFERENCE.gff[.gz] TRUTH.tsv PREDICTED.gff[.gz] --tool NAME --out-per-og per_og.tsv --out-summary summary.tsv

TRUTH.tsv (from ``reference_truth.py``): ``og, protein, status``. A marker OG is *in the reference* when the published annotation has
a gene that encodes it (found by aligning the OG's reference proteins to the published proteome). For every such OG with a single
reference gene the reference model (its longest transcript) is compared with the predicted models on the same contig and strand:

* the predicted model sharing the most CDS bases with the reference gene is its match; the locus is **found** when the shared
  bases are >= ``--min-overlap`` (0.5) of the reference CDS;
* **introns** (the main structure measure): *intron sensitivity* = reference introns found exactly (both ends) among all reference
  introns of the found loci; *intron precision* = predicted introns that are in the reference; and whether the number of introns
  agrees. Introns decide which SingleM windows can be recovered from reads (see the intron survey);
* **internal exons**: the exons with an intron on both sides, which a homology-based tool places by splice signals. Terminal exons
  are not compared because they end where an alignment ends rather than at the gene's start/stop, so exact-boundary agreement
  there says little (they are still counted in ``exon_*`` columns);
* **CDS overlap**: shared CDS bases / reference CDS bases;
* **identical**: every exon equal.

Everything is judged against the published annotation, which has errors of its own: a difference is "disagrees with the reference",
not necessarily "wrong". The point is to compare annotators with each other on the same yardstick.
"""
import argparse
import csv
import sys
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gff_models import index_by_contig, longest_per_gene, read_models  # noqa: E402

PER_OG_COLUMNS = ["tool", "og", "protein", "reference_model", "contig", "strand", "ref_exons", "ref_cds", "found", "pred_model",
                  "shared_fraction", "pred_exons", "exons_exact", "exon_sensitivity", "exon_precision", "ref_internal_exons",
                  "pred_internal_exons", "internal_exons_exact", "ref_introns", "ref_introns_recovered", "pred_introns",
                  "pred_introns_correct", "same_intron_count", "identical", "cds_ratio"]


def shared_bases(a, b):
    """Number of bases shared by the CDS exons of two models (exons are sorted and non-overlapping within a model)."""
    total, i, j = 0, 0, 0
    ea, eb = sorted(a.exons), sorted(b.exons)
    while i < len(ea) and j < len(eb):
        lo, hi = max(ea[i][0], eb[j][0]), min(ea[i][1], eb[j][1])
        if hi >= lo:
            total += hi - lo + 1
        if ea[i][1] < eb[j][1]:
            i += 1
        else:
            j += 1
    return total


def best_match(ref, candidates):
    """The candidate (same strand) sharing the most CDS bases with ``ref``; ``(model, shared)`` or ``(None, 0)``."""
    best, best_shared = None, 0
    for cand in candidates:
        if cand.strand != ref.strand or cand.start > ref.end or cand.end < ref.start:
            continue
        shared = shared_bases(ref, cand)
        if shared > best_shared or (shared == best_shared and shared > 0 and cand.id < best.id):
            best, best_shared = cand, shared
    return best, best_shared


def compare_pair(ref, pred):
    """Structure comparison of a reference model and its predicted match (see module doc)."""
    rex, pex = set(ref.exons), set(pred.exons)
    rint, pint = set(ref.introns()), set(pred.introns())
    rinner, pinner = set(sorted(ref.exons)[1:-1]), set(sorted(pred.exons)[1:-1])
    return {"exons_exact": len(rex & pex), "exon_sensitivity": len(rex & pex) / len(rex), "exon_precision": len(rex & pex) / len(pex),
            "ref_internal_exons": len(rinner), "pred_internal_exons": len(pinner), "internal_exons_exact": len(rinner & pinner),
            "ref_introns": len(rint), "ref_introns_recovered": len(rint & pint), "pred_introns": len(pint),
            "pred_introns_correct": len(rint & pint), "same_intron_count": int(len(rint) == len(pint)),
            "identical": int(rex == pex), "cds_ratio": pred.cds_length / ref.cds_length}


def read_truth(path):
    """``[(og, protein)]`` of the OGs with a single reference gene."""
    with open(path, newline="", encoding="utf-8") as handle:
        return [(r["og"], r["protein"]) for r in csv.DictReader(handle, delimiter="\t") if r.get("status", "single") == "single"]


def evaluate(truth, reference_models, predicted_models, tool, min_overlap=0.5):
    """Per-OG rows for every truth OG whose reference model is known."""
    by_protein = {}
    for model in reference_models.values():
        for protein in model.proteins:
            by_protein[protein] = model
    by_gene = longest_per_gene(reference_models)
    index = index_by_contig(predicted_models.values())
    rows = []
    for og, protein in truth:
        ref = by_protein.get(protein)
        if ref is None:
            continue
        ref = by_gene.get(ref.gene, ref)               # compare the gene's longest transcript
        match, shared = best_match(ref, index.get(ref.contig, []))
        found = match is not None and shared / ref.cds_length >= min_overlap
        row = {"tool": tool, "og": og, "protein": protein, "reference_model": ref.id, "contig": ref.contig, "strand": ref.strand,
               "ref_exons": len(ref.exons), "ref_cds": ref.cds_length, "found": int(found),
               "pred_model": match.id if found else "", "shared_fraction": round(shared / ref.cds_length, 4) if match else 0.0}
        if found:
            row["pred_exons"] = len(match.exons)
            row.update({k: (round(v, 4) if isinstance(v, float) else v) for k, v in compare_pair(ref, match).items()})
        rows.append(row)
    return rows


def summarise(rows, tool, predicted_models=None):
    """One summary row for a tool from its per-OG rows (shares are over the loci that were found unless stated)."""
    n = len(rows)
    found = [r for r in rows if r["found"]]

    def share(num, den):
        return round(num / den, 4) if den else None

    ref_i, pred_i = sum(r["ref_introns"] for r in found), sum(r["pred_introns"] for r in found)
    ref_in, pred_in = sum(r["ref_internal_exons"] for r in found), sum(r["pred_internal_exons"] for r in found)
    out = {"tool": tool, "reference_markers": n, "found": len(found), "recall": share(len(found), n) or 0.0,
           "mean_cds_overlap": round(sum(r["shared_fraction"] for r in rows) / n, 4) if n else 0.0,
           "intron_sensitivity": share(sum(r["ref_introns_recovered"] for r in found), ref_i),
           "intron_precision": share(sum(r["pred_introns_correct"] for r in found), pred_i),
           "internal_exon_sensitivity": share(sum(r["internal_exons_exact"] for r in found), ref_in),
           "internal_exon_precision": share(sum(r["internal_exons_exact"] for r in found), pred_in),
           "same_intron_count": share(sum(r["same_intron_count"] for r in found), len(found)),
           "identical_structure": share(sum(r["identical"] for r in found), len(found)),
           "mean_exon_sensitivity": share(sum(r["exon_sensitivity"] for r in found), len(found)),
           "median_cds_ratio": round(median(r["cds_ratio"] for r in found), 4) if found else None,
           "predicted_models": len(predicted_models) if predicted_models is not None else None}
    return out


def write_tsv(rows, path, columns):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore", restval="")
        writer.writeheader()
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("reference"); parser.add_argument("truth"); parser.add_argument("predicted")
    parser.add_argument("--tool", required=True)
    parser.add_argument("--min-overlap", type=float, default=0.5)
    parser.add_argument("--out-per-og", required=True); parser.add_argument("--out-summary", required=True)
    args = parser.parse_args(argv)
    reference = read_models(args.reference)
    predicted = read_models(args.predicted)
    rows = evaluate(read_truth(args.truth), reference, predicted, args.tool, args.min_overlap)
    write_tsv(rows, args.out_per_og, PER_OG_COLUMNS)
    summary = summarise(rows, args.tool, predicted)
    write_tsv([summary], args.out_summary, list(summary))
    print(f"{args.tool}: {summary['found']}/{summary['reference_markers']} reference markers found "
          f"(intron sensitivity {summary['intron_sensitivity']}, precision {summary['intron_precision']})")


if __name__ == "__main__":
    main()
