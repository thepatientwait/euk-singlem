#!/usr/bin/env python3
"""Compare predicted gene models with a reference annotation, at the marker genes.

    compare_models.py REFERENCE.gff[.gz] TRUTH.tsv PREDICTED.gff[.gz] --tool NAME --out-per-og per_og.tsv --out-summary summary.tsv
                      [--truth-tier strong|any] [--out-per-model per_model.tsv] [--junctions truth_junctions.tsv]

TRUTH.tsv (from ``reference_truth.py``): ``og, protein, status, tier``. A marker OG is *in the reference* when the published annotation
has a gene that encodes it (found by aligning the OG's reference proteins to the published proteome). With ``--truth-tier strong``
(default) only OGs whose evidence tier is ``strong`` (full-length reciprocal best hit, see ``reference_truth.py``) count; ``any`` keeps
every single-gene OG (the old, more lenient yardstick). For every such OG with a single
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

**RNA-seq intron truth** (``--junctions``, from ``rnaseq_truth.py truth``: splice junctions of runs that no tool saw): independent of the published
annotation and of every gene predictor. For the predicted model of every found locus: ``pred_introns_rna`` = its introns that are truth junctions, and
``rna_junctions_missed`` = truth junctions inside the gene (same strand) that the model lacks. A locus is *expressed* when the truth has any junction inside it
(an unexpressed gene has no junction evidence either way). Summary, over the expressed found loci: ``rna_intron_precision`` (predicted introns with RNA support /
predicted introns) and ``rna_junction_sensitivity`` (supported introns / (supported + missed junctions)). The same two numbers for the published models
(``ref_rna_*``) tell how much of the disagreement is the yardstick's: if the published annotation scores 0.9 and a tool 0.6, the tool is wrong, not the reference.

Genome-wide (``gw_*``; ``ref_gw_*`` for the published annotation, ``genome_wide_junction_metrics`` in ``rnaseq_truth.py``): the same question over ALL predicted gene models
of the tool, not only the marker loci. ``gw_intron_precision`` (unique predicted introns that are truth junctions), ``gw_junction_recall`` (truth junctions that are a predicted
intron: genome-wide sensitivity, small by design for a tool that only places marker genes), ``gw_junction_recall_in_loci`` (the same over the truth junctions that lie inside
a predicted gene: the fair sensitivity of any tool) and its split by junction depth (``_3_9``, ``_10_99``, ``_100plus`` reads).

Gene-level precision (``gene_precision``; recall alone rewards a tool that annotates everything): every predicted model that a
homology-based tool placed for a marker OG (miniprot, MetaEuk: ``Model.label``) is looked up in the published annotation. It sits at a
published gene when its CDS shares >= ``--min-overlap`` of the shorter CDS with that gene on the same strand. For labelled models:

* ``correct``  the OG is in the truth and the model sits at the OG's truth gene;
* ``wrong_gene``  the OG is in the truth but the model sits at another published gene (a paralog, or a different marker);
* ``no_reference_gene``  the model sits at no published gene (a false positive, or a gene the published annotation lacks);
* ``unjudged``  the OG is not in the truth (missing, multi, weak) and the model sits at a published gene.

``gene_precision`` = correct / (all models of OGs in the truth: correct + wrong_gene + no_reference_gene): an OG in the truth has its
gene at a known place, so a second copy elsewhere is an error. ``pred_no_reference_gene`` counts the loci with no published gene for ANY
OG (for OGs outside the truth they are not in ``gene_precision``); ``locus_precision`` = share of labelled models that sit at any
published gene. A tool without labels
(Augustus) has no marker identity: its ``locus_precision`` is over ALL predicted genes (genome-wide) and ``gene_precision`` is empty.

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
from rnaseq_truth import JunctionIndex, genome_wide_junction_metrics, model_junction_support, read_tsv as read_junction_table  # noqa: E402

PER_MODEL_COLUMNS = ["tool", "model", "og", "contig", "strand", "cds", "ref_gene", "ref_model", "shared_fraction", "og_in_truth", "class"]
PER_OG_COLUMNS = ["tool", "og", "protein", "reference_model", "contig", "strand", "ref_exons", "ref_cds", "found", "pred_model",
                  "shared_fraction", "pred_exons", "exons_exact", "exon_sensitivity", "exon_precision", "ref_internal_exons",
                  "pred_internal_exons", "internal_exons_exact", "ref_introns", "ref_introns_recovered", "pred_introns",
                  "pred_introns_correct", "same_intron_count", "identical", "cds_ratio", "expressed", "pred_introns_rna", "rna_junctions_missed",
                  "ref_introns_rna", "ref_rna_junctions_missed"]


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


def read_truth(path, tier="any"):
    """``[(og, protein)]`` of the OGs with a single reference gene (``tier="strong"``: only those with strong evidence)."""
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = [r for r in reader if r.get("status", "single") == "single"]
        if tier == "strong":
            if "tier" not in (reader.fieldnames or []):
                raise ValueError(f"{path} has no 'tier' column: rerun reference_truth.py, or use --truth-tier any")
            rows = [r for r in rows if r["tier"] == "strong"]
        elif tier != "any":
            raise ValueError(f"unknown truth tier {tier!r} (strong or any)")
        return [(r["og"], r["protein"]) for r in rows]


def evaluate(truth, reference_models, predicted_models, tool, min_overlap=0.5, junctions=None):
    """Per-OG rows for every truth OG whose reference model is known (``junctions``: a ``JunctionIndex`` of RNA-seq truth junctions)."""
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
        if junctions is not None:
            ref_n, ref_ok, ref_missed = model_junction_support(ref, junctions)
            row.update({"expressed": int(bool(junctions.inside(ref.contig, ref.start, ref.end, ref.strand))), "ref_introns_rna": ref_ok,
                        "ref_rna_junctions_missed": ref_missed})
            if found:
                pred_n, pred_ok, pred_missed = model_junction_support(match, junctions)
                row.update({"pred_introns_rna": pred_ok, "rna_junctions_missed": pred_missed})
        rows.append(row)
    return rows


def classify_models(truth, reference_models, predicted_models, tool, min_overlap=0.5):
    """Where does each predicted gene sit in the published annotation? ``(per-model rows, precision summary)`` (module doc).

    ``truth``: ``[(og, protein)]`` as from ``read_truth``. Predicted transcripts are reduced to one model per gene.
    """
    by_protein = {}
    for model in reference_models.values():
        for protein in model.proteins:
            by_protein[protein] = model
    ref_genes = longest_per_gene(reference_models)
    truth_gene = {og: by_protein[protein].gene for og, protein in truth if protein in by_protein}
    index = index_by_contig(ref_genes.values())
    rows = []
    for model in sorted(longest_per_gene(predicted_models).values(), key=lambda m: (m.contig, m.start, m.id)):
        match, shared = best_match(model, index.get(model.contig, []))
        at_gene = match is not None and shared / min(model.cds_length, match.cds_length) >= min_overlap
        og = model.og
        if not at_gene:
            kind = "no_reference_gene"
        elif not og:
            kind = "at_gene"
        elif og in truth_gene:
            kind = "correct" if truth_gene[og] == match.gene else "wrong_gene"
        else:
            kind = "unjudged"
        rows.append({"tool": tool, "model": model.id, "og": og, "contig": model.contig, "strand": model.strand, "cds": model.cds_length,
                     "ref_gene": match.gene if at_gene else "", "ref_model": match.id if at_gene else "",
                     "shared_fraction": round(shared / min(model.cds_length, match.cds_length), 4) if match else 0.0,
                     "og_in_truth": int(og in truth_gene) if og else "", "class": kind})
    labelled = [r for r in rows if r["og"]]
    count = {k: sum(r["class"] == k for r in labelled) for k in ("correct", "wrong_gene", "no_reference_gene", "unjudged")}
    judged = sum(r["og_in_truth"] == 1 for r in labelled)          # an OG in the truth is placed at a known gene, so any other locus is an error
    pool = labelled or rows
    precision = {"labelled_models": len(labelled), "gene_judged": judged, "gene_correct": count["correct"],
                 "gene_precision": round(count["correct"] / judged, 4) if judged else None,
                 "pred_wrong_gene": count["wrong_gene"], "pred_no_reference_gene": count["no_reference_gene"],
                 "pred_unjudged": count["unjudged"],
                 "locus_precision": round(sum(r["class"] != "no_reference_gene" for r in pool) / len(pool), 4) if pool else None}
    return rows, precision


def summarise(rows, tool, predicted_models=None, precision=None, truth_ogs=None):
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
    expressed = [r for r in found if r.get("expressed") == 1]
    if any("expressed" in r for r in rows):
        sup, miss = sum(r["pred_introns_rna"] for r in expressed), sum(r["rna_junctions_missed"] for r in expressed)
        ref_sup, ref_miss = sum(r["ref_introns_rna"] for r in expressed), sum(r["ref_rna_junctions_missed"] for r in expressed)
        out.update({"rna_expressed_loci": len(expressed), "rna_intron_precision": share(sup, sum(r["pred_introns"] for r in expressed)),
                    "rna_junction_sensitivity": share(sup, sup + miss),
                    "ref_rna_intron_precision": share(ref_sup, sum(r["ref_introns"] for r in expressed)),
                    "ref_rna_junction_sensitivity": share(ref_sup, ref_sup + ref_miss)})
    if truth_ogs is not None:
        out.update(truth_ogs)
    if precision is not None:
        out.update(precision)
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
    parser.add_argument("--truth-tier", choices=["strong", "any"], default="strong")
    parser.add_argument("--out-per-og", required=True); parser.add_argument("--out-summary", required=True)
    parser.add_argument("--out-per-model", default=None, help="where every predicted gene sits in the published annotation")
    parser.add_argument("--contig-check", default=None, help="reference/<acc>.contigs.tsv (benchmark_genomes.py contigs): adds reference_contig_share to the summary")
    parser.add_argument("--junctions", default=None, help="RNA-seq truth junctions (rnaseq_truth.py truth): adds the rna_* columns")
    args = parser.parse_args(argv)
    reference = read_models(args.reference)
    predicted = read_models(args.predicted)
    truth = read_truth(args.truth, args.truth_tier)
    index = JunctionIndex(read_junction_table(args.junctions)) if args.junctions else None
    rows = evaluate(truth, reference, predicted, args.tool, args.min_overlap, index)
    write_tsv(rows, args.out_per_og, PER_OG_COLUMNS)
    model_rows, precision = classify_models(truth, reference, predicted, args.tool, args.min_overlap)
    if args.out_per_model:
        write_tsv(model_rows, args.out_per_model, PER_MODEL_COLUMNS)
    truth_ogs = {"truth_tier": args.truth_tier, "truth_ogs_single": len(read_truth(args.truth, "any")), "truth_ogs_used": len(truth)}
    summary = summarise(rows, args.tool, predicted, precision, truth_ogs)
    if args.contig_check:
        summary["reference_contig_share"] = float(read_junction_table(args.contig_check)[0]["share"])
    if index is not None:
        summary.update(genome_wide_junction_metrics(predicted, index, "gw"))
        summary.update(genome_wide_junction_metrics(reference, index, "ref_gw"))
    write_tsv([summary], args.out_summary, list(summary))
    print(f"{args.tool}: {summary['found']}/{summary['reference_markers']} reference markers found "
          f"(intron sensitivity {summary['intron_sensitivity']}, precision {summary['intron_precision']}; "
          f"gene precision {summary['gene_precision']}, locus precision {summary['locus_precision']}; truth {args.truth_tier}: "
          f"{summary['truth_ogs_used']} of {summary['truth_ogs_single']} single-gene OGs)"
          + (f"; RNA-seq genome-wide: intron precision {summary['gw_intron_precision']} (published {summary['ref_gw_intron_precision']}), "
             f"recall in loci {summary['gw_junction_recall_in_loci']} (published {summary['ref_gw_junction_recall_in_loci']}); "
             f"at the marker loci: intron precision {summary['rna_intron_precision']}, junction sensitivity {summary['rna_junction_sensitivity']} "
             f"(published models {summary['ref_rna_intron_precision']} / {summary['ref_rna_junction_sensitivity']}) over {summary['rna_expressed_loci']} expressed loci" if index else ""))


if __name__ == "__main__":
    main()
