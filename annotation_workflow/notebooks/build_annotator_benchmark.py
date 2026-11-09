#!/usr/bin/env python3
"""Build notebooks/annotator_benchmark.ipynb (the template; the Snakemake rule executes a copy into notebooks/rendered/).

    python notebooks/build_annotator_benchmark.py          (from annotation_workflow/)

Question: **which annotator recovers the most marker genes, and with the right exon structure? Is one tool enough, or do several add information?**
"""
import json
import uuid
from pathlib import Path

CELLS = []


def md(text, tags=None):
    CELLS.append(("markdown", text.strip("\n"), tags))


def code(text, tags=None):
    CELLS.append(("code", text.strip("\n"), tags))


md("""
# Annotator benchmark: which tool recovers the marker genes?

Genomes with a **published annotation** were annotated again by each tool (`miniprot` = the placement of the annotation workflow,
`miniprot_sensitive` = the same with more sensitive settings, `metaeuk`, and `augustus` as an ab initio tool with the closest available
species model). The homology-based tools used the same **reference proteins** (the genome's refset), from which the genome's own species and genus
were removed, so a published genome cannot find its own proteins.

The yardstick is the published gene models at the **marker genes**: a marker OG counts as *in the reference* when a published protein
aligns to one of its reference proteins over >= `truth_min_coverage` of its length (`reference_truth.py`). A tool *finds* the locus when its
model shares >= half of the reference CDS (same strand). For found loci the exon structure is compared (`compare_models.py`).
The published annotation has errors of its own, so a difference means *disagrees with the reference*, not always *wrong*; the tools are
compared with each other on one yardstick. The *Key findings* cell near the top is generated from the numbers.
""")
md("## 0. Setup")
code("""
import json
import os
import sys
from pathlib import Path

import numpy as np
import polars as pl
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
%matplotlib inline

PARAMS = json.load(open(os.environ["NB_PARAMS"]))
sys.path.insert(0, PARAMS["narrative_dir"])
import notebook_narrative as nn

BM = Path(PARAMS["benchmark_dir"])
OUT = Path(PARAMS["out_dir"])
OUT.mkdir(parents=True, exist_ok=True)
TEXT = ("genome_acc", "refset", "name", "tool", "og", "protein", "reference_model", "contig", "strand", "pred_model", "truth_tier")

def read_table(name):
    raw = pl.read_csv(BM / name, separator="\\t", infer_schema_length=0)
    return raw.with_columns(pl.col(c).cast(pl.Float64, strict=False) for c in raw.columns if c not in TEXT)

summary, per_og, runtime = read_table("summary.tsv"), read_table("per_og.tsv"), read_table("runtime.tsv")
TOOLS = sorted(summary["tool"].unique().to_list())
PIPELINE_TOOL = PARAMS.get("pipeline_tool", "miniprot")
COLOURS = dict(zip(TOOLS, plt.cm.tab10.colors))
print("Run:", PARAMS["label"], "|", summary["genome_acc"].n_unique(), "genomes,", len(TOOLS), "tools:", ", ".join(TOOLS))
""")
md("### Thresholds\n\nEach rule has a *look* and a *bad* value; change a number and the verdicts follow.")
code("""
BEST_GAP = nn.Rule(look=0.05, bad=0.15)            # recall of the pipeline's tool below the best tool by this much (absolute)
UNION_GAIN = nn.Rule(look=0.05, bad=0.15)          # extra markers (share of the reference) that other tools find and the pipeline's tool misses
INTRON_SENS = nn.Rule(look=0.80, bad=0.50, higher_is_worse=False)    # intron sensitivity of the pipeline's tool
RNA_GAP = nn.Rule(look=0.05, bad=0.15)                # published annotation's RNA intron precision minus the pipeline tool's
GENE_PREC = nn.Rule(look=0.90, bad=0.70, higher_is_worse=False)      # gene precision of the pipeline's tool
MIN_REFERENCE = 20                                 # a genome with fewer reference markers than this is too small to judge
FINDINGS = nn.Findings()

def show_all(df, width=200):
    with pl.Config() as cfg:
        cfg.set_tbl_cols(-1); cfg.set_tbl_rows(-1); cfg.set_tbl_width_chars(width); cfg.set_fmt_str_lengths(width)
        print(df)

def finish(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / f"{name}.png", dpi=130, bbox_inches="tight")
    plt.show()

def grouped_bars(axis, table, categories, title, ylabel):
    width = 0.8 / max(len(table), 1)
    for k, (label, values) in enumerate(table.items()):
        axis.bar(np.arange(len(categories)) + k * width, values, width, label=label, color=COLOURS.get(label))
    axis.set_xticks(np.arange(len(categories)) + 0.4 - width / 2)
    axis.set_xticklabels(categories, rotation=30, ha="right", fontsize=8)
    axis.set_title(title); axis.set_ylabel(ylabel)
""")

md("""
## 1. How many reference markers does each tool find?

`recall` = found / reference markers, per genome and tool. The first table has the mean over genomes; the heat map shows every genome.
Genomes with fewer than `MIN_REFERENCE` reference markers are listed but not used for the verdicts (their recall is too coarse).
""")
code("""
usable = summary.filter(pl.col("reference_markers") >= MIN_REFERENCE)
if "reference_contig_share" in usable.columns:       # the published GFF names its sequences differently from the genome file (RefSeq vs GenBank): every number against it is meaningless
    mismatch = usable.filter(pl.col("reference_contig_share") < 0.5)
    if mismatch.height:
        print("excluded, contig names of the published annotation do not match the genome:", sorted(mismatch["name"].unique().to_list()))
    usable = usable.filter(pl.col("reference_contig_share").fill_null(1.0) >= 0.5)
by_tool = usable.group_by("tool").agg(
    pl.len().alias("genomes"), pl.col("reference_markers").sum().alias("reference_markers"), pl.col("found").sum().alias("found"),
    pl.col("recall").mean().alias("mean_recall"), pl.col("mean_cds_overlap").mean().alias("mean_cds_overlap")).sort("mean_recall", descending=True)
show_all(by_tool)
by_tool.write_csv(OUT / "recall_by_tool.tsv", separator="\\t")
print(f"{summary.height - usable.height} genome-tool rows have fewer than {MIN_REFERENCE} reference markers and are not used")

genomes = sorted(usable["genome_acc"].unique().to_list())
if genomes:
    grid = np.array([[float(usable.filter((pl.col("genome_acc") == g) & (pl.col("tool") == t))["recall"].mean() or 0) for t in TOOLS] for g in genomes])
    names = {g: usable.filter(pl.col("genome_acc") == g)["name"][0] for g in genomes}
    fig, axis = plt.subplots(figsize=(1.0 * len(TOOLS) + 4, 0.32 * len(genomes) + 1.6))
    image = axis.imshow(grid, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    axis.set_xticks(range(len(TOOLS))); axis.set_xticklabels(TOOLS, rotation=30, ha="right")
    axis.set_yticks(range(len(genomes))); axis.set_yticklabels([f"{names[g]} ({usable.filter(pl.col('genome_acc') == g)['refset'][0]})" for g in genomes], fontsize=7)
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            axis.text(j, i, f"{grid[i, j]:.2f}", ha="center", va="center", fontsize=7, color="white" if grid[i, j] < 0.6 else "black")
    plt.colorbar(image, label="recall"); axis.set_title("share of the reference markers found, per genome")
    finish(fig, "recall_heatmap")
""")

md("""
## 2. Is the gene structure right?

Introns decide which SingleM windows can be recovered from metagenomic reads, so they matter more than the exact ends of a gene.
*Intron sensitivity* = reference introns found exactly (both ends); *intron precision* = predicted introns that are in the reference;
*same intron count* = the share of found loci with the right number of introns. Terminal exons end where an alignment ends, not at the gene's
start and stop, so only **internal** exons (with an intron on both sides) are compared exactly.
""")
code("""
metrics = ["intron_sensitivity", "intron_precision", "internal_exon_sensitivity", "internal_exon_precision", "same_intron_count", "identical_structure"]
structure = usable.group_by("tool").agg(pl.col(m).mean() for m in metrics).sort("tool")
show_all(structure)
structure.write_csv(OUT / "structure_by_tool.tsv", separator="\\t")
fig, axis = plt.subplots(figsize=(12, 3.8))
grouped_bars(axis, {t: [float(structure.filter(pl.col("tool") == t)[m][0] or 0) for m in metrics] for t in TOOLS}, metrics, "gene structure at the found loci (mean over genomes)", "share")
axis.legend(fontsize=8)
finish(fig, "structure")
""")

md("""
## 2c. Do the introns agree with RNA-seq?

The published annotation is another pipeline's output. RNA-seq reads that no tool saw (a held-out set of public runs of the same species) give an independent check of the
introns: a *truth junction* is a splice junction with enough uniquely mapped reads. Over **all** predicted gene models of a tool: *intron precision* = predicted introns that
are truth junctions (a lower bound: an unexpressed gene cannot be confirmed); *recall in loci* = truth junctions inside a predicted gene that are predicted introns, split by the
depth of the junction (a tool that misses only rarely supported junctions is better than one that misses the strong ones). The row **published** scores the published annotation
the same way: if it scores like the tools, the disagreement with the published models in section 2 is the yardstick's, not the tools'.
""")
code("""
RNA_COLUMNS = ["gw_intron_precision", "gw_junction_recall_in_loci", "gw_junction_recall_in_loci_3_9", "gw_junction_recall_in_loci_10_99", "gw_junction_recall_in_loci_100plus"]
TRUTH_REPORTS = BM / "truth_reports.tsv"
rna_rows = usable
if TRUTH_REPORTS.is_file():                           # only genomes whose RNA-seq truth passed the checks of rt_report (truth_ok)
    quality = pl.read_csv(TRUTH_REPORTS, separator="\\t", infer_schema_length=0)
    if "truth_ok" in quality.columns:
        bad = quality.filter(pl.col("truth_ok") == "no")
        for row in bad.iter_rows(named=True):
            print("excluded from the RNA-seq comparison:", row["genome_acc"], "-", row["truth_issue"])
        rna_rows = usable.filter(pl.col("genome_acc").is_in(quality.filter(pl.col("truth_ok") != "no")["genome_acc"].to_list()))
have_rna = all(c in rna_rows.columns for c in RNA_COLUMNS) and rna_rows.height > 0 and rna_rows["gw_intron_precision"].drop_nulls().len() > 0
if have_rna:
    rna = rna_rows.group_by("tool").agg([pl.col(c).mean() for c in RNA_COLUMNS] + [pl.col("gw_pred_introns").sum().alias("predicted_introns"),
                                                                               pl.col("rna_intron_precision").mean().alias("marker_intron_precision"),
                                                                               pl.col("rna_junction_sensitivity").mean().alias("marker_junction_sensitivity")]).sort("tool")
    one = rna_rows.filter(pl.col("tool") == rna_rows["tool"][0])
    published = {c: float(one["ref_" + c].mean() or 0) for c in RNA_COLUMNS}
    show_all(rna)
    print("published annotation:", {k: round(v, 3) for k, v in published.items()})
    rna.write_csv(OUT / "rna_by_tool.tsv", separator="\\t")
    names = TOOLS + ["published"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
    for axis, cols, title in ((axes[0], RNA_COLUMNS[:2], "precision and recall in loci"), (axes[1], RNA_COLUMNS[2:], "recall in loci by junction depth")):
        table = {t: [float(rna.filter(pl.col("tool") == t)[c][0] or 0) for c in cols] for t in TOOLS}
        table["published"] = [published[c] for c in cols]
        grouped_bars(axis, table, [c.replace("gw_", "").replace("_in_loci", "").replace("junction_recall_", "recall ") for c in cols], title, "share")
        axis.set_ylim(0, 1.05); axis.legend(fontsize=8)
    finish(fig, "rna_support")
else:
    print("this run has no RNA-seq truth (benchmark.rnaseq_truth: false, or the columns are missing): run the rt_* rules and bm_compare with the junction truth")
""")
code("""
if TRUTH_REPORTS.is_file():
    quality = pl.read_csv(TRUTH_REPORTS, separator="\\t", infer_schema_length=0).with_columns(pl.exclude("genome_acc", "truth_ok", "truth_issue").cast(pl.Float64, strict=False))
    show_all(quality.select("genome_acc", "evidence_junctions", "judge_junctions", "truth_junctions", "canonical_share", "evidence_confirmed", "judge_found", "judge_found_10plus",
                            "published_introns_supported", "truth_in_published", "truth_ok"))
    print("evidence_confirmed = share of the evidence-run junctions also found by the judge runs; judge_found_10plus = same for well-supported junctions: the ceiling any tool can reach.")
else:
    print("no truth_reports.tsv next to the benchmark tables: build it with the rule rt_report_all")
""")

md("""
## 2b. Is the predicted gene the marker? (precision)

Recall alone rewards a tool that annotates every gene. Every gene a homology-based tool placed for a marker OG is looked up in the published
annotation. *Gene precision* = placed at the OG's own published gene / all placements of OGs in the truth (a second copy elsewhere is an error).
*Locus precision* = placed at any published gene; its complement are loci with no published gene (false positives, or genes the published
annotation lacks). A tool without OG labels (Augustus) has only locus precision, over all its genes. The truth is restricted to OGs with strong
evidence (full-length reciprocal best hit) unless the run used `truth_tier: any`.
""")
code("""
PREC = ["gene_precision", "locus_precision"]
if all(c in usable.columns for c in PREC):
    precision = usable.group_by("tool").agg(
        pl.col("labelled_models").sum().alias("labelled_models"), pl.col("gene_judged").sum().alias("judged"), pl.col("gene_correct").sum().alias("correct"),
        pl.col("pred_wrong_gene").sum().alias("wrong_gene"), pl.col("pred_no_reference_gene").sum().alias("no_reference_gene"),
        pl.col("gene_precision").mean().alias("gene_precision"), pl.col("locus_precision").mean().alias("locus_precision"),
        pl.col("truth_ogs_used").sum().alias("truth_ogs_used"), pl.col("truth_ogs_single").sum().alias("truth_ogs_single")).sort("tool")
    show_all(precision)
    precision.write_csv(OUT / "precision_by_tool.tsv", separator="\\t")
    fig, axis = plt.subplots(figsize=(8, 3.6))
    grouped_bars(axis, {t: [float(precision.filter(pl.col("tool") == t)[m][0] or 0) for m in PREC] for t in TOOLS}, PREC, "precision of the predicted genes (mean over genomes)", "share")
    axis.set_ylim(0, 1.05); axis.legend(fontsize=8)
    finish(fig, "precision")
else:
    print("this run has no precision columns (it predates gene-level precision): rerun the comparison")
""")

md("""
## 3. By clade

The refsets are clade groups. A tool that is good on fungi (introns with canonical splice sites) can be poor on a protist with unusual introns or very short ones.
""")
code("""
by_refset = usable.group_by("refset", "tool").agg(pl.len().alias("genomes"), pl.col("recall").mean().alias("recall"), pl.col("intron_sensitivity").mean().alias("intron_sensitivity")).sort("refset", "tool")
show_all(by_refset)
by_refset.write_csv(OUT / "by_refset.tsv", separator="\\t")
refsets = sorted(usable["refset"].unique().to_list())
fig, axes = plt.subplots(1, 2, figsize=(13, 3.8))
grouped_bars(axes[0], {t: [float(by_refset.filter((pl.col("tool") == t) & (pl.col("refset") == r))["recall"].mean() or 0) for r in refsets] for t in TOOLS}, refsets, "recall by refset", "recall")
grouped_bars(axes[1], {t: [float(by_refset.filter((pl.col("tool") == t) & (pl.col("refset") == r))["intron_sensitivity"].mean() or 0) for r in refsets] for t in TOOLS}, refsets, "intron sensitivity by refset", "intron sensitivity")
axes[0].legend(fontsize=8)
finish(fig, "by_refset")
""")

md("""
## 4. Do the tools find different markers?

For every reference marker (genome x OG): which tools found it. If a second tool finds markers the first one misses, running both would add information;
the union is the most we could get from these tools together. `only X` = found by that tool and no other.
""")
code("""
found = (per_og.with_columns(pl.col("found").cast(pl.Int64)).group_by("genome_acc", "og").agg(pl.col("tool").filter(pl.col("found") == 1).alias("found_by"), pl.len().alias("n_tools")))
found = found.join(usable.select("genome_acc").unique(), on="genome_acc")
total = found.height
union_found = found.filter(pl.col("found_by").list.len() > 0).height
rows = [{"tool": t, "found": found.filter(pl.col("found_by").list.contains(t)).height,
         "only_this_tool": found.filter((pl.col("found_by").list.len() == 1) & pl.col("found_by").list.contains(t)).height} for t in TOOLS]
table = pl.DataFrame(rows).with_columns((pl.col("found") / max(total, 1)).alias("share_of_reference"), (pl.col("only_this_tool") / max(total, 1)).alias("only_share"))
show_all(table.sort("found", descending=True))
table.write_csv(OUT / "complementarity.tsv", separator="\\t")
print(f"{total} reference markers over {found['genome_acc'].n_unique()} genomes; found by at least one tool: {union_found} ({union_found / max(total, 1):.1%}); by none: {total - union_found}")
fig, axis = plt.subplots(figsize=(7, 3.6))
axis.bar(TOOLS, [r["found"] / max(total, 1) for r in rows], color=[COLOURS[t] for t in TOOLS], label="found")
axis.bar(TOOLS, [r["only_this_tool"] / max(total, 1) for r in rows], color="black", alpha=0.5, label="found by this tool only")
axis.axhline(union_found / max(total, 1), color="grey", ls="--", lw=1, label="any tool")
axis.set_ylabel("share of reference markers"); axis.legend(fontsize=8); axis.set_title("markers found by each tool")
finish(fig, "complementarity")
""")

md("""
## 5. What does it cost?

Wall time and peak memory per genome and tool, from Snakemake's `benchmark:` files, against genome size. A tool that is a little better but ten times slower
is a poor choice for 20,000 genomes; the right-hand panel scales the time to the whole genome list (median seconds per Mb x total Mb of the list).
""")
code("""
cost = (runtime.filter(pl.col("seconds").is_not_null()).with_columns((pl.col("seconds") / pl.col("genome_mb")).alias("seconds_per_mb"))
        .group_by("tool").agg(pl.len().alias("genomes"), pl.col("seconds").median().alias("median_seconds"), pl.col("seconds_per_mb").median().alias("median_seconds_per_mb"),
                              pl.col("max_rss_mb").max().alias("peak_memory_mb")).sort("tool"))
show_all(cost)
cost.write_csv(OUT / "cost_by_tool.tsv", separator="\\t")
TOTAL_MB = float(PARAMS.get("total_genome_mb", 0) or 0)
fig, axes = plt.subplots(1, 2, figsize=(11, 3.6))
axes[0].bar(cost["tool"], cost["median_seconds_per_mb"].fill_null(0), color=[COLOURS[t] for t in cost["tool"]])
axes[0].set_ylabel("median seconds per Mb of genome"); axes[0].set_yscale("log"); axes[0].set_title("speed")
axes[1].bar(cost["tool"], cost["peak_memory_mb"].fill_null(0) / 1024, color=[COLOURS[t] for t in cost["tool"]])
axes[1].set_ylabel("peak memory (GB)"); axes[1].set_title("memory")
finish(fig, "cost")
""")

md("## 6. Summary and what to do next")
code("""
best = by_tool.sort("mean_recall", descending=True)
if best.height:
    top_tool, top_recall = best["tool"][0], float(best["mean_recall"][0])
    mine = best.filter(pl.col("tool") == PIPELINE_TOOL)
    mine_recall = float(mine["mean_recall"][0]) if mine.height else float("nan")
    FINDINGS.say(BEST_GAP.status(top_recall - mine_recall) if mine.height else nn.LOOK,
                 f"`{top_tool}` finds the most reference markers ({nn.pct(top_recall, 1)}); the pipeline's `{PIPELINE_TOOL}` finds {nn.pct(mine_recall, 1)}.",
                 evidence=f"recall {nn.pct(top_recall, 1)} vs {nn.pct(mine_recall, 1)}",
                 action=f"If the gap is large, switch the placement tool (markers.* in the config) to `{top_tool}` or raise sensitivity.")
    mine_found = found.filter(pl.col("found_by").list.contains(PIPELINE_TOOL)).height if PIPELINE_TOOL in TOOLS else 0
    gain = (union_found - mine_found) / max(total, 1)
    FINDINGS.say(UNION_GAIN.status(gain), f"Other tools find {nn.pct(gain, 1)} more of the reference markers than `{PIPELINE_TOOL}` alone ({union_found} of {total} found by at least one tool).",
                 evidence=f"union {union_found}, {PIPELINE_TOOL} {mine_found}, reference {total}",
                 action="A large gain means a second tool adds markers; check the cost table before running two.")
    sens = structure.filter(pl.col("tool") == PIPELINE_TOOL)["intron_sensitivity"]
    if sens.len() and sens[0] is not None:
        FINDINGS.say(INTRON_SENS.status(float(sens[0])), f"`{PIPELINE_TOOL}` recovers {nn.pct(float(sens[0]), 1)} of the reference introns exactly.",
                     evidence=f"intron sensitivity {nn.pct(float(sens[0]), 1)}",
                     action="Low intron sensitivity weakens the intron-aware window choice for the metapackage: consider a splice-aware refinement.")
    prec = precision.filter(pl.col("tool") == PIPELINE_TOOL)["gene_precision"] if "precision" in globals() else pl.Series([], dtype=pl.Float64)
    if prec.len() and prec[0] is not None:
        FINDINGS.say(GENE_PREC.status(float(prec[0])), f"{nn.pct(float(prec[0]), 1)} of the genes `{PIPELINE_TOOL}` places for a marker OG sit at that OG's published gene.",
                     evidence=f"gene precision {nn.pct(float(prec[0]), 1)}",
                     action="Low gene precision means the placements are often a paralog or a locus the published annotation lacks: tighten the coverage thresholds or check the loci without a published gene.")
    if have_rna:
        mine_rna = rna.filter(pl.col("tool") == PIPELINE_TOOL)["gw_intron_precision"]
        if mine_rna.len() and mine_rna[0] is not None:
            gap = published["gw_intron_precision"] - float(mine_rna[0])
            FINDINGS.say(RNA_GAP.status(gap), f"`{PIPELINE_TOOL}` introns are confirmed by held-out RNA-seq {nn.pct(float(mine_rna[0]), 1)} of the time, the published annotation's {nn.pct(published['gw_intron_precision'], 1)}.",
                         evidence=f"intron precision {nn.pct(float(mine_rna[0]), 1)} vs published {nn.pct(published['gw_intron_precision'], 1)}",
                         action="A large gap means the tool's introns are often wrong, not just different from the published ones: check the clade breakdown and the splice-site settings.")
nn.show("### What to do next\\n\\n" + FINDINGS.actions())
pl.DataFrame(FINDINGS.table()).write_csv(OUT / "findings.tsv", separator="\\t")
""")
md("## Key findings", tags=["findings-top"])
code("""
nn.show(FINDINGS.verdict() + "\\n\\n" + FINDINGS.bullets() +
        "\\n\\n*Generated from this run's numbers; the thresholds are in section 0. Details and figures follow.*")
""", tags=["findings-top"])


def notebook():
    cells = []
    for kind, text, tags in CELLS:
        lines = text.split("\n")
        cell = {"cell_type": kind, "id": uuid.uuid4().hex[:8], "metadata": ({"tags": tags} if tags else {}),
                "source": [l + "\n" for l in lines[:-1]] + [lines[-1]]}
        if kind == "code":
            cell.update({"execution_count": None, "outputs": []})
        cells.append(cell)
    return {"cells": cells, "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
                                         "language_info": {"name": "python"}}, "nbformat": 4, "nbformat_minor": 5}


if __name__ == "__main__":
    out = Path(__file__).resolve().parent / "annotator_benchmark.ipynb"
    out.write_text(json.dumps(notebook(), indent=1, ensure_ascii=False) + "\n")
    print(f"wrote {out} ({len(CELLS)} cells)")
