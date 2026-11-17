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
sys.path.insert(0, PARAMS["scripts_dir"])
import benchmark_cost as bc

BM = Path(PARAMS["benchmark_dir"])
OUT = Path(PARAMS["out_dir"])
OUT.mkdir(parents=True, exist_ok=True)
TEXT = ("genome_acc", "refset", "name", "tool", "og", "protein", "reference_model", "contig", "strand", "pred_model", "truth_tier")

def read_table(name):
    raw = pl.read_csv(BM / name, separator="\\t", infer_schema_length=0)
    return raw.with_columns(pl.col(c).cast(pl.Float64, strict=False) for c in raw.columns if c not in TEXT)

summary, per_og, runtime = read_table("summary.tsv"), read_table("per_og.tsv"), read_table("runtime.tsv")
busco = read_table("busco_proteins.tsv") if (BM / "busco_proteins.tsv").is_file() and (BM / "busco_proteins.tsv").stat().st_size > 0 else None
GROUP = lambda col: pl.col(col).replace_strict(bc.CLADE_OF_REFSET, default="protists")      # refset -> clade group (fungi / protists / algae)
summary, runtime = summary.with_columns(GROUP("refset").alias("group")), runtime.with_columns(GROUP("refset").alias("group"))
if busco is not None:
    busco = busco.with_columns(GROUP("refset").alias("group"))
RNA_EXCLUDED = dict(PARAMS.get("rna_excluded") or {})
DECISION = dict(PARAMS.get("decision") or {})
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
## 0b. Which genomes are used, and which are left out

Every benchmark genome is listed with what can be judged on it. **Marker metrics** (sections 1-4) need a published annotation with enough reference markers whose
sequence names fit the genome file; **RNA-seq metrics** (2c) need an RNA-seq truth that passed the checks of `rt_report` and is not in `benchmark.rna_exclude`
(trans-splicing, introns shorter than the aligner's minimum); **BUSCO on the predicted proteome** (6) needs nothing but the tool's output.
""")
code("""
one = summary.group_by("genome_acc").agg(pl.col("name").first(), pl.col("refset").first(), pl.col("group").first(), pl.col("genome_mb").first(),
                                         pl.col("reference_markers").max().alias("reference_markers"),
                                         (pl.col("reference_contig_share").min() if "reference_contig_share" in summary.columns else pl.lit(None)).alias("contig_share"),
                                         (pl.col("gw_intron_precision").is_not_null().any() if "gw_intron_precision" in summary.columns else pl.lit(False)).alias("has_rna_scores")).sort("genome_acc")
TRUTH_REPORTS = Path(PARAMS["truth_reports"]) if PARAMS.get("truth_reports") else BM / "truth_reports.tsv"
quality = (pl.read_csv(TRUTH_REPORTS, separator="\\t", infer_schema_length=0) if TRUTH_REPORTS.is_file() else pl.DataFrame({"genome_acc": [], "truth_ok": [], "truth_issue": []}))
for col in ("truth_ok", "truth_issue"):
    if col not in quality.columns:
        quality = quality.with_columns(pl.lit("").alias(col))
issue = {r["genome_acc"]: r["truth_issue"] for r in quality.iter_rows(named=True) if r["truth_ok"] == "no"}
verdict = []
for r in one.iter_rows(named=True):
    markers_ok = (r["reference_markers"] or 0) >= MIN_REFERENCE and (r["contig_share"] is None or r["contig_share"] >= 0.5)
    why_not_markers = ("no published annotation" if not r["reference_markers"] else "fewer than %d reference markers" % MIN_REFERENCE if (r["reference_markers"] or 0) < MIN_REFERENCE
                       else "sequence names of the annotation do not match the genome" if not markers_ok else "")
    acc = r["genome_acc"]
    rna_reason = RNA_EXCLUDED.get(acc) or issue.get(acc) or ("" if r["has_rna_scores"] else "no RNA-seq truth (no independent evidence / judge runs, or not built yet)")
    verdict.append({"genome_acc": acc, "name": r["name"], "group": r["group"], "refset": r["refset"], "genome_mb": r["genome_mb"], "markers_used": markers_ok,
                    "markers_note": why_not_markers, "rna_used": not rna_reason, "rna_note": rna_reason})
GENOME_TABLE = pl.DataFrame(verdict)
show_all(GENOME_TABLE.select("genome_acc", "name", "group", "genome_mb", "markers_used", "rna_used", "markers_note", "rna_note"), width=260)
GENOME_TABLE.write_csv(OUT / "genomes_used.tsv", separator="\\t")
RNA_USABLE = GENOME_TABLE.filter(pl.col("rna_used"))["genome_acc"].to_list()
print(f"{GENOME_TABLE.height} genomes: {GENOME_TABLE['markers_used'].sum()} usable for marker metrics, {len(RNA_USABLE)} for RNA-seq metrics; "
      f"per clade group (RNA-seq): " + ", ".join(f"{g} {GENOME_TABLE.filter((pl.col('group') == g) & pl.col('rna_used')).height}" for g in sorted(GENOME_TABLE['group'].unique().to_list())))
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
rna_rows = summary.filter(pl.col("genome_acc").is_in(RNA_USABLE))          # genomes with an RNA-seq truth that passed the checks (0b); they need no published annotation
have_rna = all(c in rna_rows.columns for c in RNA_COLUMNS) and rna_rows.height > 0 and rna_rows["gw_intron_precision"].drop_nulls().len() > 0
if have_rna:
    rna = rna_rows.group_by("tool").agg([pl.col(c).mean() for c in RNA_COLUMNS] + [pl.len().alias("genomes"), pl.col("gw_pred_introns").sum().alias("predicted_introns"),
                                                                               pl.col("rna_intron_precision").mean().alias("marker_intron_precision"),
                                                                               pl.col("rna_junction_sensitivity").mean().alias("marker_junction_sensitivity")]).sort("tool")
    rna_group = rna_rows.group_by("group", "tool").agg([pl.len().alias("genomes")] + [pl.col(c).mean() for c in RNA_COLUMNS[:2]]).sort("group", "tool")
    rna_group.write_csv(OUT / "rna_by_group_tool.tsv", separator="\\t")
    one = rna_rows.filter(pl.col("tool") == rna_rows["tool"][0])
    published = {c: float(one["ref_" + c].mean() or 0) for c in RNA_COLUMNS} if "ref_gw_intron_precision" in one.columns and one["ref_gw_intron_precision"].drop_nulls().len() else {c: float("nan") for c in RNA_COLUMNS}
    show_all(rna)
    show_all(rna_group)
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
    quality_num = quality.with_columns(pl.exclude("genome_acc", "truth_ok", "truth_issue").cast(pl.Float64, strict=False))
    keep = [c for c in ("genome_acc", "evidence_junctions", "judge_junctions", "truth_junctions", "canonical_share", "evidence_confirmed", "judge_found", "judge_found_10plus",
                        "published_introns_supported", "truth_in_published", "truth_ok") if c in quality_num.columns]
    show_all(quality_num.select(keep))
    print("evidence_confirmed = share of the evidence-run junctions also found by the judge runs; judge_found_10plus = same for well-supported junctions: the ceiling any tool can reach (empty when only the judge set was aligned).")
else:
    print("no truth_reports.tsv: build it with the rule rt_report_all")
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
## 5. What does it cost? (CPU-seconds and memory per Mb, genome-wide)

Measured by Snakemake's `benchmark:` files on the cluster: wall seconds, CPU seconds (user + system of the whole process tree) and peak memory, per genome and tool, against the
genome size. `cost = a + b x Mb` is fitted per tool (ordinary least squares, only valid inside the measured size range; the projection says when it extrapolates). The
homology-based tools (miniprot, MetaEuk) are given the reference proteins of the genome's refset, so their cost also depends on **how many references** they get (`median_refs`;
section 7 measures that); Augustus has no references and is the only tool of these four that is genome-wide by design. Section 8 turns the fits into CPU-hours for the tiers of the database.
""")
code("""
cost_rows = [r for r in runtime.to_dicts() if r.get("cpu_seconds") is not None and r["tool"] in TOOLS]
MODELS = bc.cost_models(cost_rows)
cost = pl.DataFrame([{"tool": t, "genomes": m["genomes"], "mb_measured": f"{m['min_mb_measured']:.0f}-{m['max_mb_measured']:.0f}",
                      "cpu_s_per_mb_median": round(m["median_cpu_per_mb"], 3), "cpu_fit_a_s": round(m["cpu_a"], 1), "cpu_fit_b_s_per_mb": round(m["cpu_b"], 3), "cpu_fit_r2": round(m["cpu_r2"], 2),
                      "wall_fit_b_s_per_mb": round(m["wall_b"], 3), "peak_gb_measured": round(m["max_rss_mb"] / 1024, 2), "rss_fit_mb_per_mb": round(m["rss_b"], 2),
                      "median_refs": m["median_refs"]} for t, m in MODELS.items()])
show_all(cost)
cost.write_csv(OUT / "cost_by_tool.tsv", separator="\\t")
fig, axes = plt.subplots(1, 3, figsize=(15, 3.8))
for t, m in MODELS.items():
    mine = [r for r in cost_rows if r["tool"] == t and r["genome_mb"]]
    xs = sorted(r["genome_mb"] for r in mine)
    axes[0].scatter([r["genome_mb"] for r in mine], [r["cpu_seconds"] for r in mine], s=14, color=COLOURS[t], label=t)
    axes[0].plot(xs, [bc.predicted(m, x) for x in xs], color=COLOURS[t], lw=1)
    axes[2].scatter([r["genome_mb"] for r in mine], [(r.get("max_rss_mb") or 0) / 1024 for r in mine], s=14, color=COLOURS[t], label=t)
axes[0].set_xlabel("genome size (Mb)"); axes[0].set_ylabel("CPU seconds"); axes[0].set_xscale("log"); axes[0].set_yscale("log"); axes[0].set_title("CPU time per genome"); axes[0].legend(fontsize=7)
axes[1].bar(cost["tool"], cost["cpu_s_per_mb_median"].fill_null(0), color=[COLOURS[t] for t in cost["tool"]])
axes[1].set_ylabel("median CPU-seconds per Mb"); axes[1].set_yscale("log"); axes[1].set_title("speed")
axes[2].set_xlabel("genome size (Mb)"); axes[2].set_ylabel("peak memory (GB)"); axes[2].set_xscale("log"); axes[2].set_title("memory")
finish(fig, "cost")
""")

md("""
## 6. Reference-free completeness: BUSCO on each tool's predicted proteome

`busco -m proteins` (eukaryota_odb12, the same BUSCO 6.1.0 as the predictor head-to-head) on the proteome each tool predicted (one protein per gene; models overlapping on the same strand
reduced to the longest; a model with an internal stop is cut there, so it can only count as Fragmented), and on the **published** proteome of the genomes that have one (the ceiling:
what a good annotation contains). No truth is needed, so every genome counts. *complete* = Complete + Duplicated (BUSCO's C), *single* = single-copy share. **Read with care:** a homology-based
tool that is only given marker references predicts only those genes, so its proteome can contain at most the BUSCO genes that the markers cover; Augustus predicts everything.
""")
code("""
if busco is not None and busco.height:
    FIRST = ["published"] + TOOLS
    busco_tool = busco.group_by("tool").agg(pl.len().alias("genomes"), pl.col("complete_pct").mean().alias("complete_pct"), pl.col("single_pct").mean().alias("single_pct"),
                                            pl.col("proteins").median().alias("median_proteins"), (pl.col("internal_stop").sum() / pl.col("proteins").sum()).alias("internal_stop_share")
                                            ).with_columns(pl.col("tool").replace_strict({t: i for i, t in enumerate(FIRST)}, default=99).alias("_o")).sort("_o").drop("_o")
    show_all(busco_tool)
    busco_tool.write_csv(OUT / "busco_by_tool.tsv", separator="\\t")
    busco_group = busco.group_by("group", "tool").agg(pl.len().alias("genomes"), pl.col("complete_pct").mean().alias("complete_pct")).sort("group", "tool")
    show_all(busco_group)
    busco_group.write_csv(OUT / "busco_by_group_tool.tsv", separator="\\t")
    groups = sorted(busco["group"].unique().to_list())
    fig, axis = plt.subplots(figsize=(8, 3.8))
    grouped_bars(axis, {t: [float(busco_group.filter((pl.col("tool") == t) & (pl.col("group") == g))["complete_pct"].mean() or 0) for g in groups] for t in ["published"] + TOOLS}, groups,
                 "BUSCO complete (%) of the predicted proteome", "% of the lineage's markers")
    axis.set_ylim(0, 105); axis.legend(fontsize=8)
    finish(fig, "busco_proteins")
else:
    print("no BUSCO-on-proteome results (benchmark.busco_proteins: false, or the bm_busco jobs have not run)")
""")

md("""
## 7. Cost against the number of reference proteins (miniprot, MetaEuk)

One genome, a few subsamples of all marker references (`bm_scaling`): the CPU time of a homology-based tool grows with the number of reference proteins it is given. This is what decides whether
a **broad** protein set (many references per clade, for a genome-wide annotation) is affordable with these tools; Augustus does not depend on it.
""")
code("""
SCALING_DIR = Path(PARAMS.get("scaling_dir", BM / "scaling"))
scaling_rows = []
for n_file in sorted(SCALING_DIR.glob("*/*.n")):
    time_file = n_file.with_suffix(".time.tsv")
    if not time_file.is_file():
        continue
    tool, _, requested = n_file.stem.rpartition("_")
    t = pl.read_csv(time_file, separator="\\t")
    scaling_rows.append({"genome_acc": n_file.parent.name, "tool": tool, "n_refs": int(n_file.read_text().strip() or 0), "cpu_seconds": float(t["cpu_time"][0]), "seconds": float(t["s"][0]), "max_rss_mb": float(t["max_rss"][0])})
SCALING = {}
if scaling_rows:
    scaling = pl.DataFrame(scaling_rows).sort("tool", "n_refs")
    show_all(scaling)
    scaling.write_csv(OUT / "scaling.tsv", separator="\\t")
    for t in sorted(scaling["tool"].unique().to_list()):
        a, k, r2 = bc.refs_scaling(scaling.filter(pl.col("tool") == t).to_dicts())
        SCALING[t] = {"intercept_s": a, "s_per_1000_refs": k, "r2": r2, "genome_acc": scaling.filter(pl.col("tool") == t)["genome_acc"][0]}
        print(f"{t}: {a:,.0f} CPU-s + {k:,.1f} CPU-s per 1,000 reference proteins on {SCALING[t]['genome_acc']} (R2 {r2:.2f})")
else:
    print("no scaling runs (benchmark.scaling_genome is empty, or `benchmark_scaling` was not set): the references of the cost fits above are the refsets (see median_refs)")
""")

md("""
## 8. Decision memo: which tool for tier A, and up to which genome size for tier B

**Tier A** = the download groups fungi (JGI), P10K protists and algae: 6.7k genomes, 0.39 Tbp, annotated genome-wide with the winner. **Tier B** = every other genome up to a size cap
`max_genome_mb` (the NCBI group: ~13k more fungi and protists, and the animals and plants); larger genomes only get the targeted marker annotation (tier C). Per clade group the tools are
compared on BUSCO completeness of the predicted proteome (reference-free), genome-wide RNA-seq intron precision, and cost. The rule is `benchmark_cost.recommend`: tools within `tolerance_pp` of the
best BUSCO completeness are equivalent, one with much lower intron precision is dropped, the cheapest of the rest wins; the cap is the largest candidate whose projected CPU-hours (tier A + tier B up to
the cap) fit `decision.budget_cpu_hours`, whose largest genome fits the wall limit, and whose memory fits the memory limit. **The CPU budget in the config is an assumption (it is the user's number).**
""")
code("""
table_rows = []
for g in sorted(summary["group"].unique().to_list()):
    for t in TOOLS:
        sub = summary.filter((pl.col("group") == g) & (pl.col("tool") == t))
        usable_sub = sub.filter(pl.col("reference_markers") >= MIN_REFERENCE)
        rna_sub = sub.filter(pl.col("genome_acc").is_in(RNA_USABLE))
        b = busco.filter((pl.col("group") == g) & (pl.col("tool") == t)) if busco is not None else None
        pub = busco.filter((pl.col("group") == g) & (pl.col("tool") == "published")) if busco is not None else None
        table_rows.append({"group": g, "tool": t, "genomes": sub.height, "marker_genomes": usable_sub.height, "marker_recall": usable_sub["recall"].mean() if usable_sub.height else None,
                           "rna_genomes": rna_sub.height, "intron_precision": rna_sub["gw_intron_precision"].mean() if rna_sub.height and "gw_intron_precision" in rna_sub.columns else None,
                           "recall_in_loci": rna_sub["gw_junction_recall_in_loci"].mean() if rna_sub.height and "gw_junction_recall_in_loci" in rna_sub.columns else None,
                           "busco_genomes": b.height if b is not None else 0, "busco_complete": b["complete_pct"].mean() if b is not None and b.height else None,
                           "busco_published": pub["complete_pct"].mean() if pub is not None and pub.height else None,
                           "cpu_per_mb": MODELS[t]["cpu_b"] if t in MODELS else None, "peak_gb": MODELS[t]["max_rss_mb"] / 1024 if t in MODELS else None})
MEMO = pl.DataFrame(table_rows, infer_schema_length=None)
show_all(MEMO.with_columns(pl.col(c).round(3) for c in ("marker_recall", "intron_precision", "recall_in_loci", "busco_complete", "busco_published", "cpu_per_mb", "peak_gb")), width=260)
MEMO.write_csv(OUT / "decision_table.tsv", separator="\\t")
""")
code("""
rec_rows = [{"group": r["group"], "tool": r["tool"], "genomes": r["busco_genomes"], "busco_complete": r["busco_complete"], "intron_precision": r["intron_precision"], "cpu_per_mb": r["cpu_per_mb"]}
            for r in MEMO.to_dicts() if r["cpu_per_mb"] is not None and r["busco_complete"] is not None]
RECOMMENDATION = bc.recommend(rec_rows, int(DECISION.get("min_genomes", 8)), float(DECISION.get("tolerance_pp", 3.0)), float(DECISION.get("precision_ratio", 0.8)))
lines = ["### Tier A: tool per clade group"]
for g, v in RECOMMENDATION["groups"].items():
    ceiling = MEMO.filter(pl.col("group") == g)["busco_published"].drop_nulls()
    lines.append(f"- **{g}**: " + (f"`{v['tool']}` ({v['why']}); acceptable: {', '.join(v['acceptable'])}" if v["tool"] else v["why"]) +
                 (f" [published proteomes: {ceiling.mean():.1f} %]" if ceiling.len() else ""))
lines.append(f"\\n**Tier A overall:** " + (f"`{RECOMMENDATION['tier_a']}`. " if RECOMMENDATION["tier_a"] else "no single tool. ") + RECOMMENDATION["why"] + ".")
DB_STATS, DB_TAX = Path(PARAMS.get("db_stats", "")), Path(PARAMS.get("db_taxonomy", ""))
PROJECTION, CAPS = {}, {}
if PARAMS.get("db_stats") and DB_STATS.is_file() and DB_TAX.is_file() and MODELS:
    db = bc.db_genomes(bc.read_tsv(DB_STATS), bc.read_tsv(DB_TAX), PARAMS.get("skip_phyla", []))
    PROJECTION = bc.projection(MODELS, db, tuple(DECISION.get("caps_mb", (100, 250, 500, 1000, 2000, 5000))))
    budget = float(DECISION.get("budget_cpu_hours", 20000))
    for t, proj in PROJECTION.items():
        CAPS[t] = bc.max_genome_mb(proj, budget, float(DECISION.get("wall_limit_hours", 38.4)), float(DECISION.get("memory_limit_gb", 64)))
    caps_mb = sorted(next(iter(PROJECTION.values()))["caps"])
    projection_table = pl.DataFrame([{"tool": t, "tier_a_cpu_h": round(p["tier_a_cpu_h"]), "tier_a_extrapolated": p["extrapolated_a"],
                                      **{f"B<={c}Mb_cpu_h": round(p["caps"][c]["cpu_h"]) for c in caps_mb}, "proposed_max_genome_mb": CAPS[t][0], "limit": CAPS[t][1]} for t, p in PROJECTION.items()])
    show_all(projection_table, width=260)
    projection_table.write_csv(OUT / "projection.tsv", separator="\\t")
    n_a = next(iter(PROJECTION.values()))["tier_a_genomes"]
    lines.append(f"\\n### Cost of the tiers (linear fits, {n_a:,} tier A genomes; budget {budget:,.0f} CPU-h = ASSUMPTION)")
    for t, p in PROJECTION.items():
        lines.append(f"- `{t}`: tier A {p['tier_a_cpu_h']:,.0f} CPU-h" + (" (extrapolated beyond the measured genome sizes)" if p["extrapolated_a"] else "") +
                     f"; proposed `max_genome_mb` = **{CAPS[t][0]}** ({CAPS[t][1]})")
    rec_tool = RECOMMENDATION["tier_a"]
    if rec_tool in PROJECTION:
        lines.append(f"\\n**Proposed:** annotate tier A with `{rec_tool}` ({PROJECTION[rec_tool]['tier_a_cpu_h']:,.0f} CPU-h) and tier B up to **{CAPS[rec_tool][0]} Mb** ({CAPS[rec_tool][1]}).")
else:
    lines.append("\\n(no database size table next to this run: the CPU-hours of the tiers and `max_genome_mb` need `genome_assembly_stats.tsv` and `taxonomy_mapping.tsv`)")
refs_note = {t: m["median_refs"] for t, m in MODELS.items() if m["median_refs"]}
lines.append(f"\\n*Caveats.* The homology-based costs are for {', '.join(f'{t}: {int(n)}' for t, n in refs_note.items())} reference proteins (median) per genome" +
             ("; section 7 gives the extra cost per 1,000 proteins. " if SCALING else "; a broad protein set for a genome-wide annotation costs more (no scaling run in this notebook). ") +
             f"Genomes per clade group in this run: " + ", ".join(f"{g} {GENOME_TABLE.filter(pl.col('group') == g).height}" for g in sorted(GENOME_TABLE['group'].unique().to_list())) +
             ". Helixer (GPU; fungi / plant / animal models, none for protists) was not run.")
MEMO_TEXT = "\\n".join(lines)
nn.show(MEMO_TEXT)
(OUT / "decision_memo.md").write_text(MEMO_TEXT + "\\n")
""")

md("## 9. Summary and what to do next")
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
