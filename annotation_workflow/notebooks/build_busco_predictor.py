#!/usr/bin/env python3
"""Build notebooks/busco_predictor.ipynb (the template; the Snakemake rule executes a copy into notebooks/rendered/busco_predictor/).

    python notebooks/build_busco_predictor.py          (from annotation_workflow/)

Question: **which BUSCO gene predictor (miniprot, MetaEuk, Augustus) gives the best usable markers per genome across the tree at an affordable cost, and is the
difference big enough to justify rerunning the 9,830 existing (miniprot) results?**  Plan: annotation_workflow/PLAN_busco_predictor.md.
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
# BUSCO gene predictor head-to-head: miniprot, MetaEuk or Augustus?

The tree for the Bin Chicken figures needs BUSCO on ~29,000 more genomes (9,830 of ~39,600 have results, all with BUSCO's default **miniprot**), and the predictor must be
chosen *before* that run: nobody wants to rerun it later. This notebook compares the three predictors that BUSCO 6.1 offers for eukaryote genomes on one panel,
with the same BUSCO version, lineage (`eukaryota_odb12`, 129 markers) and options except the predictor.

**Panel.** *Reference stratum*: ONE genome per family, chosen at random (seeded hash) among the family's eligible genomes, so every family counts once whatever its
number of assemblies. *Bin Chicken stratum*: the cluster representatives of the novel genomes the tree is about. Every analysis is reported per major group
(Metazoa / Fungi / Viridiplantae / Other eukaryotes) and per clade (phylum with enough families), unweighted and with the groups weighted equally.

**What counts.** A marker is *usable* for the tree when BUSCO calls it Complete and single-copy (`single`; the `single` tree variant uses these only); Duplicated genes
(`dup`) are a risk of wrong paralogs. Genomes must reach `min_complete_markers` (20 for the tree, 40 for the metapackage QC) to enter. Agreement between predictors
is the same locus (>= half of the shorter locus shared) and a similar protein (shared 4-mers: a cheap stand-in for identity, 0.5 is about 84% identity). The *ceiling* is BUSCO on the PUBLISHED
proteome of a genome (not truth, but it says how many markers exist to be found). The *Key findings* near the top are generated from the numbers; the thresholds are in section 0.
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
sys.path.insert(0, PARAMS["scripts_dir"])
import notebook_narrative as nn
import busco_compare as bcmp

BC = Path(PARAMS["bc_dir"])
OUT = Path(PARAMS["out_dir"])
OUT.mkdir(parents=True, exist_ok=True)
CFG = PARAMS["config"]
BASE = PARAMS.get("baseline", "miniprot")
THR = [int(t) for t in CFG["pass_thresholds"]]
DEC = CFG["decision"]
TEXT = ("stratum", "genome_acc", "group", "phylum", "family", "major_group", "clade", "predictor", "busco_version", "augustus_species", "genus", "species", "source",
        "order", "class", "tax_status", "genome_path", "busco_id", "predictor_a", "predictor_b", "contig", "status", "strand", "acc", "mode", "lineage", "finished")

def read_table(path):
    raw = pl.read_csv(path, separator="\\t", infer_schema_length=0)
    return raw.with_columns(pl.col(c).cast(pl.Float64, strict=False) for c in raw.columns if c not in TEXT)

panel = read_table(BC / "panel.tsv")
summary = read_table(BC / "summary.tsv")
cost = read_table(BC / "cost.tsv")
occupancy = read_table(BC / "occupancy.tsv")
agreement = read_table(BC / "agreement.tsv")
phase2 = read_table(PARAMS["phase2"]) if Path(PARAMS["phase2"]).is_file() else None
ceiling = read_table(BC / "ceiling.tsv") if PARAMS.get("has_ceiling") and (BC / "ceiling.tsv").is_file() else None
PREDICTORS = [p for p in CFG["arms"] if p in summary["predictor"].unique().to_list()]
COLOURS = dict(zip(PREDICTORS, ["tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple"]))
ref = summary.filter(pl.col("stratum") == "reference")
bin_chicken = summary.filter(pl.col("stratum") == "bin_chicken")
common = bcmp.common_genomes(ref, PREDICTORS)
common_bc = bcmp.common_genomes(bin_chicken, PREDICTORS) if bin_chicken.height else bin_chicken
print("Run:", PARAMS["label"], "|", ref["genome_acc"].n_unique(), "reference genomes,", bin_chicken["genome_acc"].n_unique(), "Bin Chicken genomes |",
      "predictors:", ", ".join(PREDICTORS), "| BUSCO", ", ".join(sorted(set(summary["busco_version"].drop_nulls().to_list()))))
print("genomes with a (non-failed) result from every predictor:", common["genome_acc"].n_unique(), "reference,", common_bc["genome_acc"].n_unique() if common_bc.height else 0, "Bin Chicken")
""")
md("### Thresholds\n\nEach finding has a *look* and a *bad* value (`nn.Rule`); change a number and the verdicts follow. The decision rule's own thresholds are the `decision:` block of the config.")
code("""
GAIN_MEDIAN = nn.Rule(look=DEC["keep_max_median_gain"] / 2, bad=DEC["keep_max_median_gain"])      # median gain in complete single-copy markers over miniprot
GAIN_PASS = nn.Rule(look=DEC["keep_max_pass_gain_pp"] / 2, bad=DEC["keep_max_pass_gain_pp"])        # pass-rate gain (percentage points)
DUP_RISE = nn.Rule(look=DEC["max_duplicated_pp"] / 2, bad=DEC["max_duplicated_pp"])                # rise of the Duplicated share (percentage points)
FAILED = nn.Rule(look=0.01, bad=0.05)                                                                # share of runs that failed
SAME_LOCUS = nn.Rule(look=0.9, bad=0.7, higher_is_worse=False)                                      # share of markers found by two predictors that sit at the same locus
EXTRAPOLATED = nn.Rule(look=0.05, bad=0.25)                                                          # share of phase-2 genomes larger than anything measured
MIN_GROUP = int(DEC["min_group_genomes"])
FINDINGS = nn.Findings()

def show_all(df, rows=60, width=220):
    with pl.Config() as cfg:
        cfg.set_tbl_cols(-1); cfg.set_tbl_rows(rows); cfg.set_tbl_width_chars(width); cfg.set_fmt_str_lengths(60)
        print(df)

def save_table(df, name):
    df.write_csv(OUT / f"{name}.csv")
    return df

def finish(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / f"{name}.png", dpi=130, bbox_inches="tight")
    fig.savefig(OUT / f"{name}.svg", bbox_inches="tight")
    plt.show()
""")

md("""
## 1. The panel

One genome per family: how many families, from which major groups, how large the genomes are, and which genomes each predictor ran on (an arm can have a size limit,
`max_genome_mb`, when it is too expensive; every comparison below uses only the genomes that ALL predictors have).
""")
code("""
by_group = (panel.group_by("stratum", "major_group").agg(pl.len().alias("genomes"), pl.col("genome_mb").median().alias("median_mb"), pl.col("genome_mb").max().alias("max_mb"))
            .sort("stratum", "genomes", descending=[False, True]))
save_table(by_group, "panel_by_group"); show_all(by_group)
coverage = (summary.group_by("stratum", "predictor").agg(pl.len().alias("genomes_run"), (pl.col("failed") > 0).sum().alias("failed"), pl.col("genome_mb").max().alias("largest_mb"))
            .sort("stratum", "predictor"))
coverage = coverage.join(panel.group_by("stratum").agg(pl.len().alias("panel_genomes")), on="stratum").with_columns((pl.col("genomes_run") / pl.col("panel_genomes")).alias("coverage"))
save_table(coverage, "arm_coverage"); show_all(coverage)

fig, axes = plt.subplots(1, 2, figsize=(13, 3.8))
ref_panel = panel.filter(pl.col("stratum") == "reference")
clades = ref_panel.group_by("clade").len().sort("len", descending=True).head(14)
axes[0].barh(clades["clade"].to_list()[::-1], clades["len"].to_list()[::-1], color="tab:gray")
axes[0].set_xlabel("families (one genome each)"); axes[0].set_title("reference panel by clade")
for stratum, colour in (("reference", "tab:blue"), ("bin_chicken", "tab:red")):
    sizes = panel.filter(pl.col("stratum") == stratum)["genome_mb"].drop_nulls().to_numpy()
    if sizes.size:
        axes[1].hist(np.log10(np.clip(sizes, 1, None)), bins=30, alpha=.6, color=colour, label=f"{stratum} ({sizes.size})")
axes[1].set_xlabel("log10 genome size (Mb)"); axes[1].set_ylabel("genomes"); axes[1].legend(); axes[1].set_title("genome size")
finish(fig, "panel")
failed_share = float((summary["failed"] > 0).mean()) if summary.height else 0.0
FINDINGS.say(FAILED.status(failed_share), f"{nn.pct(failed_share, 1)} of the BUSCO runs failed (recorded as failures, not as zero markers).",
             evidence=f"{int((summary['failed'] > 0).sum())} of {summary.height} runs", action="Look at the failed runs in cost.tsv (error text in their cost.json) before trusting the comparison.")
""")

md("""
## 2. Complete single-copy markers per genome

`single` = Complete and single-copy markers (of 129), `dup` = Duplicated, `frag` = Fragmented. The table shows the median over genomes; the last two rows are
*all genomes (unweighted)* and *groups weighted equally* (mean of the group values), because the panel has many more animals than protists.
""")
code("""
def headline(frame, by="major_group"):
    def aggs():
        return [pl.len().alias("genomes"), pl.col("single").median().alias("single_median"), pl.col("single").mean().alias("single_mean"),
                pl.col("dup").median().alias("dup_median"), pl.col("frag").median().alias("frag_median"), pl.col("missing").median().alias("missing_median"),
                *[(pl.col("single") >= t).mean().alias(f"pass_{t}") for t in THR]]
    g = frame.group_by("predictor", by).agg(aggs()).sort(by, "predictor")
    allrows = frame.group_by("predictor").agg(aggs()).with_columns(pl.lit("ALL genomes (unweighted)").alias(by))
    equal = g.group_by("predictor").agg(pl.col("genomes").sum(), *[pl.col(c).mean() for c in g.columns if c not in ("predictor", by, "genomes")]).with_columns(pl.lit("groups weighted equally").alias(by))
    return pl.concat([g, allrows.select(g.columns), equal.select(g.columns)])

head_major = save_table(headline(common), "headline_by_major_group"); show_all(head_major)
head_clade = save_table(headline(common, "clade"), "headline_by_clade"); show_all(head_clade, rows=120)

groups = common["major_group"].unique().sort().to_list()
fig, axes = plt.subplots(1, len(groups), figsize=(3.2 * len(groups), 3.8), sharey=True, squeeze=False)
for axis, group in zip(axes[0], groups):
    data = [common.filter((pl.col("major_group") == group) & (pl.col("predictor") == p))["single"].to_numpy() for p in PREDICTORS]
    box = axis.boxplot(data, patch_artist=True, widths=.6)
    for patch, p in zip(box["boxes"], PREDICTORS):
        patch.set_facecolor(COLOURS[p])
    axis.set_xticks(range(1, len(PREDICTORS) + 1)); axis.set_xticklabels(PREDICTORS, rotation=30, ha="right")
    axis.set_title(f"{group} (n={len(data[0])})", fontsize=9)
    for t, ls in zip(THR, (":", "--")):
        axis.axhline(t, color="grey", ls=ls, lw=.8)
axes[0][0].set_ylabel("complete single-copy markers")
finish(fig, "single_by_group")
""")

md("""
## 3. Gain over miniprot

Per genome: markers of the predictor minus markers of miniprot (same genome, same BUSCO version); the interval is a bootstrap over genomes. A positive gain means the
predictor finds more usable markers. `pass_gain_pp` = change in the share of genomes with >= the tree threshold, in percentage points.
""")
code("""
rows = []
for p in PREDICTORS:
    if p == BASE:
        continue
    rows += bcmp.paired_gain(common, p, BASE, "single", by="major_group", threshold=THR[0], n_boot=int(CFG["bootstrap"]))
    rows += [{**r, "group": "ALL genomes (unweighted)"} for r in bcmp.paired_gain(common, p, BASE, "single", threshold=THR[0], n_boot=int(CFG["bootstrap"]))]
gain_major = pl.DataFrame(rows) if rows else pl.DataFrame()
if gain_major.height:
    save_table(gain_major, "gain_over_baseline_by_major_group")
    show_all(gain_major.select("group", "predictor", "genomes", "median_gain", "median_lo", "median_hi", "mean_gain", "mean_lo", "mean_hi", "pass_gain_pp", "share_better", "share_worse"))
    clade_rows = [r for p in PREDICTORS if p != BASE for r in bcmp.paired_gain(common, p, BASE, "single", by="clade", threshold=THR[0], n_boot=int(CFG["bootstrap"]))]
    save_table(pl.DataFrame(clade_rows), "gain_over_baseline_by_clade")
    others = [p for p in PREDICTORS if p != BASE]
    labels = gain_major["group"].unique(maintain_order=True).to_list()
    fig, axis = plt.subplots(figsize=(1.6 * len(labels) + 3, 4))
    width = .8 / max(len(others), 1)
    def column(sub, label, key):
        s = sub.filter(pl.col("group") == label)
        return float(s[key][0]) if s.height else 0.0
    for k, p in enumerate(others):
        sub = gain_major.filter(pl.col("predictor") == p)
        med, lo, hi = (np.array([column(sub, l, key) for l in labels]) for key in ("median_gain", "median_lo", "median_hi"))
        axis.bar(np.arange(len(labels)) + k * width, med, width, yerr=[med - lo, hi - med], color=COLOURS[p], label=p, capsize=2)
    axis.axhline(0, color="k", lw=.8); axis.axhline(DEC["keep_max_median_gain"], color="grey", ls="--", lw=.8)
    axis.set_xticks(np.arange(len(labels)) + .4 - width / 2); axis.set_xticklabels(labels, rotation=20, ha="right")
    axis.set_ylabel(f"median gain over {BASE} (markers)"); axis.legend(); axis.set_title("complete single-copy markers: gain over the baseline (95% bootstrap interval)")
    finish(fig, "gain_over_baseline")
    per_group = list(gain_major.filter(pl.col("group") != "ALL genomes (unweighted)").iter_rows(named=True))
    if per_group:
        worst = max(per_group, key=lambda r: r["median_gain"])
        FINDINGS.say(GAIN_MEDIAN.status(worst["median_gain"]), f"The largest median gain over {BASE} is {worst['median_gain']:+.1f} complete single-copy markers ({worst['predictor']} in {worst['group']}, {worst['genomes']} genomes).",
                     evidence=f"median gain {worst['median_gain']:+.1f} [{worst['median_lo']:+.1f}, {worst['median_hi']:+.1f}]", action=f"Above {DEC['keep_max_median_gain']} markers in a group the plan's rule says miniprot is not enough there.")
        passing = max(per_group, key=lambda r: r["pass_gain_pp"])
        FINDINGS.say(GAIN_PASS.status(passing["pass_gain_pp"]), f"The largest pass-rate gain at >= {THR[0]} markers is {passing['pass_gain_pp']:+.1f} percentage points ({passing['predictor']} in {passing['group']}).",
                     evidence=f"pass rate {passing['pass_rate_predictor']:.3f} vs {passing['pass_rate_baseline']:.3f}", action="A gain above the threshold means more genomes would enter the tree with another predictor.")
else:
    print("only one predictor has results: no gains to show")
""")

md("""
## 4. Which genomes pass?

Share of genomes with at least 20 (tree) or 40 (metapackage QC) complete single-copy markers, per predictor and major group, and the Duplicated share (wrong-paralog risk).
""")
code("""
passes = save_table(bcmp.pass_rate(common, THR, "major_group"), "pass_rate_by_major_group"); show_all(passes)
fig, axes = plt.subplots(1, len(THR), figsize=(5.5 * len(THR), 3.6), sharey=True, squeeze=False)
for axis, t in zip(axes[0], THR):
    sub = passes.filter(pl.col("threshold") == t)
    labels = sub["major_group"].unique(maintain_order=True).to_list()
    width = .8 / len(PREDICTORS)
    for k, p in enumerate(PREDICTORS):
        s = sub.filter(pl.col("predictor") == p)
        axis.bar(np.arange(len(labels)) + k * width, [float(s.filter(pl.col("major_group") == l)["pass_rate"][0]) if s.filter(pl.col("major_group") == l).height else 0 for l in labels], width, color=COLOURS[p], label=p)
    axis.set_xticks(np.arange(len(labels)) + .4 - width / 2); axis.set_xticklabels(labels, rotation=20, ha="right"); axis.set_title(f">= {t} complete single-copy markers"); axis.set_ylim(0, 1.02)
axes[0][0].set_ylabel("share of genomes"); axes[0][0].legend(fontsize=8)
finish(fig, "pass_rates")

dup = common.with_columns((pl.col("dup") / pl.col("n_markers")).alias("dup_share")).group_by("predictor").agg(pl.col("dup_share").mean(), pl.col("complete").median().alias("complete_median"))
dup_base = dup.filter(pl.col("predictor") == BASE)
save_table(dup, "duplicated_share"); show_all(dup)
for row in dup.iter_rows(named=True):
    if row["predictor"] == BASE or not dup_base.height:
        continue
    rise = 100 * (row["dup_share"] - float(dup_base["dup_share"][0])); dcomplete = row["complete_median"] - float(dup_base["complete_median"][0])
    FINDINGS.say(DUP_RISE.status(rise), f"`{row['predictor']}`: Duplicated share {rise:+.1f} percentage points relative to {BASE}, median Complete (S+D) {dcomplete:+.1f}.",
                 evidence=f"Duplicated share {100 * row['dup_share']:.1f}%", action="More Duplicated without more Complete means wrong paralogs: the rule excludes such a predictor.")
""")

md("""
## 5. Which markers does each predictor recover, and where?

Share of genomes (per major group) in which each of the 129 markers was found (Complete or Duplicated). Markers are sorted by the baseline's overall occupancy. Markers that one
predictor misses in a clade are information the tree loses.
""")
code("""
occ = occupancy.filter(pl.col("stratum") == "reference")
if occ.height:
    occ_g = occ.group_by("predictor", "busco_id", "major_group").agg(pl.col("found").sum(), pl.col("genomes").sum()).with_columns((pl.col("found") / pl.col("genomes")).alias("share"))
    save_table(occ_g, "occupancy_by_major_group")
    majors = sorted(occ_g["major_group"].unique().to_list())
    order_by = BASE if BASE in PREDICTORS else PREDICTORS[0]
    overall = occ.group_by("busco_id", "predictor").agg(pl.col("found").sum(), pl.col("genomes").sum()).with_columns((pl.col("found") / pl.col("genomes")).alias("share"))
    markers = overall.filter(pl.col("predictor") == order_by).sort("share")["busco_id"].to_list()
    def grid(p):
        s = occ_g.filter(pl.col("predictor") == p)
        return np.array([[float(s.filter((pl.col("busco_id") == m) & (pl.col("major_group") == g))["share"].mean() or 0) for g in majors] for m in markers])
    grids = {p: grid(p) for p in PREDICTORS}
    fig, axes = plt.subplots(1, len(PREDICTORS), figsize=(2.6 * len(PREDICTORS) + 1, max(4, 0.11 * len(markers) + 1)), sharey=True, squeeze=False)
    for axis, p in zip(axes[0], PREDICTORS):
        image = axis.imshow(grids[p], aspect="auto", cmap="viridis", vmin=0, vmax=1)
        axis.set_xticks(range(len(majors))); axis.set_xticklabels(majors, rotation=60, ha="right", fontsize=7); axis.set_title(p, fontsize=9)
    axes[0][0].set_yticks(range(0, len(markers), 10)); axes[0][0].set_yticklabels([markers[i] for i in range(0, len(markers), 10)], fontsize=6)
    plt.colorbar(image, ax=axes[0].tolist(), label="share of genomes with the marker", shrink=.6)
    finish(fig, "occupancy_heatmap")
    if BASE in PREDICTORS:
        tbl = []
        for p in PREDICTORS:
            if p == BASE:
                continue
            diff = grids[p] - grids[BASE]
            tbl.append({"predictor": p, "markers_more_common_by_10pp": int((diff.max(axis=1) >= .1).sum()), "markers_less_common_by_10pp": int((diff.min(axis=1) <= -.1).sum()),
                        "markers_never_found_by_predictor": int((grids[p].max(axis=1) == 0).sum()), "markers_never_found_by_baseline": int((grids[BASE].max(axis=1) == 0).sum())})
        if tbl:
            save_table(pl.DataFrame(tbl), "occupancy_differences"); show_all(pl.DataFrame(tbl))
else:
    print("no occupancy table")
""")

md("""
## 6. Do the predictors agree?

For every genome and pair of predictors, the markers found by both are at the **same locus** (>= half of the shorter locus shared) or at different loci; the rest are found
by only one. For same-locus markers the proteins are compared by shared 4-mers (`median_similarity`; ~1 = the same protein, lower = a different gene model).
""")
code("""
if agreement.height:
    agr = agreement.group_by("predictor_a", "predictor_b").agg(*[pl.col(c).sum() for c in ("both_same", "both_diff", "only_a", "only_b", "neither", "same_locus_proteins", "same_locus_similar")],
                                                              pl.col("median_similarity").median()).with_columns(
        (pl.col("both_same") / (pl.col("both_same") + pl.col("both_diff"))).alias("same_locus_share"), (pl.col("same_locus_similar") / pl.col("same_locus_proteins")).alias("similar_protein_share"))
    save_table(agr, "agreement_pairs"); show_all(agr)
    save_table(agreement.group_by("predictor_a", "predictor_b", "major_group").agg(*[pl.col(c).sum() for c in ("both_same", "both_diff", "only_a", "only_b")]), "agreement_by_major_group")
    fig, axis = plt.subplots(figsize=(9, 0.9 * agr.height + 1.6))
    left = np.zeros(agr.height); labels = [f"{a} vs {b}" for a, b in zip(agr["predictor_a"], agr["predictor_b"])]
    total = np.maximum((agr["both_same"] + agr["both_diff"] + agr["only_a"] + agr["only_b"] + agr["neither"]).to_numpy(), 1)
    for col, colour in (("both_same", "tab:green"), ("both_diff", "tab:olive"), ("only_a", "tab:blue"), ("only_b", "tab:orange"), ("neither", "lightgrey")):
        vals = agr[col].to_numpy() / total
        axis.barh(labels, vals, left=left, color=colour, label=col); left += vals
    axis.set_xlabel("share of genome x marker combinations"); axis.legend(fontsize=7, ncol=5, loc="upper center", bbox_to_anchor=(.5, -.2)); axis.set_title("agreement between predictors")
    finish(fig, "agreement")
    worst = agr.sort("same_locus_share").row(0, named=True)
    FINDINGS.say(SAME_LOCUS.status(worst["same_locus_share"]), f"Where two predictors both find a marker they put it at the same locus {nn.pct(worst['same_locus_share'], 1)} of the time at worst ({worst['predictor_a']} vs {worst['predictor_b']}).",
                 evidence=f"{int(worst['both_same'])} same locus, {int(worst['both_diff'])} different locus", action="A low share means one predictor often picks a paralog or a pseudogene: check which one against the ceiling.")
else:
    print("no agreement table")
""")

md("""
## 7. Ceiling: BUSCO on the published proteome

For genomes with a published proteome, BUSCO was also run on the proteome (`-m proteins`). That is not truth (the annotation is another pipeline's output, often with RNA-seq), but it
says how many markers exist to be found. Per predictor: of the markers the proteome has as Complete single-copy, how many does the predictor find with the **same protein**, with a
different protein, or not at all; `extra` = found by the predictor but not Complete in the proteome (a gene the annotation lacks, or a wrong call).
""")
code("""
if ceiling is not None and ceiling.height:
    cc = ceiling.group_by("predictor").agg(pl.len().alias("genomes"), *[pl.col(c).sum() for c in ("ceiling_single", "agree", "found_other_protein", "missed", "extra")]).with_columns(
        (pl.col("agree") / pl.col("ceiling_single")).alias("agree_share"), (pl.col("missed") / pl.col("ceiling_single")).alias("missed_share"), (pl.col("found_other_protein") / pl.col("ceiling_single")).alias("other_share"))
    save_table(cc, "ceiling_by_predictor"); show_all(cc)
    save_table(ceiling.group_by("predictor", "major_group").agg(pl.len().alias("genomes"), pl.col("ceiling_single").sum(), pl.col("agree").sum(), pl.col("missed").sum(), pl.col("extra").sum()), "ceiling_by_major_group")
    fig, axis = plt.subplots(figsize=(7, 3))
    left = np.zeros(cc.height)
    for col, colour in (("agree_share", "tab:green"), ("other_share", "tab:olive"), ("missed_share", "tab:red")):
        axis.barh(cc["predictor"].to_list(), cc[col].to_numpy(), left=left, color=colour, label=col.replace("_share", "")); left += cc[col].to_numpy()
    axis.set_xlabel("share of the proteome's Complete single-copy markers"); axis.legend(fontsize=8)
    finish(fig, "ceiling")
    best = cc.sort("agree_share", descending=True).row(0, named=True)
    FINDINGS.say(nn.OK, f"Against the published proteomes ({int(cc['genomes'].max())} genomes) `{best['predictor']}` recovers the most markers with the same protein ({nn.pct(best['agree_share'], 1)} of the proteome's markers).",
                 evidence=f"agree {nn.pct(best['agree_share'], 1)}, missed {nn.pct(best['missed_share'], 1)}")
else:
    print("no ceiling results (run the proteome step of RUNBOOK 3h and rerun this notebook with --config busco_ceiling=true)")
""")

md("""
## 8. Cost, and what phase 2 would need

Each run records wall time, CPU time (all processes), and peak memory (summed resident set of the process tree: an upper bound). A line `cost = a + b x genome size` is fitted per predictor
and applied to the genomes phase 2 still has to run (`phase2_genomes.tsv`: the manifest without TSA, minus the genomes that already have a result). **Read the projection with its
`extrapolated` column**: phase 2 contains genomes far larger than the panel's measured ones for some predictors. The projection that feeds the decision rule is for the genomes in the scope of the test (no animals and land plants, when the panel excludes them); the table for all genomes follows it.
""")
code("""
cost_rows = [r for r in cost.iter_rows(named=True) if r["predictor"] in PREDICTORS and r["ok"] == 1]
if cost_rows:
    fig, axes = plt.subplots(1, 3, figsize=(15, 3.8))
    for p in PREDICTORS:
        rows_p = [r for r in cost_rows if r["predictor"] == p]
        x = np.array([r["input_mb"] for r in rows_p])
        for axis, key, scale in ((axes[0], "cpu_s", 3600.0), (axes[1], "wall_s", 3600.0), (axes[2], "peak_tree_rss_mb", 1000.0)):
            axis.scatter(x, np.array([r[key] for r in rows_p]) / scale, s=14, color=COLOURS[p], label=p)
    for axis, label in zip(axes, ("CPU hours", "wall hours", "peak memory (GB)")):
        axis.set_xscale("log"); axis.set_yscale("log"); axis.set_xlabel("genome size (Mb)"); axis.set_ylabel(label)
    axes[0].legend(fontsize=8); axes[0].set_title("cost per genome")
    finish(fig, "cost_vs_size")
projections = {}
if phase2 is not None and phase2.height:
    todo = phase2.filter(pl.col("done") == 0).filter(pl.col("genome_mb") > 0)
    SKIP = set(PARAMS.get("skip_phyla", []))
    in_scope = todo.filter(~pl.col("phylum").is_in(list(SKIP))) if SKIP and "phylum" in todo.columns else todo
    print(f"phase 2: {todo.height:,} genomes to run ({todo['genome_mb'].sum() / 1e6:.1f} Tb); in the scope of this test (no animals and land plants): {in_scope.height:,} genomes ({in_scope['genome_mb'].sum() / 1e6:.2f} Tb)")
    everything = {}
    for p in PREDICTORS:
        proj = bcmp.project_phase2(cost_rows, in_scope["genome_mb"].to_list(), p, max_hours=float(CFG["max_hours"]))
        if proj:
            projections[p] = proj
        proj_all = bcmp.project_phase2(cost_rows, todo["genome_mb"].to_list(), p, max_hours=float(CFG["max_hours"]))
        if proj_all:
            everything[p] = proj_all
    if projections:
        proj_table = save_table(pl.DataFrame(list(projections.values())), "phase2_projection")
        show_all(proj_table.select("predictor", "measured_genomes", "max_measured_mb", "genomes", "cpu_hours", "longest_job_hours", "jobs_over_cap", "max_mem_gb", "extrapolated"))
        if SKIP:
            print("for comparison, ALL phase-2 genomes including animals and land plants (the panel does not measure them, so this is an extrapolation):")
            all_table = save_table(pl.DataFrame(list(everything.values())), "phase2_projection_all_genomes")
            show_all(all_table.select("predictor", "genomes", "cpu_hours", "longest_job_hours", "jobs_over_cap", "max_mem_gb", "extrapolated"))
        for p, proj in projections.items():
            FINDINGS.say(EXTRAPOLATED.status(proj["extrapolated"]),
                         f"Phase 2 with `{p}` is projected at {proj['cpu_hours']:,.0f} CPU-hours for {proj['genomes']:,} genomes (longest job {proj['longest_job_hours']:.1f} h, {proj['jobs_over_cap']} above the {CFG['max_hours']} h queue cap); "
                         f"{nn.pct(proj['extrapolated'], 0)} of those genomes are larger than anything measured.", evidence=f"fit from {proj['measured_genomes']} measured runs",
                         action="Where the share extrapolated is large, measure a few larger genomes before trusting the projection.")
else:
    print("no phase2_genomes.tsv: no projection")
""")

md("""
## 9. The Bin Chicken genomes

The novel genomes the tree is about: small genomes (MAGs) of unknown taxonomy. The same metrics, and the predictors' markers side by side.
""")
code("""
if bin_chicken.height:
    bc_head = save_table(bin_chicken.group_by("predictor").agg(pl.len().alias("genomes"), pl.col("single").median().alias("single_median"), pl.col("single").mean().alias("single_mean"), pl.col("dup").median().alias("dup_median"),
                                                               *[(pl.col("single") >= t).mean().alias(f"pass_{t}") for t in THR]).sort("predictor"), "bin_chicken_headline")
    show_all(bc_head)
    bc_gain = [r for p in PREDICTORS if p != BASE for r in bcmp.paired_gain(common_bc, p, BASE, "single", threshold=THR[0], n_boot=int(CFG["bootstrap"]))]
    if bc_gain:
        save_table(pl.DataFrame(bc_gain), "bin_chicken_gain")
        show_all(pl.DataFrame(bc_gain).select("predictor", "genomes", "median_gain", "median_lo", "median_hi", "pass_gain_pp", "share_better", "share_worse"))
        top = max(bc_gain, key=lambda r: r["median_gain"])
        FINDINGS.say(GAIN_MEDIAN.status(top["median_gain"]), f"In the Bin Chicken genomes the largest median gain over {BASE} is {top['median_gain']:+.1f} markers ({top['predictor']}, {top['genomes']} genomes; pass-rate {top['pass_gain_pp']:+.1f} pp).",
                     evidence=f"median gain {top['median_gain']:+.1f} [{top['median_lo']:+.1f}, {top['median_hi']:+.1f}]", action="These are the genomes the figures depend on: a gain here weighs more than in the reference panel.")
    wide = common_bc.pivot(on="predictor", index="genome_acc", values="single").join(panel.select("genome_acc", "genome_mb"), on="genome_acc").sort("genome_mb")
    if wide.height:
        save_table(wide, "bin_chicken_single_by_genome")
        fig, axis = plt.subplots(figsize=(max(6, 0.35 * wide.height + 2), 3.6))
        x = np.arange(wide.height); width = .8 / len(PREDICTORS)
        for k, p in enumerate(PREDICTORS):
            axis.bar(x + k * width, wide[p].to_numpy(), width, color=COLOURS[p], label=p)
        axis.set_xticks(x + .4 - width / 2); axis.set_xticklabels([f"{g[:14]} ({m:.0f} Mb)" for g, m in zip(wide["genome_acc"], wide["genome_mb"])], rotation=70, ha="right", fontsize=6)
        axis.set_ylabel("complete single-copy markers"); axis.legend(fontsize=8)
        finish(fig, "bin_chicken_markers")
    bcm = occupancy.filter(pl.col("stratum") == "bin_chicken")
    if bcm.height:
        found_any = bcm.filter(pl.col("found") > 0).group_by("predictor").agg(pl.col("busco_id").n_unique().alias("markers_found_in_any_genome"))
        save_table(found_any, "bin_chicken_markers_found"); show_all(found_any)
else:
    print("no Bin Chicken genomes in this run")
""")

md("""
## 10. The decision rule

Proposed in the plan (section 2.4) and confirmed by the user BEFORE the full run, so it is not tuned on the results. One predictor for all genomes (mixing predictors across clades would bias the
concatenated alignment). (1) **Keep miniprot** if no other predictor gains more than `keep_max_median_gain` complete single-copy markers (median) or `keep_max_pass_gain_pp` percentage points of
pass rate at >= `pass_thresholds[0]` in any group with >= `min_group_genomes` genomes, nor in the Bin Chicken genomes. (2) Otherwise the predictor with the highest median of complete single-copy
markers whose projected phase-2 cost fits `budget_cpu_hours` (and the queue cap); if the best is too expensive the verdict says so and gives the numbers. (3) A predictor that raises the
Duplicated share by more than `max_duplicated_pp` without raising Complete is not chosen. (4) Optional tie-break if results are close: the `family5` tree with two predictors.
""")
code("""
verdict = bcmp.decide(ref, CFG, BASE, projections=projections, bin_chicken=bin_chicken if bin_chicken.height else None)
nn.show(f"**Verdict: `{verdict['verdict']}`**" + (f" -> `{verdict['chosen']}`" if verdict["chosen"] else "") + "\\n\\n" + "\\n".join(f"- {r}" for r in verdict["reasons"]))
if verdict["ranking"]:
    show_all(pl.DataFrame(verdict["ranking"]))
    save_table(pl.DataFrame(verdict["ranking"]), "decision_ranking")
if verdict["groups"]:
    save_table(pl.DataFrame(verdict["groups"]).select("group", "predictor", "genomes", "group_genomes", "counts", "median_gain", "pass_gain_pp", "exceeds"), "decision_groups")
for name, why in verdict["excluded"].items():
    nn.show(f"- `{name}` is excluded: {why}")
status = {"keep_miniprot": nn.OK, "switch": nn.LOOK, "over_budget": nn.BAD, "undecided": nn.LOOK}[verdict["verdict"]]
FINDINGS.say(status, "Decision rule: " + {"keep_miniprot": "keep miniprot, no rerun of the 9,830 existing results.", "switch": f"switch to `{verdict['chosen']}` (rerun of the existing results and phase 2 with it).",
                                          "over_budget": "the best predictor does not fit the compute budget: the choice is the user's.", "undecided": "not decidable from this run."}[verdict["verdict"]],
             evidence="; ".join(verdict["reasons"])[:300], action="The user confirms the verdict (MEMORY.md); then phase 2 starts with the chosen predictor." if verdict["verdict"] != "undecided" else "Run the missing arms.")
""")

md("""
## 11. Limitations

* One genome per family is a sample of the tree's clades, not of its genomes: families with many assemblies (mostly animals) count once. Per-group and group-equal numbers are shown for that reason.
* Families whose assemblies are all fragmented (contig N50 below the panel's `min_contig_n50`) are not in the reference stratum; the Bin Chicken genomes (small, fragmented MAGs) are the check for that regime.
* Augustus needs a starting species model; here the closest available one per clade (`augustus_species` in the config; unknown clades, including every Bin Chicken genome, get the `default` model). A
  predictor that needs the clade to be known is a handicap for novel genomes; BUSCO's own default (`fly`) found far fewer markers on the one genome tried (stage 0).
* The ceiling is BUSCO on a published proteome, not truth: those annotations are pipeline output and may have used RNA-seq or protein evidence of the same species.
* The k-mer similarity is a proxy for protein identity, not an alignment. Peak memory is the sum of resident sets of the process tree (an upper bound).
* Cost lines are fitted on the genomes measured; phase 2 genomes beyond the measured sizes are extrapolated (see `extrapolated`).
""")
md("## Key findings", tags=["findings-top"])
code("""
nn.show(FINDINGS.verdict() + "\\n\\n" + FINDINGS.bullets() + "\\n\\n*Generated from this run's numbers; the thresholds are in section 0. Details and figures follow.*")
pl.DataFrame(FINDINGS.table()).write_csv(OUT / "findings.csv")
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
    out = Path(__file__).resolve().parent / "busco_predictor.ipynb"
    out.write_text(json.dumps(notebook(), indent=1, ensure_ascii=False) + "\n")
    print(f"wrote {out} ({len(CELLS)} cells)")
