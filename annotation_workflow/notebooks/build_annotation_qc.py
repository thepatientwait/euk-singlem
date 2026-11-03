#!/usr/bin/env python3
"""Build notebooks/annotation_qc.ipynb (the template; the Snakemake rule executes a copy and writes it to notebooks/rendered/).

    python notebooks/build_annotation_qc.py          (from annotation_workflow/)

Edit the cells here, not the .ipynb. Question the notebook answers: **do the BUSCO set and the OrthoDB set cover our genomes well
enough, and how many markers of the OrthoDB set do we need so that (nearly) every genome carries about the target number?**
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
# Annotation QC: BUSCO set against OrthoDB set

Every genome of the annotation list (`genomes.tsv`) was searched for two marker sets:

* **BUSCO**: the 129 `eukaryota_odb12` genes (run by the metapackage / tree workflows);
* **OrthoDB**: a few thousand OGs that are widespread and single-copy *within a clade* (found from OrthoDB's own tables, see
  `og_candidates.py`), each searched with reference proteins of its clade (`orthodb_place.py`, miniprot). Which OGs a genome is searched
  for depends on its **refset** (a clade group); `other` genomes (unknown or unlisted phylum) get the candidates of every clade.

The questions: **(1)** how complete is each genome for each set, **(2)** which markers are nearly universal in our genomes,
**(3)** how many markers of the OrthoDB set (in greedy order, `select_markers.py`) are needed for most genomes to carry the target number.
The *Key findings* cell near the top is generated from this run's numbers; thresholds are in section 0.
""")

md("## 0. Setup\n\nParameters come from the JSON file named by `NB_PARAMS`, written by the Snakemake rule.")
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

ANN = Path(PARAMS["annotation_dir"])
OUT = Path(PARAMS["out_dir"])            # tables and PNG copies of the figures
OUT.mkdir(parents=True, exist_ok=True)
TARGET = int(PARAMS["target_per_genome"])
EXPORT = int(PARAMS["export_markers"])
print("Run     :", PARAMS["label"])
print("Folder  :", ANN)
print("Target  :", TARGET, "markers per genome; export list:", EXPORT, "markers")
""")
md("### Thresholds\n\nWhat counts as a problem. Each rule has a *look* value (worth a look) and a *bad* value (a problem); change a number and every verdict follows.")
code("""
ORTHODB_COMPLETE = nn.Rule(look=0.85, bad=0.60, higher_is_worse=False)   # median share of searched markers found Complete, per refset
NO_RESULT = nn.Rule(look=0.01, bad=0.05)                                 # share of genomes without an OrthoDB result (a failed placement)
POOR_GENOME = 0.50                                                       # a genome with a Complete share below this is poorly covered
POOR_SHARE = nn.Rule(look=0.05, bad=0.20)                                # share of poorly covered genomes
AT_TARGET = nn.Rule(look=0.95, bad=0.80, higher_is_worse=False)         # share of reachable genomes (those with >= TARGET candidate markers at all) at target with EXPORT markers
BUSCO_GAP = 0.30                                                         # genomes where BUSCO and OrthoDB shares differ by more than this
GAP_SHARE = nn.Rule(look=0.05, bad=0.15)
FINDINGS = nn.Findings()

def show_all(df, width=200):
    with pl.Config() as cfg:
        cfg.set_tbl_cols(-1); cfg.set_tbl_rows(-1); cfg.set_tbl_width_chars(width); cfg.set_fmt_str_lengths(width)
        print(df)

def finish(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / f"{name}.png", dpi=130, bbox_inches="tight")
    plt.show()
""")

md("""
## 1. Completeness per genome

`stats` has one row per genome: for each set, how many markers were searched (`*_n`) and found Complete / Duplicated / Fragmented / Missing.
The **Complete share** is `complete / n`. A genome without a result for a set has an empty `n` (a run that failed or has not finished).
For BUSCO, `n` is 129; for OrthoDB it is the number of reference OGs of the genome's refset, so shares (not counts) are compared.
""")
code("""
raw = pl.read_csv(ANN / "qc" / "genome_stats.tsv", separator="\\t", infer_schema_length=0)
stats = raw.with_columns(pl.col(c).cast(pl.Float64, strict=False) for c in raw.columns if c.startswith(("busco_", "orthodb_")))
for kind in ("busco", "orthodb"):
    n = pl.col(f"{kind}_n")
    stats = stats.with_columns(
        pl.when(n > 0).then(pl.col(f"{kind}_complete") / n).otherwise(None).alias(f"{kind}_share"),
        pl.when(n > 0).then(pl.col(f"{kind}_duplicated") / n).otherwise(None).alias(f"{kind}_dup_share"))
stats.write_csv(OUT / "genome_stats_with_shares.tsv", separator="\\t")
print(f"{stats.height:,} genomes;",
      f"BUSCO result for {stats['busco_n'].drop_nulls().len():,}, OrthoDB result for {stats['orthodb_n'].drop_nulls().len():,}")

by_group = (stats.group_by("group").agg(
    pl.len().alias("genomes"),
    pl.col("busco_share").median().alias("busco_median"), pl.col("orthodb_share").median().alias("orthodb_median"),
    pl.col("busco_n").is_null().sum().alias("busco_no_result"), pl.col("orthodb_n").is_null().sum().alias("orthodb_no_result"))
    .sort("group"))
show_all(by_group)
by_group.write_csv(OUT / "completeness_by_group.tsv", separator="\\t")
""")
code("""
groups = sorted(stats["group"].unique().to_list())
fig, axes = plt.subplots(1, 2, figsize=(14, 4.2))
for g, colour in zip(groups, plt.cm.tab10.colors):
    sub = stats.filter((pl.col("group") == g) & pl.col("busco_share").is_not_null() & pl.col("orthodb_share").is_not_null())
    axes[0].scatter(sub["busco_share"], sub["orthodb_share"], s=10, alpha=0.6, color=colour, label=f"{g} ({sub.height})")
axes[0].plot([0, 1], [0, 1], color="grey", lw=0.8, ls="--")
axes[0].set_xlabel("BUSCO: Complete share of the 129 genes"); axes[0].set_ylabel("OrthoDB: Complete share of the searched OGs")
axes[0].set_title("each dot is a genome (above the line: OrthoDB set covers it better)"); axes[0].legend(fontsize=7)
for g, colour in zip(groups, plt.cm.tab10.colors):
    vals = stats.filter(pl.col("group") == g)["orthodb_share"].drop_nulls().to_list()
    if vals:
        axes[1].hist(vals, bins=np.linspace(0, 1, 26), histtype="step", lw=1.5, color=colour, label=g)
axes[1].set_xlabel("OrthoDB Complete share"); axes[1].set_ylabel("genomes"); axes[1].set_title("OrthoDB set, per group"); axes[1].legend(fontsize=7)
finish(fig, "completeness_scatter")

orth_present = stats.filter(pl.col("orthodb_share").is_not_null())
med_by_refset = {r: float(v) for r, v in orth_present.group_by("refset").agg(pl.col("orthodb_share").median()).iter_rows()}
no_result = float(stats["orthodb_n"].is_null().mean()) if stats.height else 0.0
poor = float((orth_present["orthodb_share"] < POOR_GENOME).mean()) if orth_present.height else 0.0
s1, t1 = nn.across(ORTHODB_COMPLETE, med_by_refset, nn.pct) if med_by_refset else (nn.LOOK, "n/a")
FINDINGS.say(s1, f"The median genome has {t1} of its searched OrthoDB markers Complete (lowest and highest refset).",
             evidence=f"median Complete share per refset {t1}",
             action="A low refset means the reference proteins fit its genomes badly: add clades to config/clades.tsv or raise refs_per_clade.")
FINDINGS.say(NO_RESULT.status(no_result), f"{nn.pct(no_result, 1)} of genomes have no OrthoDB result.",
             evidence=f"{int(stats['orthodb_n'].is_null().sum())} of {stats.height}",
             action="Look at the logs of the failed orthodb_place jobs (logs/orthodb_place/<group>/<acc>.log).")
FINDINGS.say(POOR_SHARE.status(poor), f"{nn.pct(poor, 1)} of genomes with a result have a Complete share below {nn.pct(POOR_GENOME)}.",
             evidence=f"share below {POOR_GENOME}: {nn.pct(poor, 1)}",
             action="Compare with BUSCO (section 4): a fragmentary assembly is poor in both sets, a poor refset in OrthoDB only.")
""")

md("""
## 2. Duplication and fragmentation

A marker found in several places (Duplicated) is not usable as a single-copy marker for that genome; a high share points at a polyploid or
contaminated assembly, or at OGs that are not single-copy in this clade after all. Fragmented markers are partial hits (broken gene or assembly).
""")
code("""
cols = ["busco_dup_share", "orthodb_dup_share"]
dup = (stats.group_by("group").agg(pl.col(c).median() for c in cols).sort("group"))
frag = (stats.with_columns((pl.col("orthodb_fragmented") / pl.col("orthodb_n")).alias("orthodb_frag_share"),
                           (pl.col("busco_fragmented") / pl.col("busco_n")).alias("busco_frag_share"))
        .group_by("group").agg(pl.col("busco_frag_share").median(), pl.col("orthodb_frag_share").median()).sort("group"))
show_all(dup.join(frag, on="group"))
fig, axis = plt.subplots(figsize=(8, 3.6))
x = np.arange(len(groups)); w = 0.38
axis.bar(x - w / 2, [dup.filter(pl.col("group") == g)["busco_dup_share"][0] or 0 for g in groups], w, label="BUSCO")
axis.bar(x + w / 2, [dup.filter(pl.col("group") == g)["orthodb_dup_share"][0] or 0 for g in groups], w, label="OrthoDB")
axis.set_xticks(x); axis.set_xticklabels(groups); axis.set_ylabel("median Duplicated share"); axis.legend()
axis.set_title("duplicated markers per genome")
finish(fig, "duplication")
""")

md("""
## 3. Which markers are nearly universal in our genomes?

Prevalence = the share of the genomes a marker was **searched in** that carry it **Complete** (single copy). BUSCO genes are searched in every genome;
an OrthoDB marker only in the genomes of the refsets that contain its clade, so each marker has its own denominator (`marker_stats_*.tsv`).
Markers with a high prevalence are the most useful; the greedy order (section 5) also looks for markers that cover the genomes the others miss.
""")
code("""
mstats = {k: pl.read_csv(ANN / "qc" / f"marker_stats_{k}.tsv", separator="\\t").with_columns(
    (pl.col("complete") / pl.col("searched")).alias("prevalence")).sort("prevalence", descending=True) for k in ("busco", "orthodb")}
for k, m in mstats.items():
    print(f"{k:8} {m.height:6,} markers searched; prevalence >= 90%: {int((m['prevalence'] >= 0.9).sum()):5,}; >= 50%: {int((m['prevalence'] >= 0.5).sum()):5,}; "
          f"never Complete: {int((m['complete'] == 0).sum()):5,}")
    m.write_csv(OUT / f"marker_prevalence_{k}.tsv", separator="\\t")
fig, axis = plt.subplots(figsize=(8, 3.8))
for k, colour in zip(("busco", "orthodb"), ("C0", "C1")):
    m = mstats[k]
    axis.plot(np.arange(1, m.height + 1), m["prevalence"].to_numpy(), color=colour, label=f"{k} ({m.height:,} markers)")
axis.set_xscale("log"); axis.set_xlabel("markers, most prevalent first"); axis.set_ylabel("share of searched genomes with the marker Complete")
axis.set_title("marker prevalence"); axis.legend()
finish(fig, "prevalence")
show_all(mstats["orthodb"].head(15))
""")

md("""
## 4. Where do the two sets disagree?

A genome that is well covered by one set and poorly by the other is either a bad fit of the reference proteins (OrthoDB poor, BUSCO fine) or a
genome the BUSCO lineage describes badly (BUSCO poor, OrthoDB fine). The table lists the largest gaps.
""")
code("""
both = stats.filter(pl.col("busco_share").is_not_null() & pl.col("orthodb_share").is_not_null()).with_columns(
    (pl.col("orthodb_share") - pl.col("busco_share")).alias("gap"))
disagree = both.filter(pl.col("gap").abs() > BUSCO_GAP).sort("gap")
cols_show = ["group", "genome_acc", "phylum", "refset", "busco_share", "orthodb_share", "gap"]
show_all(pl.concat([disagree.head(10), disagree.tail(10)]).unique().select(cols_show).sort("gap") if disagree.height else disagree.select(cols_show))
disagree.write_csv(OUT / "set_disagreement.tsv", separator="\\t")
gap_share = disagree.height / both.height if both.height else 0.0
FINDINGS.say(GAP_SHARE.status(gap_share), f"{nn.pct(gap_share, 1)} of genomes differ by more than {nn.pct(BUSCO_GAP)} between the two sets "
             f"({int((disagree['gap'] > 0).sum())} better covered by OrthoDB, {int((disagree['gap'] < 0).sum())} by BUSCO).",
             evidence=f"{disagree.height} of {both.height}",
             action="Genomes better covered by BUSCO point at refsets whose references fit badly; check their `refset` column in set_disagreement.tsv.")
""")

md("""
## 5. How many markers are needed?

`select_markers.py` orders the OrthoDB candidates greedily: each next marker is the one carried (Complete) by the most genomes that still lack the
target number of markers, clade weights equalised by `alpha`. So the first N markers of the order are the best N, and the curve below shows what N buys:
the share of genomes carrying at least the target number (dotted: only the *reachable* genomes, those that carry that many candidates at all; the others cannot be
satisfied by any selection), and the mean number of markers per genome. The BUSCO order is the same procedure on the 129 BUSCO genes (target capped at 100), for comparison.
""")
code("""
orders = {k: pl.read_csv(ANN / "selection" / f"{k}_order.tsv", separator="\\t") for k in ("orthodb", "busco")}
fig, axes = plt.subplots(1, 2, figsize=(14, 4))
for k, colour in zip(orders, ("C1", "C0")):
    o = orders[k]
    axes[0].plot(o["rank"], o["at_target_fraction"], color=colour, label=f"{k}: all genomes")
    axes[0].plot(o["rank"], o["at_target_of_reachable"], color=colour, ls=":", label=f"{k}: reachable genomes")
    axes[1].plot(o["rank"], o["mean_markers_per_genome"], color=colour, label=k)
axes[0].axvline(EXPORT, color="grey", ls="--", lw=0.8)
axes[0].set_xlabel("markers (greedy order)"); axes[0].set_ylabel("share of genomes at target"); axes[0].set_title(f"genomes carrying >= target markers (OrthoDB target {TARGET})")
axes[1].set_xlabel("markers (greedy order)"); axes[1].set_ylabel("mean markers per genome"); axes[1].set_title("average markers per genome")
axes[0].legend()
finish(fig, "greedy_curves")

o = orders["orthodb"]
need = {}
for frac in (0.5, 0.8, 0.9, 0.95, 0.99):
    hit = o.filter(pl.col("at_target_of_reachable") >= frac)
    need[frac] = int(hit["rank"][0]) if hit.height else None
needs = {f: (str(n) if n else f"more than the {o.height} selected") for f, n in need.items()}
print("OrthoDB markers needed for a share of the reachable genomes to reach the target:", need)
clade_cols = [c for c in o.columns if c.startswith("clade:")]
at_export = o.filter(pl.col("rank") <= EXPORT).tail(1)
per_clade = {c[6:]: float(at_export[c][0]) for c in clade_cols} if at_export.height else {}
show_all(pl.DataFrame({"clade (refset)": list(per_clade), f"share at target with {EXPORT} markers": list(per_clade.values())}))
if clade_cols:
    fig, axis = plt.subplots(figsize=(9, 4))
    for c in clade_cols:
        axis.plot(o["rank"], o[c], label=c[6:])
    axis.axvline(EXPORT, color="grey", ls="--", lw=0.8); axis.set_xlabel("markers (greedy order)"); axis.set_ylabel("share of the clade's genomes at target")
    axis.set_title("coverage per clade"); axis.legend(fontsize=7, ncol=2)
    finish(fig, "greedy_per_clade")
final = float(at_export["at_target_of_reachable"][0]) if at_export.height else 0.0
final_all = float(at_export["at_target_fraction"][0]) if at_export.height else 0.0
FINDINGS.say(AT_TARGET.status(final), f"With the first {EXPORT} OrthoDB markers {nn.pct(final, 1)} of the genomes that can reach the target carry at least {TARGET} of them "
             f"({nn.pct(final_all, 1)} of all genomes); 90% of the reachable genomes need {needs[0.9]} markers, 99% need {needs[0.99]}.",
             evidence=f"at {EXPORT} markers: {nn.pct(final, 1)} of reachable, {nn.pct(final_all, 1)} of all",
             action="Raise export_markers (or markers.per_clade for more candidates) if the share is low; the cost is more packages in the metapackage.")
""")

md("## 6. Summary and what to do next")
code("""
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
    out = Path(__file__).resolve().parent / "annotation_qc.ipynb"
    out.write_text(json.dumps(notebook(), indent=1, ensure_ascii=False) + "\n")
    print(f"wrote {out} ({len(CELLS)} cells)")
