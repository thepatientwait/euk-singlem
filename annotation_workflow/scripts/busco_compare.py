#!/usr/bin/env python3
"""Tables and metrics of the BUSCO predictor head-to-head (rules/busco_compare.smk; plan: PLAN_busco_predictor.md).

Command line (the rules call these):

    busco_compare.py collect  --panel panel.tsv --runs RUNS_DIR --predictors miniprot metaeuk augustus --out-dir DIR
    busco_compare.py compare  --panel panel.tsv --runs RUNS_DIR --predictors ... --markers DIR/markers_long.tsv --out-dir DIR [--ceiling-dir CEIL --min-similarity 0.5]
    busco_compare.py report   --panel panel.tsv --runs RUNS_DIR --predictors ... [--limit augustus=500 ...]
    busco_compare.py phase2   --manifest genomes_to_process.paths --root metapackage_workflow --stats genome_assembly_stats.tsv [--taxonomy taxonomy_mapping.tsv] --out phase2_genomes.tsv

``collect`` writes ``summary.tsv`` (one row per genome x predictor: BUSCO status counts, usable markers, failure flag, cost), ``markers_long.tsv`` (one row per genome,
predictor and BUSCO gene: status and locus) and ``cost.tsv`` (the ``cost.json`` of every run). ``compare`` adds ``agreement.tsv`` and ``occupancy.tsv`` (and ``ceiling.tsv``).

The functions below are pure (tables in, tables out) and are used by the notebook:

* counts: ``single`` = Complete and single-copy (BUSCO's S), ``dup`` = Duplicated (D), ``complete`` = S + D (BUSCO's C), ``usable`` = distinct genes that are S or D (what the
  pipeline's QC counts with ``use_multi_copy``), ``frag``, ``missing``. The tree's ``single`` variant uses the S genes only, so ``single`` is the headline number.
* ``pass_rate``: share of genomes with at least ``threshold`` markers (the plan says ">= 20"; the pipeline's QC itself requires more than the threshold).
* ``paired_gain``: difference to the baseline predictor on the SAME genomes, with a bootstrap interval over genomes.
* ``agreement_counts`` / ``locus_overlap``: do two predictors put a marker at the same place; ``kmer_similarity``: a cheap stand-in for protein identity
  (the share of the shorter protein's 4-mers that the other protein contains: about identity^4, so 0.5 is ~84% identity).
* ``decide``: the decision rule of the plan (section 2.4) as a function.
"""
import argparse
import csv
import gzip
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "metapackage_workflow" / "scripts"))

STATUSES = ("Complete", "Duplicated", "Fragmented", "Missing")
FOUND = ("Complete", "Duplicated")
MARKER_COLUMNS = ["genome_acc", "predictor", "busco_id", "status", "contig", "start", "end", "strand", "score", "length"]
SUMMARY_COUNTS = ["single", "dup", "frag", "missing", "complete", "usable", "n_markers"]
COST_COLUMNS = ["acc", "predictor", "mode", "lineage", "busco_version", "threads", "augustus_species", "augustus_long", "input_mb", "wall_s", "cpu_s",
                "max_process_rss_mb", "peak_tree_rss_mb", "exit_status", "ok", "finished", "files_kept"]
RUN_NAME = "run_{lineage}"


# --- reading ----------------------------------------------------------------------------------------------------------------------
def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, columns):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_full_table(path):
    """Rows of a BUSCO ``full_table.tsv`` (any predictor, genome or proteins mode) as dicts with ``busco_id, status, contig, start, end, strand, score, length``.

    Columns are taken from the header comment (``# Busco id  Status  Sequence  Gene Start ...``); a Missing row has only two fields; a header-only table is empty.
    Genome-mode columns that a mode lacks (proteins mode has no coordinates) come out empty.
    """
    rows, header = [], None
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith("# Busco id"):
                header = [c.strip() for c in line[2:].split("\t")]
                continue
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            row = dict(zip(header or ["Busco id", "Status", "Sequence", "Gene Start", "Gene End", "Strand", "Score", "Length"], fields))
            rows.append({"busco_id": row.get("Busco id", ""), "status": row.get("Status", ""), "contig": row.get("Sequence", ""),
                         "start": row.get("Gene Start", ""), "end": row.get("Gene End", ""), "strand": row.get("Strand", ""),
                         "score": row.get("Score", ""), "length": row.get("Length", "")})
    return rows


def number(value, default=None):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def counts_of(rows):
    """Status counts of the table of one genome: genes counted once (a Duplicated gene has several rows)."""
    by_gene = {}
    rank = {"Complete": 3, "Duplicated": 3, "Fragmented": 2, "Missing": 1}
    for r in rows:
        if r["busco_id"] not in by_gene or rank.get(r["status"], 0) > rank.get(by_gene[r["busco_id"]], 0):
            by_gene[r["busco_id"]] = r["status"]
    single = sum(s == "Complete" for s in by_gene.values())
    dup = sum(s == "Duplicated" for s in by_gene.values())
    return {"single": single, "dup": dup, "frag": sum(s == "Fragmented" for s in by_gene.values()), "missing": sum(s == "Missing" for s in by_gene.values()),
            "complete": single + dup, "usable": single + dup, "n_markers": len(by_gene)}


def run_paths(runs_dir, predictor, acc, lineage="eukaryota_odb12"):
    base = Path(runs_dir) / predictor / acc
    return base, base / RUN_NAME.format(lineage=lineage)


def read_cost(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return None


def collect(panel, runs_dir, predictors, lineage="eukaryota_odb12"):
    """``(summary rows, marker rows, cost rows, missing)`` of every panel genome x predictor that has a result. ``missing`` lists the (acc, predictor) without one."""
    summary, markers, costs, missing = [], [], [], []
    for g in panel:
        for p in predictors:
            base, run = run_paths(runs_dir, p, g["genome_acc"], lineage)
            table = run / "full_table.tsv"
            if not table.is_file():
                missing.append((g["genome_acc"], p))
                continue
            rows = read_full_table(table)
            cost = read_cost(base / "cost.json") or {}
            failed = cost.get("ok") is False
            row = {k: g.get(k, "") for k in ("stratum", "genome_acc", "group", "phylum", "family", "major_group", "clade", "genome_mb")}
            row.update(predictor=p, failed=int(failed), **counts_of(rows))
            row.update({k: cost.get(k, "") for k in ("busco_version", "threads", "wall_s", "cpu_s", "peak_tree_rss_mb", "max_process_rss_mb", "augustus_species")})
            summary.append(row)
            # the runner only knows the file size (x3.2 for .gz); the panel has the assembly size, which is what the phase-2 projection is made in
            costs.append({k: cost.get(k, "") for k in COST_COLUMNS} | {"acc": g["genome_acc"], "predictor": p, "ok": int(not failed), "augustus_long": int(bool(cost.get("augustus_long"))),
                                                                       "input_mb": g["genome_mb"] if g.get("genome_mb") else cost.get("input_mb", "")})
            if not failed:
                markers += [{"genome_acc": g["genome_acc"], "predictor": p, **{k: r[k] for k in MARKER_COLUMNS[2:]}} for r in rows]
    return summary, markers, costs, missing


SUMMARY_COLUMNS = ["stratum", "genome_acc", "group", "phylum", "family", "major_group", "clade", "genome_mb", "predictor", "failed", *SUMMARY_COUNTS,
                   "busco_version", "threads", "wall_s", "cpu_s", "peak_tree_rss_mb", "max_process_rss_mb", "augustus_species"]


# --- agreement -------------------------------------------------------------------------------------------------------------------
def locus_overlap(a, b):
    """Shared share of the shorter of two loci ``(contig, start, end)``; 0 on different contigs or missing coordinates."""
    if a is None or b is None or a[0] != b[0]:
        return 0.0
    a0, a1, b0, b1 = min(a[1], a[2]), max(a[1], a[2]), min(b[1], b[2]), max(b[1], b[2])
    shared = min(a1, b1) - max(a0, b0) + 1
    return max(0.0, shared) / max(1, min(a1 - a0 + 1, b1 - b0 + 1))


def kmers(seq, k=4):
    seq = seq.replace("*", "").upper()
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def kmer_similarity(a, b, k=4):
    """Share of the shorter protein's 4-mers that the other protein has (0..1): a cheap stand-in for identity (about identity^4), high for the same gene, ~0 for unrelated ones."""
    ka, kb = kmers(a, k), kmers(b, k)
    if not ka or not kb:
        return 0.0
    return len(ka & kb) / min(len(ka), len(kb))


def best_hits(rows):
    """``{busco_id: row}`` with the best-scoring Complete / Duplicated row of each gene (single-copy genes have one)."""
    best = {}
    for r in rows:
        if r["status"] in FOUND:
            if r["busco_id"] not in best or (number(r["score"], 0) or 0) > (number(best[r["busco_id"]]["score"], 0) or 0):
                best[r["busco_id"]] = r
    return best


def locus_of(row):
    s, e = number(row.get("start")), number(row.get("end"))
    return None if s is None or e is None else (row["contig"], int(s), int(e))


def agreement_counts(rows_a, rows_b, min_overlap=0.5):
    """How two predictors' tables of ONE genome relate gene by gene: ``both_same`` (found by both at the same locus), ``both_diff`` (found by both at different loci),
    ``only_a``, ``only_b``, ``neither``; plus the list of genes found at the same locus (for the protein comparison)."""
    ha, hb = best_hits(rows_a), best_hits(rows_b)
    genes = {r["busco_id"] for r in rows_a} | {r["busco_id"] for r in rows_b}
    out = {"both_same": 0, "both_diff": 0, "only_a": 0, "only_b": 0, "neither": 0}
    same = []
    for g in sorted(genes):
        if g in ha and g in hb:
            if locus_overlap(locus_of(ha[g]), locus_of(hb[g])) >= min_overlap:
                out["both_same"] += 1
                same.append(g)
            else:
                out["both_diff"] += 1
        elif g in ha:
            out["only_a"] += 1
        elif g in hb:
            out["only_b"] += 1
        else:
            out["neither"] += 1
    out["same_genes"] = same
    return out


def read_proteins(run_dir):
    """``{busco_id: [sequence, ...]}`` of the condensed (or legacy) run directory; empty when there are none."""
    from busco_run import BuscoRun
    run = BuscoRun(run_dir)
    loaded = run._load("proteins") if run.layout != "none" else {}
    return {gene: [r.seq for r in recs] for gene, recs in loaded.items()}


def protein_pairs(proteins_a, proteins_b, genes):
    """kmer similarity of the single proteins of ``genes`` in two runs (genes with one record in each); ``{gene: similarity}``."""
    out = {}
    for g in genes:
        a, b = proteins_a.get(g, []), proteins_b.get(g, [])
        if len(a) == 1 and len(b) == 1:
            out[g] = kmer_similarity(a[0], b[0])
    return out


# --- metrics on the summary table (polars) --------------------------------------------------------------------------------------
def pl():
    import polars
    return polars


def group_median(summary, by, value="single"):
    """Median of ``value`` per predictor and group (``by`` = a column of the summary)."""
    p = pl()
    return summary.group_by("predictor", by).agg(p.len().alias("genomes"), p.col(value).median().alias("median"), p.col(value).mean().alias("mean")).sort(by, "predictor")


def pass_rate(summary, thresholds, by, value="single"):
    """Share of genomes with ``value >= threshold`` per predictor, group and threshold."""
    p = pl()
    frames = []
    for t in thresholds:
        frames.append(summary.group_by("predictor", by).agg(p.len().alias("genomes"), (p.col(value) >= t).mean().alias("pass_rate"))
                      .with_columns(p.lit(int(t)).alias("threshold")))
    return p.concat(frames).sort(by, "threshold", "predictor")


def common_genomes(summary, predictors=None):
    """The summary restricted to the genomes that have a (non-failed) result for every predictor in ``predictors`` (default: all present)."""
    p = pl()
    predictors = list(predictors or summary["predictor"].unique().to_list())
    ok = summary.filter(p.col("failed") == 0)
    have = ok.filter(p.col("predictor").is_in(predictors)).group_by("genome_acc").agg(p.col("predictor").n_unique().alias("n"))
    keep = have.filter(p.col("n") == len(predictors))["genome_acc"].to_list()
    return ok.filter(p.col("predictor").is_in(predictors) & p.col("genome_acc").is_in(keep))


def paired_gain(summary, predictor, baseline="miniprot", value="single", by=None, threshold=20, n_boot=2000, seed=1):
    """Gain of ``predictor`` over ``baseline`` on the genomes both have (per group when ``by`` is given): mean and median difference with a 95% bootstrap interval over
    genomes, and the change in pass rate (percentage points) at ``threshold``. Returns a list of dicts (one per group; ``group`` = "all" without ``by``)."""
    import numpy as np
    p = pl()
    wide = (summary.filter(p.col("failed") == 0).filter(p.col("predictor").is_in([predictor, baseline]))
            .pivot(on="predictor", index=[c for c in ("genome_acc", by) if c], values=value).drop_nulls())
    if predictor not in wide.columns or baseline not in wide.columns:
        return []
    rng = np.random.default_rng(seed)
    out = []
    groups = [("all", wide)] if by is None else [(k[0] if isinstance(k, tuple) else k, d) for k, d in wide.group_by(by, maintain_order=True)]
    for name, frame in groups:
        gain = (frame[predictor] - frame[baseline]).to_numpy().astype(float)
        if gain.size == 0:
            continue
        idx = rng.integers(0, gain.size, size=(n_boot, gain.size))
        means = gain[idx].mean(axis=1)
        med = np.median(gain[idx], axis=1)
        pr_p, pr_b = float((frame[predictor] >= threshold).mean()), float((frame[baseline] >= threshold).mean())
        out.append({"group": name, "predictor": predictor, "baseline": baseline, "genomes": int(gain.size), "mean_gain": float(gain.mean()), "median_gain": float(np.median(gain)),
                    "mean_lo": float(np.percentile(means, 2.5)), "mean_hi": float(np.percentile(means, 97.5)),
                    "median_lo": float(np.percentile(med, 2.5)), "median_hi": float(np.percentile(med, 97.5)),
                    "pass_rate_predictor": pr_p, "pass_rate_baseline": pr_b, "pass_gain_pp": 100 * (pr_p - pr_b),
                    "share_better": float((gain > 0).mean()), "share_worse": float((gain < 0).mean())})
    return out


def equal_group_mean(table, group_col, value_col):
    """Mean of per-group values, every group counting once."""
    vals = [v for v in table[value_col].to_list() if v is not None]
    return sum(vals) / len(vals) if vals else float("nan")


# --- cost model and projection -----------------------------------------------------------------------------------------------------
def fit_cost(sizes_mb, values):
    """Least-squares line ``value = a + b * size`` (a, b >= 0) from observed sizes and costs; returns ``(a, b)`` (``b = mean(value / size)`` for one point)."""
    import numpy as np
    x, y = np.asarray(sizes_mb, dtype=float), np.asarray(values, dtype=float)
    keep = ~(np.isnan(x) | np.isnan(y))
    x, y = x[keep], y[keep]
    if x.size == 0:
        return 0.0, 0.0
    if x.size < 3 or np.ptp(x) == 0:
        return 0.0, float(np.mean(y / np.maximum(x, 1e-9)))
    b, a = np.polyfit(x, y, 1)
    if a < 0:                                   # force a nonnegative intercept: refit through the origin
        a = 0.0
        b = float((x * y).sum() / (x * x).sum())
    return float(a), float(max(b, 0.0))


def project_phase2(cost_rows, sizes_mb, predictor, max_hours=48.0, threads=None):
    """Projected cost of running ``predictor`` on genomes of the given sizes, from the measured cost rows (dicts with ``predictor, input_mb, cpu_s, wall_s, peak_tree_rss_mb``).

    Returns a dict: fitted CPU-seconds line, total CPU-hours and wall-hours, the longest single job, the number of jobs above ``max_hours``, the largest peak memory
    (GB) projected, and the share of genomes larger than anything measured (``extrapolated``: the projection is only a guess there).
    """
    rows = [r for r in cost_rows if r.get("predictor") == predictor and number(r.get("cpu_s")) is not None and number(r.get("input_mb")) is not None]
    if not rows:
        return {}
    mb = [number(r["input_mb"]) for r in rows]
    a_cpu, b_cpu = fit_cost(mb, [number(r["cpu_s"]) for r in rows])
    a_wall, b_wall = fit_cost(mb, [number(r["wall_s"]) for r in rows])
    a_mem, b_mem = fit_cost(mb, [number(r["peak_tree_rss_mb"]) for r in rows])
    sizes = [float(s) for s in sizes_mb]
    cpu = [a_cpu + b_cpu * s for s in sizes]
    wall = [a_wall + b_wall * s for s in sizes]
    top = max(mb)
    return {"predictor": predictor, "genomes": len(sizes), "measured_genomes": len(rows), "max_measured_mb": top,
            "cpu_s_intercept": a_cpu, "cpu_s_per_mb": b_cpu, "wall_s_intercept": a_wall, "wall_s_per_mb": b_wall, "mem_mb_intercept": a_mem, "mem_mb_per_mb": b_mem,
            "cpu_hours": sum(cpu) / 3600.0, "wall_hours_sum": sum(wall) / 3600.0, "longest_job_hours": (max(wall) / 3600.0 if wall else 0.0),
            "jobs_over_cap": sum(w / 3600.0 > max_hours for w in wall), "max_mem_gb": (a_mem + b_mem * max(sizes)) / 1000.0 if sizes else 0.0,
            "extrapolated": sum(s > top for s in sizes) / max(len(sizes), 1)}


# --- decision rule ------------------------------------------------------------------------------------------------------------------
def decide(summary, cfg, baseline="miniprot", projections=None, group_col=None, bin_chicken=None):
    """The plan's decision rule (section 2.4) applied to the REFERENCE stratum of ``summary`` (a polars table), and to ``bin_chicken`` (the Bin Chicken rows) as a check.

    ``cfg``: ``decision`` block of the config plus ``pass_thresholds``. ``projections``: ``{predictor: project_phase2 dict}`` for the budget (optional).
    Everything is evaluated on the genomes that every arm covers, so an arm with limited coverage is not compared on easier genomes only.
    Returns ``{"verdict", "chosen", "reasons", "groups", "ranking", "excluded"}``; ``verdict`` is ``keep_miniprot``, ``switch`` (``chosen`` = predictor),
    ``over_budget`` (the best predictor costs more than the budget: numbers returned, nothing chosen silently) or ``undecided`` (nothing to compare).
    """
    p = pl()
    d = cfg["decision"]
    group_col = group_col or d.get("group_by", "major_group")
    ref = summary.filter(p.col("stratum") == "reference") if "stratum" in summary.columns else summary
    others = [x for x in ref["predictor"].unique().to_list() if x != baseline]
    result = {"verdict": "undecided", "chosen": None, "reasons": [], "groups": [], "ranking": [], "excluded": {}}
    if baseline not in ref["predictor"].to_list() or not others:
        result["reasons"].append("need results of the baseline and at least one other predictor")
        return result
    common = common_genomes(ref, [baseline] + others)
    thr = int(cfg["pass_thresholds"][0])
    min_g = int(d["min_group_genomes"])
    # 1. keep miniprot?
    exceed = []
    sizes = {k: n for k, n in common.filter(p.col("predictor") == baseline).group_by(group_col).len().iter_rows()}
    for other in others:
        for row in paired_gain(common, other, baseline, "single", by=group_col, threshold=thr, n_boot=200):
            n = sizes.get(row["group"], 0)
            counts = n >= min_g
            hit = counts and (row["median_gain"] > d["keep_max_median_gain"] or row["pass_gain_pp"] > d["keep_max_pass_gain_pp"])
            result["groups"].append({**row, "group_genomes": n, "counts": counts, "exceeds": bool(hit)})
            if hit:
                exceed.append(f"{other} in {row['group']}: median gain {row['median_gain']:+.1f}, pass-rate gain {row['pass_gain_pp']:+.1f} pp")
    bc_exceed = []
    if bin_chicken is not None and bin_chicken.height:
        bc_common = common_genomes(bin_chicken, [baseline] + others)
        for other in others:
            for row in paired_gain(bc_common, other, baseline, "single", threshold=thr, n_boot=200):
                if row["median_gain"] > d["keep_max_median_gain"] or row["pass_gain_pp"] > d["keep_max_pass_gain_pp"]:
                    bc_exceed.append(f"{other} in the Bin Chicken genomes: median gain {row['median_gain']:+.1f}, pass-rate gain {row['pass_gain_pp']:+.1f} pp")
    if not exceed and not bc_exceed:
        result.update(verdict="keep_miniprot", chosen=baseline)
        result["reasons"].append(f"no other predictor gains more than {d['keep_max_median_gain']} complete markers (median) or {d['keep_max_pass_gain_pp']} pp of pass rate "
                                 f"at >= {thr} in any {group_col} with >= {min_g} genomes, nor in the Bin Chicken genomes")
        return result
    result["reasons"] += exceed + bc_exceed
    # 2./3. rank the predictors; a predictor that raises Duplicated without raising Complete is not chosen
    ranking = []
    for pred in [baseline] + others:
        sub = common.filter(p.col("predictor") == pred)
        meds = group_median(sub, group_col).filter(p.col("genomes") >= min_g)
        ranking.append({"predictor": pred, "median_single": float(sub["single"].median()), "group_equal_median_single": equal_group_mean(meds, group_col, "median"),
                        "dup_share": float((sub["dup"] / sub["n_markers"]).mean()), "median_complete": float(sub["complete"].median())})
    base_row = next(r for r in ranking if r["predictor"] == baseline)
    for r in ranking:
        r["dup_gain_pp"] = 100 * (r["dup_share"] - base_row["dup_share"])
        r["complete_gain"] = r["median_complete"] - base_row["median_complete"]
        if r["predictor"] != baseline and r["dup_gain_pp"] > d["max_duplicated_pp"] and r["complete_gain"] <= 0:
            result["excluded"][r["predictor"]] = (f"raises the Duplicated share by {r['dup_gain_pp']:.1f} pp (> {d['max_duplicated_pp']}) without raising Complete "
                                                  f"({r['complete_gain']:+.1f})")
    eligible = [r for r in ranking if r["predictor"] not in result["excluded"]]
    eligible.sort(key=lambda r: (-r["median_single"], -r["group_equal_median_single"], r["predictor"]))
    projections = projections or {}
    for r in ranking:
        proj = projections.get(r["predictor"], {})
        r["phase2_cpu_hours"] = proj.get("cpu_hours")
        budget = d.get("budget_cpu_hours")                  # null / 0 = not set yet: costs are shown, only the queue cap is judged
        r["fits_budget"] = ((proj["cpu_hours"] <= budget if budget else True) and proj.get("jobs_over_cap", 0) == 0) if proj else None
    result["ranking"] = sorted(ranking, key=lambda r: -r["median_single"])
    if not eligible:
        result["reasons"].append("no predictor is eligible")
        return result
    best = eligible[0]
    if best["fits_budget"] is False:
        feasible = [r for r in eligible if r["fits_budget"]]
        result["verdict"] = "over_budget"
        result["chosen"] = None
        result["reasons"].append(f"the best predictor, {best['predictor']} (median {best['median_single']:.0f} complete single-copy markers), is projected at "
                                 f"{best['phase2_cpu_hours']:,.0f} CPU-h for phase 2 (budget {d.get('budget_cpu_hours') or 'not set'}) or has jobs above the queue cap; "
                                 + (f"the best that fits is {feasible[0]['predictor']} (median {feasible[0]['median_single']:.0f}); " if feasible else "none fits; ")
                                 + "the choice between cost and markers is the user's")
        return result
    result["verdict"] = "keep_miniprot" if best["predictor"] == baseline else "switch"
    result["chosen"] = best["predictor"]
    result["reasons"].append(f"{best['predictor']} has the highest median of complete single-copy markers ({best['median_single']:.0f}) among the eligible predictors"
                             + (f" and fits the budget ({best['phase2_cpu_hours']:,.0f} CPU-h)" if best["phase2_cpu_hours"] is not None else " (cost not projected)"))
    return result


# --- command line ------------------------------------------------------------------------------------------------------------------
def read_panel(path):
    rows = read_tsv(path)
    for r in rows:
        r["genome_mb"] = number(r.get("genome_mb"), 0.0)
    return rows


def cmd_collect(args):
    panel = read_panel(args.panel)
    summary, markers, costs, missing = collect(panel, args.runs, args.predictors, args.lineage)
    out = Path(args.out_dir)
    write_tsv(out / "summary.tsv", summary, SUMMARY_COLUMNS)
    write_tsv(out / "markers_long.tsv", markers, MARKER_COLUMNS)
    write_tsv(out / "cost.tsv", costs, COST_COLUMNS)
    failed = sum(int(r["failed"]) for r in summary)
    print(f"{len(summary)} genome x predictor results ({len({r['genome_acc'] for r in summary})} genomes, {failed} failed runs); {len(missing)} not run (arm limits or still to do)")
    for p in args.predictors:
        print(f"  {p}: {sum(r['predictor'] == p for r in summary)} results, {sum(1 for a, q in missing if q == p)} missing")


def occupancy(markers, panel, predictors):
    """Per predictor, gene and clade: genomes with the gene found (S or D) over the genomes of the clade that have a result. Rows: dicts."""
    clade = {g["genome_acc"]: (g.get("stratum", ""), g.get("major_group", ""), g.get("clade", "")) for g in panel}
    have, seen = defaultdict(set), set()
    found = defaultdict(int)
    for m in markers:
        acc = m["genome_acc"]
        have[m["predictor"]].add(acc)
        key = (acc, m["predictor"], m["busco_id"])
        if m["status"] in FOUND and key not in seen:            # a Duplicated gene has several rows but is one gene in one genome
            seen.add(key)
            _, mg, cl = clade.get(acc, ("", "", ""))
            found[(m["predictor"], m["busco_id"], mg, cl, clade.get(acc, ("", "", ""))[0])] += 1
    totals = defaultdict(int)
    for p, accs in have.items():
        for acc in accs:
            c = clade.get(acc, ("", "", ""))
            totals[(p, c[1], c[2], c[0])] += 1
    rows = []
    for (p, gene, mg, cl, stratum), n in sorted(found.items()):
        rows.append({"predictor": p, "busco_id": gene, "stratum": stratum, "major_group": mg, "clade": cl, "genomes": totals[(p, mg, cl, stratum)], "found": n,
                     "share": n / max(totals[(p, mg, cl, stratum)], 1)})
    return rows


AGREEMENT_COLUMNS = ["genome_acc", "stratum", "major_group", "clade", "predictor_a", "predictor_b", "both_same", "both_diff", "only_a", "only_b", "neither",
                     "same_locus_proteins", "same_locus_similar", "median_similarity"]


def compare_agreement(panel, markers, runs_dir, predictors, lineage="eukaryota_odb12", min_similarity=0.5, min_overlap=0.5):
    """Pairwise agreement of the predictors on every genome that has results for both (``AGREEMENT_COLUMNS`` rows)."""
    by_genome = defaultdict(lambda: defaultdict(list))
    for m in markers:
        by_genome[m["genome_acc"]][m["predictor"]].append(m)
    rows = []
    pairs = [(a, b) for i, a in enumerate(predictors) for b in predictors[i + 1:]]
    for g in panel:
        acc = g["genome_acc"]
        for a, b in pairs:
            if a not in by_genome[acc] or b not in by_genome[acc]:
                continue
            ag = agreement_counts(by_genome[acc][a], by_genome[acc][b], min_overlap)
            sims = protein_pairs(read_proteins(run_paths(runs_dir, a, acc, lineage)[1]), read_proteins(run_paths(runs_dir, b, acc, lineage)[1]), ag["same_genes"])
            vals = sorted(sims.values())
            rows.append({"genome_acc": acc, "stratum": g.get("stratum", ""), "major_group": g.get("major_group", ""), "clade": g.get("clade", ""),
                         "predictor_a": a, "predictor_b": b, **{k: ag[k] for k in ("both_same", "both_diff", "only_a", "only_b", "neither")},
                         "same_locus_proteins": len(vals), "same_locus_similar": sum(v >= min_similarity for v in vals),
                         "median_similarity": round(vals[len(vals) // 2], 3) if vals else ""})
    return rows


def cmd_compare(args):
    panel = read_panel(args.panel)
    markers = read_tsv(args.markers)
    out = Path(args.out_dir)
    write_tsv(out / "occupancy.tsv", occupancy(markers, panel, args.predictors), ["predictor", "busco_id", "stratum", "major_group", "clade", "genomes", "found", "share"])
    rows = compare_agreement(panel, markers, args.runs, args.predictors, args.lineage, args.min_similarity)
    write_tsv(out / "agreement.tsv", rows, AGREEMENT_COLUMNS)
    print(f"occupancy and agreement of {len(rows)} genome x predictor-pair combinations written to {out}")
    if args.ceiling_dir:
        ceiling_rows = compare_ceiling(panel, markers, args.runs, args.ceiling_dir, args.predictors, args.lineage, args.min_similarity)
        write_tsv(out / "ceiling.tsv", ceiling_rows, CEILING_COLUMNS)
        print(f"ceiling comparison of {len(ceiling_rows)} genome x predictor combinations written")


CEILING_COLUMNS = ["genome_acc", "stratum", "major_group", "clade", "predictor", "ceiling_single", "ceiling_found", "predictor_found", "agree", "found_other_protein", "missed", "extra",
                   "predictor_ceiling_fragmented"]


def compare_ceiling(panel, markers, runs_dir, ceiling_dir, predictors, lineage="eukaryota_odb12", min_similarity=0.5):
    """Each predictor against the BUSCO result on the genome's published proteome (``ceiling_dir/<acc>/``): of the genes that the proteome has as single-copy Complete,
    how many does the predictor find with the SAME protein (``agree``: kmer similarity >= ``min_similarity``), find with a different protein (``found_other_protein``),
    or miss; ``extra`` = found by the predictor, not Complete in the proteome. Only genomes that have a ceiling result."""
    by_genome = defaultdict(lambda: defaultdict(list))
    for m in markers:
        by_genome[m["genome_acc"]][m["predictor"]].append(m)
    rows = []
    for g in panel:
        acc = g["genome_acc"]
        table = Path(ceiling_dir) / acc / RUN_NAME.format(lineage=lineage) / "full_table.tsv"
        if not table.is_file():
            continue
        ceil = read_full_table(table)
        ceil_single = {r["busco_id"] for r in ceil if r["status"] == "Complete"}
        ceil_frag = {r["busco_id"] for r in ceil if r["status"] == "Fragmented"}
        ceil_prot = read_proteins(Path(ceiling_dir) / acc / RUN_NAME.format(lineage=lineage))
        for p in predictors:
            if p not in by_genome[acc]:
                continue
            hits = best_hits(by_genome[acc][p])
            prot = read_proteins(run_paths(runs_dir, p, acc, lineage)[1])
            agree = other = missed = 0
            for gene in ceil_single:
                if gene not in hits:
                    missed += 1
                    continue
                a, b = prot.get(gene, []), ceil_prot.get(gene, [])
                sim = kmer_similarity(a[0], b[0]) if len(a) == 1 and len(b) == 1 else 0.0
                agree += sim >= min_similarity
                other += sim < min_similarity
            rows.append({"genome_acc": acc, "stratum": g.get("stratum", ""), "major_group": g.get("major_group", ""), "clade": g.get("clade", ""), "predictor": p,
                         "ceiling_single": len(ceil_single), "ceiling_found": len(ceil_single) - missed, "predictor_found": len(hits), "agree": agree,
                         "found_other_protein": other, "missed": missed, "extra": sum(1 for gene in hits if gene not in ceil_single),
                         "predictor_ceiling_fragmented": sum(1 for gene in hits if gene in ceil_frag)})
    return rows


def build_report(panel, summary_rows, costs, predictors, limits=None):
    """Text of a short check of a finished (or partly finished) run and the number of problems found: per predictor genomes planned / done / failed, and the measured cost
    (median and maximum wall hours, CPU hours, peak memory GB) with the genome it was for. ``limits``: ``{predictor: max genome Mb}`` (0 / absent = every genome)."""
    limits = limits or {}
    lines, problems = [], 0
    done = {(r["genome_acc"], r["predictor"]): r for r in summary_rows}
    cost_by = {(c["acc"], c["predictor"]): c for c in costs}
    lines.append(f"panel: {sum(g['stratum'] == 'reference' for g in panel)} reference + {sum(g['stratum'] == 'bin_chicken' for g in panel)} Bin Chicken genomes")
    for p in predictors:
        limit = float(limits.get(p, 0) or 0)
        planned = [g for g in panel if limit <= 0 or g["genome_mb"] <= limit]
        have = [done[(g["genome_acc"], p)] for g in planned if (g["genome_acc"], p) in done]
        failed = [r for r in have if int(r["failed"])]
        todo = [g["genome_acc"] for g in planned if (g["genome_acc"], p) not in done]
        rows = [cost_by[(r["genome_acc"], p)] for r in have if not int(r["failed"]) and (r["genome_acc"], p) in cost_by and number(cost_by[(r["genome_acc"], p)].get("wall_s")) is not None]
        lines.append(f"\n{p}: planned {len(planned)}" + (f" (genomes <= {limit:g} Mb)" if limit > 0 else "") + f", done {len(have)}, failed {len(failed)}, not run {len(todo)}")
        if failed:
            problems += len(failed)
            lines.append("  FAILED: " + ", ".join(r["genome_acc"] for r in failed[:10]) + (" ..." if len(failed) > 10 else ""))
        if todo:
            problems += len(todo)
            lines.append("  NOT RUN: " + ", ".join(todo[:10]) + (" ..." if len(todo) > 10 else ""))
        if rows:
            wall = sorted(number(c["wall_s"]) / 3600 for c in rows)
            cpu = sorted(number(c["cpu_s"]) / 3600 for c in rows)
            mem = sorted(number(c["peak_tree_rss_mb"]) / 1000 for c in rows)
            biggest = max(rows, key=lambda c: number(c["input_mb"], 0) or 0)
            lines.append(f"  wall h: median {wall[len(wall) // 2]:.2f}, max {wall[-1]:.2f} | CPU h: median {cpu[len(cpu) // 2]:.2f}, max {cpu[-1]:.2f}, total {sum(cpu):.1f} | "
                         f"peak memory GB: median {mem[len(mem) // 2]:.1f}, max {mem[-1]:.1f} | largest genome {number(biggest['input_mb']):.0f} Mb: {number(biggest['wall_s']) / 3600:.2f} h wall, "
                         f"{number(biggest['cpu_s']) / 3600:.2f} CPU-h")
    versions = sorted({r.get("busco_version", "") for r in summary_rows if r.get("busco_version")})
    lines.append(f"\nBUSCO versions in the results: {', '.join(versions) or 'unknown'}" + ("  <-- MORE THAN ONE" if len(versions) > 1 else ""))
    problems += len(versions) > 1
    lines.append("PROBLEMS: %d" % problems if problems else "no problems")
    return "\n".join(lines) + "\n", problems


def cmd_report(args):
    panel = read_panel(args.panel)
    limits = {k: float(v) for k, v in (item.split("=") for item in args.limit)}
    summary, _, costs, _ = collect(panel, args.runs, args.predictors, args.lineage)
    text, problems = build_report(panel, summary, costs, args.predictors, limits)
    print(text, end="")
    sys.exit(1 if problems else 0)


def cmd_phase2(args):
    """Sizes of the genomes phase 2 still has to run: the manifest's genomes (not TSA) without a BUSCO result, sized by the assembly statistics."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import busco_panel as bpn
    root = Path(args.root)
    stats = {r["genome_acc"]: r for r in read_tsv(args.stats)}
    phylum = {r["acc"]: r.get("phylum", "") for r in read_tsv(args.taxonomy)} if args.taxonomy else {}
    rows = []
    for acc, (group, path) in sorted(bpn.manifest_genomes(Path(args.manifest).read_text().splitlines(), root).items()):
        if group == "tsa":
            continue
        done = root / "outputs" / "busco" / group / acc / RUN_NAME.format(lineage=args.lineage) / "full_table.tsv"
        mb = (number(stats.get(acc, {}).get("size_bp"), 0.0) or 0.0) / 1e6
        rows.append({"genome_acc": acc, "group": group, "phylum": phylum.get(acc, ""), "genome_mb": round(mb, 2), "done": int(done.is_file() and done.stat().st_size > 0)})
    write_tsv(args.out, rows, ["genome_acc", "group", "phylum", "genome_mb", "done"])
    todo = [r for r in rows if not r["done"]]
    print(f"{len(rows)} genomes in the manifest (without TSA), {len(todo)} without a BUSCO result, {sum(r['genome_mb'] == 0 for r in todo)} of them without a size")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    c = sub.add_parser("collect")
    c.add_argument("--panel", required=True); c.add_argument("--runs", required=True); c.add_argument("--out-dir", required=True)
    c.add_argument("--predictors", nargs="+", required=True); c.add_argument("--lineage", default="eukaryota_odb12")
    m = sub.add_parser("compare")
    m.add_argument("--panel", required=True); m.add_argument("--runs", required=True); m.add_argument("--out-dir", required=True)
    m.add_argument("--markers", required=True); m.add_argument("--predictors", nargs="+", required=True); m.add_argument("--lineage", default="eukaryota_odb12")
    m.add_argument("--ceiling-dir", default=""); m.add_argument("--min-similarity", type=float, default=0.5)
    r = sub.add_parser("report")
    r.add_argument("--panel", required=True); r.add_argument("--runs", required=True); r.add_argument("--predictors", nargs="+", required=True)
    r.add_argument("--lineage", default="eukaryota_odb12"); r.add_argument("--limit", nargs="*", default=[], help="predictor=max genome Mb")
    f = sub.add_parser("phase2")
    f.add_argument("--manifest", required=True); f.add_argument("--root", required=True); f.add_argument("--stats", required=True); f.add_argument("--out", required=True)
    f.add_argument("--taxonomy", default="", help="taxonomy_mapping.tsv: adds the phylum, so the projection can be made without animals and land plants")
    f.add_argument("--lineage", default="eukaryota_odb12")
    args = parser.parse_args(argv)
    {"collect": cmd_collect, "compare": cmd_compare, "report": cmd_report, "phase2": cmd_phase2}[args.command](args)


if __name__ == "__main__":
    main()
