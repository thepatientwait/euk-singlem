#!/usr/bin/env python3
"""Put the per-genome benchmark results into three tables.

    collect_benchmark.py GENOMES.tsv RESULTS_DIR SUMMARY.tsv PER_OG.tsv RUNTIME.tsv [PER_MODEL.tsv [BUSCO_PROTEINS.tsv]]

RESULTS_DIR/<genome>/<tool>.summary.tsv, ``.per_og.tsv`` and ``.time.tsv`` (Snakemake's ``benchmark:`` file: ``s`` wall seconds,
``max_rss`` MB, ``cpu_time``) become, with the genome's columns (refset, name, size) added:

* SUMMARY: one row per genome and tool (the columns of compare_models.summarise) + truth counts;
* PER_OG:  one row per genome, tool and reference marker;
* RUNTIME: one row per genome and tool: seconds, peak memory (MB), CPU seconds, and ``n_refs`` = the number of reference proteins the tool was given
  (``RESULTS_DIR/../refs/<genome>.faa``; empty for Augustus, which has no references);
* PER_MODEL (optional): one row per genome, tool and predicted gene, with where it sits in the published annotation
  (``.per_model.tsv`` of compare_models.py; the basis of gene-level precision);
* BUSCO_PROTEINS (optional): BUSCO completeness of each tool's predicted proteome (``collect_busco``).
"""
import csv
import json
import sys
from pathlib import Path

NO_REFERENCES = ("augustus",)


def read_rows(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def count_fasta(path):
    try:
        with open(path, encoding="utf-8") as handle:
            return sum(1 for line in handle if line.startswith(">"))
    except OSError:
        return None


def collect(genomes, results_dir):
    summary, per_og, runtime = [], [], []
    for g in genomes:
        folder = Path(results_dir) / g["genome_acc"]
        info = {"genome_acc": g["genome_acc"], "refset": g["refset"], "name": g["name"], "genome_mb": g["genome_mb"]}
        n_refs = count_fasta(Path(results_dir).parent / "refs" / f"{g['genome_acc']}.faa")
        truth = folder / "truth.tsv"
        counts = {}
        if truth.is_file():
            for r in read_rows(truth):
                counts[r["status"]] = counts.get(r["status"], 0) + 1
                if r["status"] == "single" and r.get("tier") == "strong":
                    counts["single_strong"] = counts.get("single_strong", 0) + 1
        for path in sorted(folder.glob("*.summary.tsv")):
            tool = path.name[: -len(".summary.tsv")]
            for row in read_rows(path):
                summary.append({**info, **row, "truth_single": counts.get("single", 0), "truth_single_strong": counts.get("single_strong", 0),
                                "truth_multi": counts.get("multi", 0), "truth_missing": counts.get("missing", 0)})
            og_path = folder / f"{tool}.per_og.tsv"
            if og_path.is_file():
                per_og += [{**info, **r} for r in read_rows(og_path)]
            time_path = folder / f"{tool}.time.tsv"
            if time_path.is_file():
                for r in read_rows(time_path):
                    runtime.append({**info, "tool": tool, "seconds": r.get("s", ""), "max_rss_mb": r.get("max_rss", ""), "cpu_seconds": r.get("cpu_time", ""),
                                    "n_refs": "" if tool in NO_REFERENCES or n_refs is None else n_refs})
    return summary, per_og, runtime


def collect_models(genomes, results_dir):
    """The ``.per_model.tsv`` files of every genome and tool, with the genome's columns added."""
    rows = []
    for g in genomes:
        info = {"genome_acc": g["genome_acc"], "refset": g["refset"]}
        for path in sorted((Path(results_dir) / g["genome_acc"]).glob("*.per_model.tsv")):
            rows += [{**info, **r} for r in read_rows(path)]
    return rows


def busco_counts(table_path):
    """Markers per BUSCO status (unique ids) in a ``full_table.tsv``; ``{}`` when the file is missing or has no rows."""
    status = {}
    try:
        with open(table_path, encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2:
                    status.setdefault(f[0], f[1])
    except OSError:
        return {}
    out = {k: sum(v == k for v in status.values()) for k in ("Complete", "Duplicated", "Fragmented", "Missing")}
    out["markers"] = len(status)
    return out


def collect_busco(genomes, results_dir, tools):
    """BUSCO in protein mode on each tool's predicted proteome (and on the published proteome, tool ``published``): one row per genome and tool.

    ``RESULTS_DIR/<genome>/<tool>.busco/run_*/full_table.tsv`` (``busco_compare_run.py --mode proteins``), ``<tool>.proteome.json`` (``predicted_proteome.py --stats``).
    ``complete`` = Complete + Duplicated (a gene present at all, as BUSCO reports C), ``single_pct`` = single-copy share of all markers.
    """
    rows = []
    for g in genomes:
        folder = Path(results_dir) / g["genome_acc"]
        for tool in [*tools, "published"]:
            tables = sorted((folder / f"{tool}.busco").glob("run_*/full_table.tsv"))
            if not tables:
                continue
            counts = busco_counts(tables[0])
            if not counts.get("markers"):
                continue
            stats_path = folder / f"{tool}.proteome.json"
            stats = json.loads(stats_path.read_text()) if stats_path.is_file() else {}
            cost_path = folder / f"{tool}.busco" / "cost.json"
            cost = json.loads(cost_path.read_text()) if cost_path.is_file() else {}
            n = counts["markers"]
            rows.append({"genome_acc": g["genome_acc"], "refset": g["refset"], "name": g["name"], "genome_mb": g["genome_mb"], "tool": tool,
                         "proteins": stats.get("written", ""), "internal_stop": stats.get("internal_stop", ""), "markers": n,
                         "single": counts["Complete"], "duplicated": counts["Duplicated"], "fragmented": counts["Fragmented"], "missing": counts["Missing"],
                         "complete_pct": round(100 * (counts["Complete"] + counts["Duplicated"]) / n, 2), "single_pct": round(100 * counts["Complete"] / n, 2),
                         "busco_cpu_s": cost.get("cpu_s", ""), "ok": cost.get("ok", "")})
    return rows


def write(rows, path, fallback_columns):
    columns = list(rows[0]) if rows else fallback_columns
    for r in rows:
        for k in r:
            if k not in columns:
                columns.append(k)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", restval="")
        writer.writeheader()
        writer.writerows(rows)


def main(argv=None):
    args = list(argv or sys.argv[1:])
    genomes_path, results_dir, summary_out, per_og_out, runtime_out = args[:5]
    genomes = read_rows(genomes_path)
    summary, per_og, runtime = collect(genomes, results_dir)
    if len(args) > 5:
        write(collect_models(genomes, results_dir), args[5], ["genome_acc", "tool", "model", "class"])
    if len(args) > 6:                                       # BUSCO on the predicted proteomes: the tools are the ones that have a summary
        write(collect_busco(genomes, results_dir, sorted({r["tool"] for r in summary})), args[6], ["genome_acc", "tool", "complete_pct"])
    write(summary, summary_out, ["genome_acc", "tool"])
    write(per_og, per_og_out, ["genome_acc", "tool", "og"])
    write(runtime, runtime_out, ["genome_acc", "tool", "seconds"])
    print(f"{len({r['genome_acc'] for r in summary})} genomes, {len({r['tool'] for r in summary})} tools, {len(per_og)} marker comparisons")


if __name__ == "__main__":
    main()
