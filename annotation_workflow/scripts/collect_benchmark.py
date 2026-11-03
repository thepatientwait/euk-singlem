#!/usr/bin/env python3
"""Put the per-genome benchmark results into three tables.

    collect_benchmark.py GENOMES.tsv RESULTS_DIR SUMMARY.tsv PER_OG.tsv RUNTIME.tsv

RESULTS_DIR/<genome>/<tool>.summary.tsv, ``.per_og.tsv`` and ``.time.tsv`` (Snakemake's ``benchmark:`` file: ``s`` wall seconds,
``max_rss`` MB, ``cpu_time``) become, with the genome's columns (refset, name, size) added:

* SUMMARY: one row per genome and tool (the columns of compare_models.summarise) + truth counts;
* PER_OG:  one row per genome, tool and reference marker;
* RUNTIME: one row per genome and tool: seconds, peak memory (MB), CPU seconds.
"""
import csv
import sys
from pathlib import Path


def read_rows(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def collect(genomes, results_dir):
    summary, per_og, runtime = [], [], []
    for g in genomes:
        folder = Path(results_dir) / g["genome_acc"]
        info = {"genome_acc": g["genome_acc"], "refset": g["refset"], "name": g["name"], "genome_mb": g["genome_mb"]}
        truth = folder / "truth.tsv"
        counts = {}
        if truth.is_file():
            for r in read_rows(truth):
                counts[r["status"]] = counts.get(r["status"], 0) + 1
        for path in sorted(folder.glob("*.summary.tsv")):
            tool = path.name[: -len(".summary.tsv")]
            for row in read_rows(path):
                summary.append({**info, **row, "truth_single": counts.get("single", 0), "truth_multi": counts.get("multi", 0),
                                "truth_missing": counts.get("missing", 0)})
            og_path = folder / f"{tool}.per_og.tsv"
            if og_path.is_file():
                per_og += [{**info, **r} for r in read_rows(og_path)]
            time_path = folder / f"{tool}.time.tsv"
            if time_path.is_file():
                for r in read_rows(time_path):
                    runtime.append({**info, "tool": tool, "seconds": r.get("s", ""), "max_rss_mb": r.get("max_rss", ""), "cpu_seconds": r.get("cpu_time", "")})
    return summary, per_og, runtime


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
    genomes_path, results_dir, summary_out, per_og_out, runtime_out = (argv or sys.argv[1:])[:5]
    summary, per_og, runtime = collect(read_rows(genomes_path), results_dir)
    write(summary, summary_out, ["genome_acc", "tool"])
    write(per_og, per_og_out, ["genome_acc", "tool", "og"])
    write(runtime, runtime_out, ["genome_acc", "tool", "seconds"])
    print(f"{len({r['genome_acc'] for r in summary})} genomes, {len({r['tool'] for r in summary})} tools, {len(per_og)} marker comparisons")


if __name__ == "__main__":
    main()
