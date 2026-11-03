#!/usr/bin/env python3
"""Sanity report on a finished annotation run (the test subset or the full run). Read-only.

    python scripts/check_run.py [--test-subset] [--config config/config.yaml]       (run from annotation_workflow/)

Prints what was produced at every stage and exits with status 1 if something is clearly wrong, so a run can be judged
(or pasted back for review) without opening files:

* genome list: genomes per group and per refset;
* markers: candidate OGs per clade, reference sequences per refset;
* placement: runs present / missing, markers searched per run, Complete / Duplicated / Fragmented / Missing totals;
* QC: median Complete fraction per group for the BUSCO set and the OrthoDB set, genomes with no result;
* selection: the greedy curve at a few marker counts (share of genomes at target, mean markers per genome);
* export: marker list lengths.
"""
import argparse
import csv
import gzip
import json
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"))


def num(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


class Report:
    def __init__(self):
        self.lines, self.problems = [], []

    def say(self, text=""):
        self.lines.append(text)

    def problem(self, text):
        self.problems.append(text)
        self.lines.append(f"  !! {text}")

    def show(self):
        print("\n".join(self.lines))
        if self.problems:
            print(f"\n{len(self.problems)} PROBLEM(S):")
            for p in self.problems:
                print(f"  - {p}")
        else:
            print("\nno problems found")


def check(ann: Path, config: dict, report: Report):
    say, problem = report.say, report.problem
    say(f"== annotation folder: {ann}")

    genomes_path = ann / "genomes.tsv"
    if not genomes_path.is_file():
        problem(f"{genomes_path} is missing: the genome_list rule has not run")
        return
    genomes = read_tsv(genomes_path)
    by_group, by_refset = Counter(g["group"] for g in genomes), Counter(g["refset"] for g in genomes)
    say(f"== genomes: {len(genomes):,}  groups {dict(sorted(by_group.items()))}")
    say(f"   refsets {dict(sorted(by_refset.items()))}")
    if not genomes:
        problem("the genome list is empty")

    cand = ann / "markers" / "candidates.tsv"
    if cand.is_file():
        rows = read_tsv(cand)
        per_clade = Counter(c for r in rows for c in r["clades"].split(","))
        say(f"== candidate OGs: {len(rows):,}  per clade {dict(sorted(per_clade.items()))}")
        if not rows:
            problem("no candidate OGs: thresholds too strict, or og_stats failed")
    else:
        problem("markers/candidates.tsv is missing")
    refsets = sorted((ann / "markers" / "refsets").glob("*.faa"))
    if refsets:
        sizes = {p.stem: sum(1 for l in open(p) if l.startswith(">")) for p in refsets}
        say(f"== reference sequences per refset: {sizes}")
        empty = [k for k, v in sizes.items() if v == 0 and by_refset.get(k)]
        if empty:
            problem(f"refsets with genomes but no reference sequences: {empty}")

    present, missing, summaries = 0, [], defaultdict(Counter)
    for g in genomes:
        run = ann / "orthodb" / g["group"] / g["genome_acc"]
        table = run / "run_orthodb" / "full_table.tsv"
        if not table.is_file():
            missing.append(g["genome_acc"])
            continue
        present += 1
        summary = run / "summary.json"
        if summary.is_file():
            data = json.loads(summary.read_text())
            for key in ("complete", "duplicated", "fragmented", "missing"):
                summaries[g["group"]][key] += data.get(key, 0)
            summaries[g["group"]]["searched"] += data.get("markers_searched", 0)
    say(f"== placement runs: {present:,} present, {len(missing):,} missing" + (f" (first: {missing[:5]})" if missing else ""))
    for group, c in sorted(summaries.items()):
        total = c["searched"] or 1
        say(f"   {group:9} searched {c['searched']:>8,}  complete {c['complete'] / total:6.1%}  duplicated {c['duplicated'] / total:6.1%}"
            f"  fragmented {c['fragmented'] / total:6.1%}  missing {c['missing'] / total:6.1%}")
        if c["searched"] and c["complete"] == 0:
            problem(f"group {group}: no Complete marker in any genome (references, miniprot or the genome files are wrong)")
    if missing:
        problem(f"{len(missing)} of {len(genomes)} genomes have no placement run")

    stats_path = ann / "qc" / "genome_stats.tsv"
    if stats_path.is_file():
        rows = read_tsv(stats_path)
        say("== QC: median Complete share of the markers searched (BUSCO set | OrthoDB set), genomes without a result")
        for group in sorted({r["group"] for r in rows}):
            sub = [r for r in rows if r["group"] == group]
            cells = []
            for kind in ("busco", "orthodb"):
                shares = [num(r[f"{kind}_complete"]) / num(r[f"{kind}_n"]) for r in sub if num(r[f"{kind}_n"])]
                none = sum(1 for r in sub if not num(r[f"{kind}_n"]))
                cells.append(f"{statistics.median(shares):6.1%} (no result: {none})" if shares else f"    n/a (no result: {none})")
            say(f"   {group:9} {cells[0]:30} | {cells[1]}")
    else:
        problem("qc/genome_stats.tsv is missing: annotation_qc has not run")

    for kind in ("orthodb", "busco"):
        path = ann / "selection" / f"{kind}_order.tsv"
        if not path.is_file():
            problem(f"selection/{kind}_order.tsv is missing")
            continue
        rows = read_tsv(path)
        if not rows:
            problem(f"selection/{kind}_order.tsv is empty")
            continue
        say(f"== greedy selection ({kind}): {len(rows)} markers chosen")
        for n in sorted({1, 10, 25, 50, 100, 200, 500, 1000, len(rows)}):
            if n <= len(rows):
                r = rows[n - 1]
                say(f"   first {n:>5}: {num(r['at_target_fraction']):6.1%} of genomes at target, mean {num(r['mean_markers_per_genome']):6.1f} markers per genome")
    for name in ("orthodb_markers.txt", "busco_markers.txt"):
        path = ann / "export" / name
        n = sum(1 for l in open(path) if l.strip()) if path.is_file() else None
        say(f"== export/{name}: {n if n is not None else 'MISSING'} markers")
        if not n:
            problem(f"export/{name} is missing or empty")
    for name in ("orthodb_qc_manifest.tsv", "orthodb_qc_manifest.metapackage.tsv"):
        path = ann / "export" / name
        if path.is_file():
            say(f"== export/{name}: {max(0, sum(1 for _ in open(path)) - 1):,} runs")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", default=str(ROOT / "config" / "config.yaml"))
    parser.add_argument("--test-subset", action="store_true")
    args = parser.parse_args(argv)
    config = yaml.safe_load(Path(args.config).read_text())
    ann = ROOT / config["paths"]["annotation"] / ("test_subset" if args.test_subset else "")
    report = Report()
    check(ann, config, report)
    report.show()
    return 1 if report.problems else 0


if __name__ == "__main__":
    sys.exit(main())
