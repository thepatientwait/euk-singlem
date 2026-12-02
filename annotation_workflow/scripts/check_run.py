#!/usr/bin/env python3
"""Sanity report on a finished annotation run (the test subset or the full run). Read-only.

    python scripts/check_run.py [--test-subset] [--config config/config.yaml]       (run from annotation_workflow/)

Prints what was produced at every stage and exits with status 1 if something is clearly wrong, so a run can be judged
(or pasted back for review) without opening files:

* genome list: genomes per group and per refset;
* markers: candidate OGs per clade, reference sequences per refset;
* QC: median Complete fraction per group for the BUSCO set, genomes with no result.
"""
import argparse
import csv
import statistics
import sys
from collections import Counter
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

    stats_path = ann / "qc" / "genome_stats.tsv"
    if stats_path.is_file():
        rows = read_tsv(stats_path)
        say("== QC: median Complete share of the BUSCO markers searched, genomes without a result")
        for group in sorted({r["group"] for r in rows}):
            sub = [r for r in rows if r["group"] == group]
            shares = [num(r["busco_complete"]) / num(r["busco_n"]) for r in sub if num(r["busco_n"])]
            none = sum(1 for r in sub if not num(r["busco_n"]))
            cell = f"{statistics.median(shares):6.1%} (no result: {none})" if shares else f"    n/a (no result: {none})"
            say(f"   {group:9} {cell}")
    else:
        problem("qc/genome_stats.tsv is missing: annotation_qc has not run")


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
