#!/usr/bin/env python3
"""Which genomes phase 2 (BUSCO and everything after) runs on: ``busco.selection_file`` of the config points at the output.

Scope (user, 2026-11-17): the metapackage does not need animals and land plants. Every genome whose phylum is NOT in the ``skip_phyla`` list of
``annotation_workflow/config/config.yaml`` is kept; of the skipped phyla one genome per family (or class, ``--rank class``) stays as a
representative: a genome that already has BUSCO results if the family has one (free), else the smallest assembly among those with a contig N50 of at
least ``--min-n50`` (all of them when none passes). A family whose genomes are all above ``--max-mb`` (default 3000; the largest assembly is 94 Gb, ~125
CPU-h and an extrapolated 800 GB of memory) gets no representative, and genomes of skipped phyla without that rank are left out.

    python scripts/select_phase2_genomes.py --out outputs/metadata/manifests/phase2_selection.txt          (from metapackage_workflow/)
"""
import argparse
import csv
import os
from pathlib import Path

import yaml

RANKS = ("family", "class")


def representatives(rows, rank, done, min_n50, max_mb=float("inf")):
    """One accession per ``rank`` among ``rows`` (dicts with acc, <rank>, size_bp, n50): done first, then the smallest assembly with a good N50."""
    by_rank = {}
    for r in rows:
        if r[rank]:
            by_rank.setdefault(r[rank], []).append(r)
    picked = set()
    for members in by_rank.values():
        ready = [r for r in members if r["acc"] in done]
        members = [r for r in members if r["size_bp"] <= max_mb * 1e6]
        pool = ready or [r for r in members if r["n50"] >= min_n50] or members
        if pool:
            picked.add(min(pool, key=lambda r: (r["size_bp"], r["acc"]))["acc"])
    return picked


def select(rows, skip_phyla, rank, done, min_n50, max_mb=float("inf")):
    keep = {r["acc"] for r in rows if r["phylum"] not in skip_phyla}
    skipped = [r for r in rows if r["phylum"] in skip_phyla]
    return keep, representatives(skipped, rank, done, min_n50, max_mb)


def load(root):
    taxonomy = {}
    with open(root.parent / "annotation_workflow/outputs/metadata/taxonomy/taxonomy_mapping.tsv", newline="") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            taxonomy[r["acc"]] = r
    stats = {}
    with open(root / "outputs/metadata/reports/genome_assembly_stats.tsv", newline="") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            stats[r["genome_acc"]] = r
    return taxonomy, stats


def num(value, default):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    root = Path(__file__).resolve().parent.parent
    ap.add_argument("--out", required=True)
    ap.add_argument("--rank", choices=RANKS, default="family")
    ap.add_argument("--min-n50", type=float, default=20000)
    ap.add_argument("--max-mb", type=float, default=3000)
    ap.add_argument("--skip-config", default=str(root.parent / "annotation_workflow/config/config.yaml"))
    args = ap.parse_args()
    skip = set(yaml.safe_load(open(args.skip_config))["skip_phyla"])
    taxonomy, stats = load(root)
    # the genomes and BUSCO results are annotation-main's; the assembly stats stay in this workflow
    data = root.parent / "annotation_workflow"
    manifest = [os.path.basename(l.strip()).replace(".fasta.gz", "") for l in open(data / "outputs/metadata/manifests/genomes_to_process.paths") if l.strip()]
    done = {a for g in os.listdir(data / "outputs/busco") for a in os.listdir(data / "outputs/busco" / g)}
    rows = []
    for acc in manifest:
        t = taxonomy.get(acc, {})
        s = stats.get(acc, {})
        rows.append({"acc": acc, "phylum": t.get("phylum", ""), "family": t.get("family", ""), "class": t.get("class", ""),
                     "size_bp": num(s.get("size_bp"), float("inf")), "n50": num(s.get("contig_n50"), 0.0)})
    keep, reps = select(rows, skip, args.rank, done, args.min_n50, args.max_mb)
    chosen = sorted(keep | reps)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text("\n".join(chosen) + "\n")
    todo = [a for a in chosen if a not in done]
    print(f"manifest {len(manifest)}; in scope {len(keep)}; representatives of skipped phyla (one per {args.rank}) {len(reps)}; "
          f"selected {len(chosen)}; BUSCO already done {len(chosen) - len(todo)}; to run {len(todo)}")


if __name__ == "__main__":
    main()
