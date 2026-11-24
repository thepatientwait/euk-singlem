#!/usr/bin/env python3
"""Which genomes phase 2 (BUSCO and everything after) runs on: ``busco.selection_file`` of the config points at the output.

Scope (user, 2026-11-17): the metapackage does not need animals and land plants. Every genome whose phylum is NOT in the ``skip_phyla`` list of
``annotation_workflow/config/config.yaml`` is kept; of the skipped phyla one genome per family (or class, ``--rank class``) stays as a
representative. Genomes of skipped phyla without that rank are left out.

How a family's representative is chosen (2026-11-24):
1. a genome that already ran BUSCO and failed QC is never chosen, so the next candidate replaces it (the family is not lost);
2. assemblies smaller than ``MIN_FRACTION_OF_MEDIAN`` of the family's median size are left out (partial assemblies: a 4 Mb drosophilid
   was once the pick and had 3 of 129 markers);
3. then, in order: BUSCO already done and passed (free), NCBI reference genome, contig N50 >= ``--min-n50``, the smallest assembly.
There is no size cap (user, 2026-11-24; the largest assembly is 94 Gb, run_busco sizes threads, runtime and memory from the genome).

``busco.include_file`` (config) lists genomes to keep on top of that, in any phylum: one entry per line (``#`` comments), an assembly
accession, an NCBI species taxid, or a species name. A taxid or name adds the best genome of that species (same order as above).

    python scripts/select_phase2_genomes.py --out outputs/metadata/manifests/phase2_selection.txt          (from metapackage_workflow/)
"""
import argparse
import csv
import os
from pathlib import Path

import yaml

RANKS = ("family", "class")
# smaller than this share of the family's median genome size: a partial assembly, not a representative
MIN_FRACTION_OF_MEDIAN = 0.25


def preference(row, done, min_n50):
    """Sort key: done (and passed) first, then reference genomes, then a good contig N50, then the smallest assembly."""
    return (row["acc"] not in done, not row["reference"], row["n50"] < min_n50, row["size_bp"], row["acc"])


def plausible(members, done):
    """Members at least MIN_FRACTION_OF_MEDIAN of the median assembly size (all of them when sizes are unknown).

    A genome that passed QC stays whatever its size: QC shows it is not partial (Oikopleura dioica is 70 Mb among larger assemblies).
    """
    sizes = sorted(r["size_bp"] for r in members if r["size_bp"] != float("inf"))
    if not sizes:
        return members
    median = sizes[len(sizes) // 2]
    return [r for r in members if r["acc"] in done or r["size_bp"] >= MIN_FRACTION_OF_MEDIAN * median] or members


def representatives(rows, rank, done, failed, min_n50):
    """One accession per ``rank`` among ``rows``: never a genome that failed QC, never a partial assembly, then by ``preference``."""
    by_rank = {}
    for r in rows:
        if r[rank]:
            by_rank.setdefault(r[rank], []).append(r)
    picked = set()
    for members in by_rank.values():
        pool = plausible([r for r in members if r["acc"] not in failed], done)
        if pool:
            picked.add(min(pool, key=lambda r: preference(r, done, min_n50))["acc"])
    return picked


def included(rows, entries, done, failed, min_n50):
    """Accessions for the include list (accession, species taxid or species name) and the entries that matched nothing."""
    by_acc = {r["acc"]: r for r in rows}
    picked, unmatched = set(), []
    for entry in entries:
        if entry in by_acc:
            picked.add(entry)
            continue
        key = "taxid" if entry.isdigit() else "species"
        species = [r for r in rows if r[key].lower() == entry.lower() and r["acc"] not in failed]
        if species:
            picked.add(min(plausible(species, done), key=lambda r: preference(r, done, min_n50))["acc"])
        else:
            unmatched.append(entry)
    return picked, unmatched


def select(rows, skip_phyla, rank, done, failed, min_n50):
    keep = {r["acc"] for r in rows if r["phylum"] not in skip_phyla}
    skipped = [r for r in rows if r["phylum"] in skip_phyla]
    return keep, representatives(skipped, rank, done, failed, min_n50)


def load(root):
    taxonomy = {}
    with open(root / "outputs/metadata/taxonomy/taxonomy_mapping.tsv", newline="") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            taxonomy[r["acc"]] = r
    stats = {}
    with open(root / "outputs/metadata/reports/genome_assembly_stats.tsv", newline="") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            stats[r["genome_acc"]] = r
    return taxonomy, stats


def read_include(path):
    """Entries of the include list (blank lines and # comments skipped); none when the config sets no file."""
    if not path:
        return []
    return [line.split("#")[0].strip() for line in open(path) if line.split("#")[0].strip()]


def num(value, default):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    root = Path(__file__).resolve().parent.parent
    config = yaml.safe_load(open(root / "config/config.yaml"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--rank", choices=RANKS, default="family")
    ap.add_argument("--min-n50", type=float, default=20000)
    ap.add_argument("--skip-config", default=str(root.parent / "annotation_workflow/config/config.yaml"))
    ap.add_argument("--include", default=config["busco"].get("include_file"), help="include list (default: busco.include_file)")
    args = ap.parse_args()
    skip = set(yaml.safe_load(open(args.skip_config))["skip_phyla"])
    taxonomy, stats = load(root)
    manifest = [os.path.basename(l.strip()).replace(".fasta.gz", "") for l in open(root / "outputs/metadata/manifests/genomes_to_process.paths") if l.strip()]
    ran = {a for g in os.listdir(root / "outputs/busco") for a in os.listdir(root / "outputs/busco" / g)}
    qc_file = root / "outputs/metadata/qc/busco_quality_control_results.tsv"
    passed ={r["genome_acc"] for r in csv.DictReader(open(qc_file), delimiter="\t")} if qc_file.exists() else ran
    # done = ran and passed QC; failed = ran and did not (a result from before the last QC run counts as passed until QC has seen it)
    done, failed = ran & passed, ran - passed
    rows = []
    for acc in manifest:
        t = taxonomy.get(acc, {})
        s = stats.get(acc, {})
        rows.append({"acc": acc, "phylum": t.get("phylum", ""), "family": t.get("family", ""), "class": t.get("class", ""),
                     "species": t.get("species", ""), "taxid": t.get("ncbi_id", ""),
                     "size_bp": num(s.get("size_bp"), float("inf")), "n50": num(s.get("contig_n50"), 0.0),
                     "reference": s.get("refseq_category", "") == "reference genome"})
    keep, reps = select(rows, skip, args.rank, done, failed, args.min_n50)
    extra, unmatched = included(rows, read_include(args.include), done, failed, args.min_n50)
    chosen = sorted(keep | reps | extra)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text("\n".join(chosen) + "\n")
    todo = [a for a in chosen if a not in ran]
    print(f"manifest {len(manifest)}; in scope {len(keep)}; representatives of skipped phyla (one per {args.rank}) {len(reps)}; "
          f"include list {len(extra)}; selected {len(chosen)}; BUSCO already done {len(chosen) - len(todo)}; to run {len(todo)}")
    if unmatched:
        print(f"include list entries that matched no genome ({len(unmatched)}): {', '.join(unmatched)}")


if __name__ == "__main__":
    main()
