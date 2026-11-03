#!/usr/bin/env python3
"""Benchmark inputs: choose genomes that have a published annotation, and take the genome's own relatives out of the references.

    benchmark_genomes.py select CONFIG.yaml GENOMES.tsv P10K_META.csv OUT.tsv [--per-refset 3]
    benchmark_genomes.py filter-refs REFS.faa SPECIES.tab.gz OUT.faa --taxid 5874 --name "Theileria orientalis" [--exclude genus]

``select``: from the annotation genome list (``genomes.tsv``) keep the genomes that are in the P10K metadata with a GFF and a
protein file (``GFF`` / ``Protein`` columns that are URLs), within the size limits of the config (``benchmark.min_genome_mb`` /
``max_genome_mb``), and take ``--per-refset`` of each refset (a reproducible hash order, so the same genomes every time). Output columns:
``genome_acc, group, refset, genome_path, name, taxid, genus, genome_mb, gff_url, protein_url``.

``filter-refs``: the reference proteins are named ``<gene>|<og>`` with gene ids ``<taxid>_<n>:<hash>``, i.e. the organism is
``<taxid>_<n>``. A benchmark genome's own species may be in OrthoDB (published genomes often are); a search that includes its own
proteins would find the markers trivially. ``--exclude species`` drops the organisms of the same tax id, ``genus`` (default) also
drops every organism whose name starts with the genus (read from the species table), and ``family`` is not available here.
"""
import argparse
import csv
import gzip
import hashlib
import sys
from collections import defaultdict
from pathlib import Path

import yaml


def is_url(value):
    return bool(value) and value.strip().startswith("http")


def select(genomes, p10k_rows, per_refset=3, min_mb=5.0, max_mb=150.0):
    """Genomes of the list that have a published annotation; ``per_refset`` of each refset, in a reproducible order."""
    meta = {r["Accession"]: r for r in p10k_rows}
    by_refset = defaultdict(list)
    for g in genomes:
        row = meta.get(g["genome_acc"])
        if row is None or not (is_url(row.get("GFF", "")) and is_url(row.get("Protein", ""))):
            continue
        try:
            mb = float(row.get("Genome size (Mbp)") or 0)
        except ValueError:
            continue
        if not (min_mb <= mb <= max_mb):
            continue
        name = row["Scientific name"].strip()
        by_refset[g["refset"]].append({
            "genome_acc": g["genome_acc"], "group": g["group"], "refset": g["refset"], "genome_path": g["genome_path"], "name": name,
            "taxid": g.get("taxid", ""), "genus": name.split()[0] if name else "", "genome_mb": mb,
            "gff_url": row["GFF"].strip(), "protein_url": row["Protein"].strip()})
    chosen = []
    for refset in sorted(by_refset):
        ordered = sorted(by_refset[refset], key=lambda r: hashlib.md5(r["genome_acc"].encode()).hexdigest())
        chosen += ordered[:per_refset]
    return chosen


def organisms_to_drop(species_rows, taxid, name, exclude="genus"):
    """Organism ids (``<taxid>_<n>``) to leave out: the same tax id, and with ``genus`` also the same genus name.

    ``species_rows``: rows of odb*_species.tab (tax id, organism id, name, ...).
    """
    genus = name.split()[0] if name else ""
    drop = set()
    for row in species_rows:
        if len(row) < 3:
            continue
        if str(row[0]) == str(taxid):
            drop.add(row[1])
        elif exclude == "genus" and genus and row[2].split()[:1] == [genus]:
            drop.add(row[1])
    return drop


def filter_fasta(src, dst, drop):
    """Copy a FASTA without the records whose gene id belongs to an organism in ``drop``. Returns (kept, dropped)."""
    kept = dropped = 0
    keep = True
    with open(src, encoding="utf-8") as fin, open(dst, "w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith(">"):
                gene = line[1:].split("|", 1)[0]
                keep = gene.split(":", 1)[0] not in drop
                kept += keep
                dropped += not keep
            if keep:
                fout.write(line)
    return kept, dropped


def read_species(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n").split("\t") for line in handle]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    a = sub.add_parser("select")
    a.add_argument("config"); a.add_argument("genomes"); a.add_argument("p10k"); a.add_argument("out")
    a.add_argument("--per-refset", type=int, default=None)
    b = sub.add_parser("filter-refs")
    b.add_argument("refs"); b.add_argument("species"); b.add_argument("out")
    b.add_argument("--taxid", required=True); b.add_argument("--name", required=True)
    b.add_argument("--exclude", choices=("species", "genus"), default="genus")
    args = parser.parse_args(argv)
    if args.command == "select":
        cfg = yaml.safe_load(Path(args.config).read_text()).get("benchmark", {})
        with open(args.genomes, newline="", encoding="utf-8") as h:
            genomes = list(csv.DictReader(h, delimiter="\t"))
        with open(args.p10k, newline="", encoding="utf-8") as h:
            p10k = list(csv.DictReader(h))
        rows = select(genomes, p10k, args.per_refset or int(cfg.get("genomes_per_refset", 3)),
                      float(cfg.get("min_genome_mb", 5)), float(cfg.get("max_genome_mb", 150)))
        columns = ["genome_acc", "group", "refset", "genome_path", "name", "taxid", "genus", "genome_mb", "gff_url", "protein_url"]
        with open(args.out, "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=columns, delimiter="\t")
            w.writeheader(); w.writerows(rows)
        print(f"{len(rows)} benchmark genomes: " + ", ".join(f"{k}={sum(1 for r in rows if r['refset'] == k)}" for k in sorted({r['refset'] for r in rows})))
    else:
        drop = organisms_to_drop(read_species(args.species), args.taxid, args.name, args.exclude)
        kept, dropped = filter_fasta(args.refs, args.out, drop)
        print(f"filter-refs: dropped {dropped:,} reference proteins of {len(drop)} organisms ({args.exclude} of {args.name}); kept {kept:,}")


if __name__ == "__main__":
    main()
