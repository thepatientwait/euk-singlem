#!/usr/bin/env python3
"""The one list of genomes the annotation workflow works on.

    build_genome_list.py CONFIG.yaml OUT.tsv [--limit-per-group N]

Columns: ``group, genome_acc, genome_path, phylum, tax_status, refset, taxid`` (NCBI tax id; empty if unknown).

Sources (config ``genomes:``):

* the metapackage genomes: ``metapackage_manifest`` (``genomes_to_process.paths``, paths relative to ``metapackage_root``);
  ``group`` is the folder under ``outputs/genomes`` (fungi, algae, p10k, ncbi, tsa);
* the tree workflow's own genomes (group ``external``): the cluster table of ``external.cluster_table`` (first column,
  ``./`` replaced by ``cluster_base_dir``) plus the paths listed in ``external.manifest``. They are tree-only: the
  metapackage does not use them, the tree uses everything.

Genomes of the phyla in ``skip_phyla`` (animals, land plants: the metapackage keeps them only as off-target decoys) are
left out.

``phylum`` and ``tax_status`` come from the taxonomy mappings (metapackage, and the tree's rebuilt one for the external
genomes); ``refset`` (which reference proteins are searched, see ``refsets`` in the config) from ``refset_by_phylum``,
``other`` when the phylum is unknown. ``--limit-per-group`` keeps a reproducible handful per group (the test subset).
"""
import argparse
import csv
import hashlib
import sys
from collections import defaultdict
from pathlib import Path

import yaml

COLUMNS = ["group", "genome_acc", "genome_path", "phylum", "tax_status", "refset", "taxid"]
SUFFIXES = (".fasta.gz", ".fna.gz", ".fa.gz", ".fasta", ".fna", ".fa")


def genome_acc_from_path(path):
    name = Path(path).name
    for suffix in SUFFIXES:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return Path(path).stem


def read_lines(path):
    path = Path(path)
    if not path.is_file():
        return []
    return [l.strip() for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]


def read_cluster_table(path, base_dir):
    """Genome paths in the first column of a cluster table (``./x`` is relative to ``base_dir``)."""
    path = Path(str(path)).expanduser()
    if not path.is_file() or path.stat().st_size == 0:
        return []
    found = set()
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if row and row[0].strip():
                raw = row[0].strip()
                found.add(str(base_dir).rstrip("/") + raw[1:] if raw.startswith(".") else raw)
    return sorted(found)


def read_taxonomy(path):
    """``{acc: (phylum, tax_status, ncbi_id)}`` from a taxonomy mapping."""
    out = {}
    path = Path(str(path))
    if not path.is_file():
        return out
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            out[row["acc"]] = (row.get("phylum", "") or "", row.get("tax_status", "") or "", row.get("ncbi_id", "") or "")
    return out


def refset_of(phylum, refset_by_phylum, default="other"):
    return refset_by_phylum.get(phylum, default)


def build(config, limit_per_group=0, root=None):
    g = config["genomes"]
    root = Path(root or ".")
    meta_root = (root / g["metapackage_root"]).resolve()
    taxonomy = read_taxonomy(root / g["taxonomy_mapping"])
    external_taxonomy = read_taxonomy(root / g["external_taxonomy"]) if g.get("external_taxonomy") else {}
    by_phylum = config.get("refset_by_phylum", {})
    skip = set(config.get("skip_phyla", []) or [])
    rows, seen = [], set()
    skipped = defaultdict(int)

    def add(group, acc, path, tax):
        if acc in seen:
            return
        seen.add(acc)
        phylum, status, taxid = tax.get(acc, ("", "", ""))
        if phylum in skip:          # animals and plants: decoys of the metapackage, not what the markers are for
            skipped[phylum] += 1
            return
        rows.append({"group": group, "genome_acc": acc, "genome_path": str(path), "phylum": phylum, "tax_status": status,
                     "refset": refset_of(phylum, by_phylum), "taxid": taxid})

    for line in read_lines(root / g["metapackage_manifest"]):
        path = Path(line) if Path(line).is_absolute() else meta_root / line
        add(path.parent.name, genome_acc_from_path(line), path, taxonomy)

    ext = g.get("external") or {}
    if ext:
        paths = read_cluster_table(ext.get("cluster_table", ""), ext.get("cluster_base_dir", ""))
        paths += read_lines(root / ext["manifest"]) if ext.get("manifest") else []
        for p in paths:
            add(ext.get("group_name", "external"), genome_acc_from_path(p), p, external_taxonomy or taxonomy)

    if skipped:
        print(f"skipped {sum(skipped.values()):,} genomes of {len(skipped)} phyla listed in skip_phyla", file=sys.stderr)
    if limit_per_group:
        kept, count = [], defaultdict(list)
        for row in rows:
            count[row["group"]].append(row)
        for group in sorted(count):
            ordered = sorted(count[group], key=lambda r: hashlib.md5(r["genome_acc"].encode()).hexdigest())
            kept += ordered[:limit_per_group]
        rows = kept
    return sorted(rows, key=lambda r: (r["group"], r["genome_acc"]))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("config"); parser.add_argument("out")
    parser.add_argument("--limit-per-group", type=int, default=0)
    parser.add_argument("--root", default=".", help="folder the config's relative paths are relative to")
    args = parser.parse_args(argv)
    config = yaml.safe_load(Path(args.config).read_text())
    rows = build(config, args.limit_per_group, args.root)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    counts = defaultdict(int)
    for r in rows:
        counts[r["group"]] += 1
    print(f"{len(rows):,} genomes: " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))


if __name__ == "__main__":
    main()
