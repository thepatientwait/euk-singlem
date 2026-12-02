#!/usr/bin/env python3
"""Per-genome and per-marker tables of the BUSCO results of the genome list.

    annotation_qc.py GENOMES.tsv OUTDIR --busco-qc QC.tsv@BASE [--busco-qc QC2.tsv@BASE2] [--threads 4]

For every genome of the list it reads the BUSCO ``full_table.tsv`` (from the BUSCO QC manifests: columns
``genome_acc, busco_result``) and writes

* ``genome_stats.tsv``       per genome: counts of Complete / Duplicated / Fragmented / Missing and the number of markers searched (``busco_n``);
* ``marker_stats_busco.tsv`` per marker: in how many genomes it was searched and how often it was Complete / Duplicated / Fragmented / Missing.

Genomes without a BUSCO result are listed with empty counts, so missing runs are visible.
"""
import argparse
import csv
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

STATUSES = ("Complete", "Duplicated", "Fragmented", "Missing")


def read_status_table(path):
    """``[(marker, status)]`` of a BUSCO-style full_table.tsv (comment lines skipped)."""
    rows = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t", 2)
            if len(fields) >= 2:
                rows.append((fields[0], fields[1]))
    return rows


def split_manifest_arg(arg):
    """``PATH`` or ``PATH@BASE``: a QC manifest and the folder its relative ``busco_result`` paths are relative to
    (the metapackage and tree workflows each write paths relative to their own folder)."""
    path, _, base = arg.partition("@")
    return path, (base or None)


def busco_tables(qc_manifests):
    """``{acc: absolute full_table path}`` from QC manifests (``PATH`` or ``PATH@BASE``; earlier manifests win)."""
    found = {}
    for entry in qc_manifests:
        manifest, base = split_manifest_arg(str(entry))
        if not Path(manifest).is_file():
            continue
        base = Path(base) if base else Path(manifest).resolve().parent
        with open(manifest, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                path = Path(row["busco_result"])
                found.setdefault(row["genome_acc"], str(path if path.is_absolute() else (base / path)))
    return found


def summarise(table_path):
    """``(counts by status, markers searched, {marker: status})`` or None when the file is absent."""
    if not table_path or not Path(table_path).is_file() or Path(table_path).stat().st_size == 0:
        return None
    rows = read_status_table(table_path)
    per_marker = {}
    rank = {s: i for i, s in enumerate(STATUSES)}
    for marker, status in rows:
        if marker not in per_marker or rank.get(status, 9) < rank.get(per_marker[marker], 9):
            per_marker[marker] = status
    return Counter(per_marker.values()), len(per_marker), per_marker


def run(genomes, qc_manifests, outdir, threads=4):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    tables = busco_tables(qc_manifests)

    with ThreadPoolExecutor(max(1, threads)) as pool:
        results = list(pool.map(lambda row: summarise(tables.get(row["genome_acc"])), genomes))

    cols = ["group", "genome_acc", "phylum", "refset", "tax_status", "busco_n"] + [f"busco_{s.lower()}" for s in STATUSES]
    with open(outdir / "genome_stats.tsv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(cols)
        for row, result in zip(genomes, results):
            line = [row["group"], row["genome_acc"], row["phylum"], row["refset"], row["tax_status"]]
            if result is None:
                line += [""] * (1 + len(STATUSES))
            else:
                counts, n, _ = result
                line += [n] + [counts.get(s, 0) for s in STATUSES]
            writer.writerow(line)
    per_marker = defaultdict(Counter)
    for result in results:
        if result is not None:
            for marker, status in result[2].items():
                per_marker[marker][status] += 1
    with open(outdir / "marker_stats_busco.tsv", "w", encoding="utf-8") as handle:
        handle.write("marker\tsearched\t" + "\t".join(s.lower() for s in STATUSES) + "\n")
        for marker in sorted(per_marker):
            c = per_marker[marker]
            handle.write(f"{marker}\t{sum(c.values())}\t" + "\t".join(str(c.get(s, 0)) for s in STATUSES) + "\n")
    return len(results), sum(r is not None for r in results)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("genomes"); parser.add_argument("outdir")
    parser.add_argument("--busco-qc", action="append", default=[],
                        help="BUSCO QC manifest, PATH or PATH@BASE (BASE: folder its relative busco_result paths are relative to); repeatable")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args(argv)
    with open(args.genomes, newline="", encoding="utf-8") as handle:
        genomes = list(csv.DictReader(handle, delimiter="\t"))
    n, nb = run(genomes, args.busco_qc, args.outdir, args.threads)
    print(f"{n:,} genomes; BUSCO result for {nb:,}")


if __name__ == "__main__":
    sys.exit(main())
