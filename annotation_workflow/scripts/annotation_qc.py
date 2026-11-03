#!/usr/bin/env python3
"""Per-genome and per-marker tables comparing the BUSCO set and the OrthoDB set.

    annotation_qc.py GENOMES.tsv OUTDIR --busco-qc QC.tsv@BASE [--busco-qc QC2.tsv@BASE2] --orthodb-dir DIR [--statuses Complete]

For every genome of the list it reads the BUSCO ``full_table.tsv`` (from the BUSCO QC manifests: columns
``genome_acc, busco_result``) and the OrthoDB run ``DIR/<group>/<acc>/run_orthodb/full_table.tsv`` and writes

* ``genome_stats.tsv``      per genome: counts of Complete / Duplicated / Fragmented / Missing for both sets and the number of
                            markers searched (``busco_n``, ``orthodb_n``; the OrthoDB number depends on the genome's refset);
* ``presence_busco.tsv.gz`` / ``presence_orthodb.tsv.gz``   ``genome_acc<TAB>marker`` for every marker found with one of
                            ``--statuses`` (default Complete: a single-copy hit), the input of select_markers.py;
* ``marker_stats_busco.tsv`` / ``marker_stats_orthodb.tsv``   per marker: in how many genomes it was searched and how often it was
                            Complete / Duplicated / Fragmented / Missing (its prevalence is complete / searched: OrthoDB markers are
                            searched only in the genomes of the refsets that contain them);
* ``clades.tsv``            ``genome_acc<TAB>refset`` (the clade used to weight genomes).

Genomes without a BUSCO or an OrthoDB result are listed with empty counts, so missing runs are visible.
"""
import argparse
import csv
import gzip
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


def summarise(table_path, statuses):
    """``(counts by status, markers searched, markers with one of statuses, {marker: status})`` or None when the file is absent."""
    if not table_path or not Path(table_path).is_file() or Path(table_path).stat().st_size == 0:
        return None
    rows = read_status_table(table_path)
    per_marker = {}
    rank = {s: i for i, s in enumerate(STATUSES)}
    for marker, status in rows:
        if marker not in per_marker or rank.get(status, 9) < rank.get(per_marker[marker], 9):
            per_marker[marker] = status
    counts = Counter(per_marker.values())
    present = sorted(m for m, s in per_marker.items() if s in statuses)
    return counts, len(per_marker), present, per_marker


def run(genomes, qc_manifests, orthodb_dir, outdir, statuses=("Complete",), threads=4):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    tables = busco_tables(qc_manifests)

    def work(row):
        acc = row["genome_acc"]
        odb = Path(orthodb_dir) / row["group"] / acc / "run_orthodb" / "full_table.tsv"
        b = summarise(tables.get(acc), statuses)
        o = summarise(odb, statuses)
        return row, b, o

    with ThreadPoolExecutor(max(1, threads)) as pool:
        results = list(pool.map(work, genomes))

    cols = ["group", "genome_acc", "phylum", "refset", "tax_status", "busco_n"] + [f"busco_{s.lower()}" for s in STATUSES] + \
           ["orthodb_n"] + [f"orthodb_{s.lower()}" for s in STATUSES]
    with open(outdir / "genome_stats.tsv", "w", newline="", encoding="utf-8") as handle, \
            gzip.open(outdir / "presence_busco.tsv.gz", "wt") as pb, gzip.open(outdir / "presence_orthodb.tsv.gz", "wt") as po, \
            open(outdir / "clades.tsv", "w", encoding="utf-8") as cl:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(cols)
        pb.write("genome_acc\tmarker\n")
        po.write("genome_acc\tmarker\n")
        cl.write("genome_acc\tclade\n")
        for row, b, o in results:
            line = [row["group"], row["genome_acc"], row["phylum"], row["refset"], row["tax_status"]]
            for result, out in ((b, pb), (o, po)):
                if result is None:
                    line += [""] * (1 + len(STATUSES))
                    continue
                counts, n, present, _ = result
                line += [n] + [counts.get(s, 0) for s in STATUSES]
                out.writelines(f"{row['genome_acc']}\t{m}\n" for m in present)
            writer.writerow(line)
            cl.write(f"{row['genome_acc']}\t{row['refset']}\n")
    for kind, index in (("busco", 1), ("orthodb", 2)):
        per_marker = defaultdict(Counter)
        for result in results:
            if result[index] is not None:
                for marker, status in result[index][3].items():
                    per_marker[marker][status] += 1
        with open(outdir / f"marker_stats_{kind}.tsv", "w", encoding="utf-8") as handle:
            handle.write("marker\tsearched\t" + "\t".join(s.lower() for s in STATUSES) + "\n")
            for marker in sorted(per_marker):
                c = per_marker[marker]
                handle.write(f"{marker}\t{sum(c.values())}\t" + "\t".join(str(c.get(s, 0)) for s in STATUSES) + "\n")
    return len(results), sum(r[1] is not None for r in results), sum(r[2] is not None for r in results)


def write_manifest(genomes, orthodb_dir, path, groups=None):
    """QC manifest of the OrthoDB runs in the layout the BUSCO consumers read (``group, genome_acc, busco_result, complete_count``).

    ``scripts/aggregate_busco_sequences.py`` (metapackage and tree workflows) takes this as its ``busco_manifest`` together
    with a marker list (param ``marker_list``), so the selected OrthoDB markers flow through the existing aggregation,
    peer copy selection and everything after it. Only genomes whose run exists are listed; ``groups`` restricts the groups
    (the metapackage does not use ``external``). ``busco_result`` paths are absolute.
    """
    n = 0
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("group\tgenome_acc\tbusco_result\tcomplete_count\n")
        for row in genomes:
            if groups is not None and row["group"] not in groups:
                continue
            table = (Path(orthodb_dir) / row["group"] / row["genome_acc"] / "run_orthodb" / "full_table.tsv").resolve()
            summary = summarise(table, ("Complete",))
            if summary is None:
                continue
            handle.write(f"{row['group']}\t{row['genome_acc']}\t{table}\t{summary[0].get('Complete', 0)}\n")
            n += 1
    return n


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("genomes"); parser.add_argument("outdir")
    parser.add_argument("--busco-qc", action="append", default=[],
                        help="BUSCO QC manifest, PATH or PATH@BASE (BASE: folder its relative busco_result paths are relative to); repeatable")
    parser.add_argument("--orthodb-dir", required=True)
    parser.add_argument("--statuses", default="Complete")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--manifest-out", default=None, help="also write a QC manifest of the OrthoDB runs (see write_manifest)")
    parser.add_argument("--manifest-groups", default=None, help="comma-separated groups for --manifest-out (default: all)")
    args = parser.parse_args(argv)
    with open(args.genomes, newline="", encoding="utf-8") as handle:
        genomes = list(csv.DictReader(handle, delimiter="\t"))
    n, nb, no = run(genomes, args.busco_qc, args.orthodb_dir, args.outdir, tuple(args.statuses.split(",")), args.threads)
    print(f"{n:,} genomes; BUSCO result for {nb:,}, OrthoDB result for {no:,}")
    if args.manifest_out:
        groups = set(args.manifest_groups.split(",")) if args.manifest_groups else None
        print(f"manifest: {write_manifest(genomes, args.orthodb_dir, args.manifest_out, groups):,} OrthoDB runs -> {args.manifest_out}")


if __name__ == "__main__":
    sys.exit(main())
