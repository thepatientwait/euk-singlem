#!/usr/bin/env python3
"""Benchmark inputs: choose genomes that have a published annotation, and take the genome's own relatives out of the references.

    benchmark_genomes.py select CONFIG.yaml GENOMES.tsv P10K_META.csv OUT.tsv [--per-refset 3]
    benchmark_genomes.py contigs GFF GENOME OUT.tsv
    benchmark_genomes.py filter-refs REFS.faa SPECIES.tab.gz OUT.faa --taxid 5874 --name "Theileria orientalis" [--exclude genus]

``select``: from the annotation genome list (``genomes.tsv``) keep the genomes that have a published annotation, within the size limits
of the config (``benchmark.min_genome_mb`` / ``max_genome_mb``), and take ``--per-refset`` of each refset (a reproducible hash order, so
the same genomes every time). Two sources:

* the P10K metadata (``GFF`` / ``Protein`` columns that are URLs): protists only (711 of 2,783 genomes have both);
* ``--refseq SUMMARY...``: NCBI RefSeq ``assembly_summary.txt`` files (``fungi``, ``protozoa``, ``plant``: the last has the green algae). A
  genome of the list qualifies when it is a latest, annotated RefSeq assembly (listed by its ``GCF_`` accession) or its ``gbrs_paired_asm`` GenBank twin with ``paired_asm_comp`` = identical (the GFF coordinates must fit the sequence we have);
  the files sit next to the FTP path (``<basename>_genomic.gff.gz``, ``<basename>_protein.faa.gz``). This brings in the fungi, which are
  most of the data and differ from protists (many introns, strong splice signals). RefSeq wins when a genome is in both sources.

Output columns: ``genome_acc, group, refset, genome_path, name, taxid, genus, genome_mb, gff_url, protein_url`` + provenance (B5):
``source`` (p10k / refseq), ``annotation_provider`` / ``annotation_name`` (RefSeq: who made the annotation, e.g. "NCBI RefSeq" or a copied
submitter annotation such as "DOE Joint Genome Institute"), ``bioproject``, ``pubmed_id``. JGI MycoCosm gene catalogues need a JGI login and
are not used.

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


REFSEQ_BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
PROVENANCE = ("source", "annotation_provider", "annotation_name", "bioproject", "pubmed_id")


def blank(value):
    return "" if value in (None, "na", "NA", "-", "") else value


def p10k_candidates(genomes, p10k_rows, min_mb=5.0, max_mb=150.0):
    """``{genome_acc: row}`` of the genomes that are in the P10K metadata with a GFF and a protein URL, within the size limits."""
    meta = {r["Accession"]: r for r in p10k_rows}
    out = {}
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
        out[g["genome_acc"]] = {
            "genome_acc": g["genome_acc"], "group": g["group"], "refset": g["refset"], "genome_path": g["genome_path"], "name": name,
            "taxid": g.get("taxid", ""), "genus": name.split()[0] if name else "", "genome_mb": mb,
            "gff_url": row["GFF"].strip(), "protein_url": row["Protein"].strip(), "source": "p10k", "annotation_provider": "", "annotation_name": "",
            "bioproject": "", "pubmed_id": ""}
    return out


def refseq_urls(ftp_path):
    """``(gff_url, protein_url)`` of a RefSeq assembly from its ``ftp_path`` (files are named ``<last folder>_genomic.gff.gz`` ...)."""
    base = ftp_path.rstrip("/")
    stem = base.rsplit("/", 1)[-1]
    return f"{base}/{stem}_genomic.gff.gz", f"{base}/{stem}_protein.faa.gz"


def refseq_candidates(genomes, summary_rows, min_mb=5.0, max_mb=150.0):
    """``{genome_acc: row}`` of the genomes whose GenBank accession is the ``gbrs_paired_asm`` of a latest, annotated RefSeq assembly.

    ``summary_rows``: dict rows of NCBI ``assembly_summary.txt`` files (the ``#assembly_accession`` header spelled ``assembly_accession``).
    """
    paired = {}
    for row in summary_rows:
        usable = (row.get("version_status", "latest") == "latest" and not blank(row.get("excluded_from_refseq", ""))
                  and blank(row.get("annotation_provider", "")) != "" and row.get("ftp_path", "").startswith("http"))
        if not usable:
            continue
        twin = blank(row.get("gbrs_paired_asm", ""))
        if twin.startswith("GCA_") and row.get("paired_asm_comp", "identical") == "identical":        # else the GFF coordinates do not fit the GenBank sequence
            paired[twin] = row
        if row.get("assembly_accession", "").startswith("GCF_"):          # the list may name the genome by its RefSeq accession
            paired[row["assembly_accession"]] = row
    out = {}
    for g in genomes:
        row = paired.get(g["genome_acc"])
        if row is None:
            continue
        try:
            mb = float(row.get("genome_size") or 0) / 1e6
        except ValueError:
            continue
        if not (min_mb <= mb <= max_mb) or int(float(row.get("protein_coding_gene_count") or 0)) == 0:
            continue
        gff, faa = refseq_urls(row["ftp_path"])
        name = row["organism_name"].strip()
        out[g["genome_acc"]] = {
            "genome_acc": g["genome_acc"], "group": g["group"], "refset": g["refset"], "genome_path": g["genome_path"], "name": name,
            "taxid": g.get("taxid", "") or row.get("taxid", ""), "genus": name.split()[0] if name else "", "genome_mb": round(mb, 2),
            "gff_url": gff, "protein_url": faa, "source": "refseq", "annotation_provider": blank(row.get("annotation_provider", "")),
            "annotation_name": blank(row.get("annotation_name", "")), "bioproject": blank(row.get("bioproject", "")), "pubmed_id": blank(row.get("pubmed_id", ""))}
    return out


def select(genomes, p10k_rows, per_refset=3, min_mb=5.0, max_mb=150.0, refseq_rows=None):
    """Genomes that have a published annotation; ``per_refset`` of each refset, in a reproducible order (RefSeq beats P10K)."""
    candidates = p10k_candidates(genomes, p10k_rows, min_mb, max_mb)
    candidates.update(refseq_candidates(genomes, refseq_rows or [], min_mb, max_mb))
    by_refset = defaultdict(list)
    for row in candidates.values():
        by_refset[row["refset"]].append(row)
    chosen = []
    for refset in sorted(by_refset):
        ordered = sorted(by_refset[refset], key=lambda r: hashlib.md5(r["genome_acc"].encode()).hexdigest())
        chosen += ordered[:per_refset]
    return chosen


def fasta_names(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        return [line[1:].split()[0] for line in handle if line.startswith(">")]


def gff_seqids(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    seen = set()
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            seen.add(line.split("\t", 1)[0])
    return seen


def contig_check(gff_ids, genome_names):
    """Do the sequence names of a published GFF belong to the genome file? A GenBank genome (``GG738845.1``) with the GFF of its RefSeq twin (``NW_003163326.1``) has none in common."""
    ids, names = set(gff_ids), set(genome_names)
    return {"gff_contigs": len(ids), "genome_contigs": len(names), "shared": len(ids & names), "share": round(len(ids & names) / len(ids), 4) if ids else 0.0}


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


def read_refseq(paths):
    """Rows of NCBI assembly_summary files (a ``##`` comment line, then the ``#assembly_accession`` header)."""
    rows = []
    for path in paths:
        with open(path, encoding="utf-8") as handle:
            lines = [l for l in handle if not l.startswith("##")]
        if lines:
            lines[0] = lines[0].lstrip("#")
            rows += list(csv.DictReader(lines, delimiter="\t"))
    return rows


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
    a.add_argument("--refseq", nargs="*", default=[], help="NCBI RefSeq assembly_summary.txt files (fungi, protozoa, plant)")
    c = sub.add_parser("contigs")
    c.add_argument("gff"); c.add_argument("genome"); c.add_argument("out")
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
                      float(cfg.get("min_genome_mb", 5)), float(cfg.get("max_genome_mb", 150)), read_refseq(args.refseq))
        columns = ["genome_acc", "group", "refset", "genome_path", "name", "taxid", "genus", "genome_mb", "gff_url", "protein_url", *PROVENANCE]
        with open(args.out, "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=columns, delimiter="\t")
            w.writeheader(); w.writerows(rows)
        print(f"{len(rows)} benchmark genomes ({sum(r['source'] == 'refseq' for r in rows)} RefSeq, {sum(r['source'] == 'p10k' for r in rows)} P10K): "
              + ", ".join(f"{k}={sum(1 for r in rows if r['refset'] == k)}" for k in sorted({r['refset'] for r in rows})))
    elif args.command == "contigs":
        row = contig_check(gff_seqids(args.gff), fasta_names(args.genome))
        with open(args.out, "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=list(row), delimiter="\t")
            w.writeheader(); w.writerow(row)
        print(f"contigs: {row['shared']} of the {row['gff_contigs']} sequence names of the GFF are in the genome ({row['genome_contigs']} sequences)"
              + ("  <-- MISMATCH: published-annotation numbers of this genome are meaningless" if row["share"] < 0.5 else ""))
    else:
        drop = organisms_to_drop(read_species(args.species), args.taxid, args.name, args.exclude)
        kept, dropped = filter_fasta(args.refs, args.out, drop)
        print(f"filter-refs: dropped {dropped:,} reference proteins of {len(drop)} organisms ({args.exclude} of {args.name}); kept {kept:,}")


if __name__ == "__main__":
    main()
