#!/usr/bin/env python3
"""Which genomes can serve as a truth-rich benchmark genome? (public RNA-seq, RefSeq/curated annotation)

    scan_truth_sources.py CONFIG.yaml OUTDIR [--root ..] [--threads 8] [--stages candidates,taxonomy,ena,ncbi,report]

Stages (each caches its result in OUTDIR, so a rerun only does what is missing; delete a file to redo a stage):

* ``candidates``: the genomes of the metapackage that can be benchmarked: ``complete`` taxonomy, phylum not in
  ``skip_phyla``, not a transcriptome. -> ``candidates.tsv``
* ``taxonomy``: roll each genome's tax id up to its species (NCBI taxdump ``nodes.dmp``), so that strain-level ids
  find the RNA-seq of the species. -> ``species_of_taxid.tsv``
* ``ena``: public RNA-seq runs per species (ENA portal API, ``tax_tree(species)``, ``library_strategy=RNA-Seq``).
  Count first, then run details (platform, layout, bases, study, sample) of the species that have any. -> ``ena_rnaseq.tsv``
* ``ncbi``: genomes with a RefSeq annotation (the genome's own accession is a RefSeq ``GCF_`` assembly, or it is the ``gbrs_paired_asm`` GenBank twin of
  one in the RefSeq assembly summary; before Nov 6 only the twin form was found, so the 341 ``GCF_`` genomes counted as having none), and the P10K / JGI
  annotation flags. -> ``annotation_flags.tsv``
* ``report``: per-genome table ``scan.tsv``, per-family ``family_summary.tsv`` and a short text summary per phylum.

Truth levels (thresholds are arguments of ``report``): ``junction_split`` = at least two short-read runs with >= 0.5 Gbp each (one set of
runs can train a tool, a different set judges it); ``long_read`` = any Nanopore / PacBio RNA run; ``refseq`` = RefSeq annotation;
``curated`` = RefSeq, or a JGI genome with a publication, or a P10K genome with a published GFF.
"""
import argparse
import csv
import io
import json
import os
import ssl
import sys
import tarfile
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import yaml

ENA = "https://www.ebi.ac.uk/ena/portal/api"
TAXDUMP = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
REFSEQ_SUMMARY = "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/assembly_summary_refseq.txt"
LONG_READ = {"OXFORD_NANOPORE", "PACBIO_SMRT"}
CA_BUNDLE = "/etc/pki/tls/certs/ca-bundle.crt"
RUN_FIELDS = "run_accession,study_accession,sample_accession,instrument_platform,library_layout,library_source,base_count"


def http_get(url, retries=5, timeout=120):
    context = ssl.create_default_context(cafile=CA_BUNDLE) if os.path.exists(CA_BUNDLE) else None
    last = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout, context=context) as response:
                return response.read()
        except Exception as exc:  # network errors, 429, 5xx
            last = exc
            time.sleep(2 ** attempt)
    raise RuntimeError(f"{url}: {last}")


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, columns):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def stage_candidates(cfg, root, out):
    meta = root / cfg["genomes"].get("metapackage_root", "../metapackage_workflow") / "outputs" / "metadata"
    skip = set(cfg.get("skip_phyla", []))
    taxonomy = {r["acc"]: r for r in read_tsv(meta / "taxonomy" / "taxonomy_mapping.tsv")}
    rows = []
    for m in read_tsv(meta / "manifests" / "unified_download_manifest.tsv"):
        t = taxonomy.get(m["genome_acc"])
        if not t or t["tax_status"] != "complete" or t["phylum"] in skip or m["group"] == "tsa":
            continue
        rows.append({"genome_acc": m["genome_acc"], "group": m["group"], "taxid": m["tax_id"],
                     **{k: t[k] for k in ("phylum", "class", "order", "family", "genus", "species")}})
    write_tsv(out / "candidates.tsv", rows, ["genome_acc", "group", "taxid", "phylum", "class", "order", "family", "genus", "species"])
    print(f"candidates: {len(rows)} genomes, {len({r['family'] for r in rows})} families")


def stage_taxonomy(out):
    wanted = {r["taxid"] for r in read_tsv(out / "candidates.tsv") if r["taxid"]}
    print(f"taxonomy: downloading taxdump for {len(wanted)} tax ids")
    data = http_get(TAXDUMP, timeout=600)
    parent, rank = {}, {}
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tar:
        for line in io.TextIOWrapper(tar.extractfile("nodes.dmp"), encoding="utf-8"):
            parts = [p.strip() for p in line.split("|")]
            parent[parts[0]], rank[parts[0]] = parts[1], parts[2]
    rows = []
    for taxid in sorted(wanted):
        node, species = taxid, ""
        for _ in range(60):
            if rank.get(node) == "species":
                species = node
                break
            if node == parent.get(node) or node not in parent:
                break
            node = parent[node]
        rows.append({"taxid": taxid, "species_taxid": species or taxid, "found_species": "yes" if species else "no"})
    write_tsv(out / "species_of_taxid.tsv", rows, ["taxid", "species_taxid", "found_species"])
    print(f"taxonomy: {sum(r['found_species'] == 'yes' for r in rows)} of {len(rows)} rolled up to a species")


def ena_query(taxid):
    return f'tax_tree({taxid}) AND library_strategy="RNA-Seq" AND library_source="TRANSCRIPTOMIC"'


def ena_count(taxid):
    url = f"{ENA}/count?result=read_run&query={urllib.parse.quote(ena_query(taxid))}"
    return int(http_get(url).decode().split()[-1])


def ena_runs(taxid, limit):
    url = (f"{ENA}/search?result=read_run&query={urllib.parse.quote(ena_query(taxid))}"
           f"&fields={RUN_FIELDS}&limit={limit}&format=tsv")
    text = http_get(url, timeout=300).decode()
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def summarise_runs(runs):
    short = [r for r in runs if r["instrument_platform"] not in LONG_READ]
    long_ = [r for r in runs if r["instrument_platform"] in LONG_READ]
    gb = lambda rs: sum(float(r["base_count"] or 0) for r in rs) / 1e9
    return {
        "n_runs_listed": len(runs),
        "short_runs": len(short), "short_gbp": round(gb(short), 2),
        "short_runs_ge_0.5gbp": sum(float(r["base_count"] or 0) >= 5e8 for r in short),
        "short_studies": len({r["study_accession"] for r in short}),
        "short_samples": len({r["sample_accession"] for r in short}),
        "long_runs": len(long_), "long_gbp": round(gb(long_), 2),
    }


def stage_ena(out, threads, limit):
    species = sorted({r["species_taxid"] for r in read_tsv(out / "species_of_taxid.tsv")})
    path = out / "ena_rnaseq.tsv"
    done = {r["species_taxid"]: r for r in read_tsv(path)} if path.exists() else {}
    todo = [s for s in species if s not in done]
    print(f"ena: {len(species)} species, {len(todo)} to query")
    columns = ["species_taxid", "ena_runs", "n_runs_listed", "short_runs", "short_gbp", "short_runs_ge_0.5gbp", "short_studies",
               "short_samples", "long_runs", "long_gbp"]

    def one(taxid):
        n = ena_count(taxid)
        row = {"species_taxid": taxid, "ena_runs": n}
        if n:
            row.update(summarise_runs(ena_runs(taxid, limit)))
        return row

    handle = open(path, "a", newline="", encoding="utf-8")
    writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", restval=0)
    if not done:
        writer.writeheader()
    with ThreadPoolExecutor(threads) as pool:
        for i, row in enumerate(pool.map(one, todo), 1):
            writer.writerow(row)
            if i % 200 == 0:
                handle.flush()
                print(f"  {i}/{len(todo)}", flush=True)
    handle.close()


def refseq_accessions(text):
    """``(paired, own)`` from NCBI's RefSeq ``assembly_summary_refseq.txt``: the GenBank twins (``gbrs_paired_asm``, e.g. ``GCA_000165345.1``) and the
    RefSeq accessions themselves (``GCF_...``). A metapackage genome can be listed under either form, and both have the RefSeq annotation."""
    paired, own = set(), set()
    for row in csv.reader((l for l in text.splitlines() if not l.startswith("##")), delimiter="\t"):
        if not row or row[0] == "#assembly_accession":
            continue
        if row[0].startswith("GCF_"):
            own.add(row[0])
        if len(row) > 17 and row[17].startswith("GCA_"):
            paired.add(row[17])
    return paired, own


def stage_ncbi(cfg, root, out):
    candidates = {r["genome_acc"] for r in read_tsv(out / "candidates.tsv")}
    print("ncbi: RefSeq assembly summary")
    paired, own = refseq_accessions(http_get(REFSEQ_SUMMARY, timeout=600).decode())
    meta = root / cfg["genomes"].get("metapackage_root", "../metapackage_workflow") / "outputs" / "metadata" / "source"
    p10k = {}
    with open(meta / "p10k" / "p10k_meta.csv", newline="", encoding="utf-8") as handle:
        for r in csv.DictReader(handle):
            p10k[r["Accession"]] = r
    jgi_pub = {}
    for name in ("fungi", "algae"):
        with open(meta / "jgi" / f"{name}_meta.csv", newline="", encoding="utf-8", errors="replace") as handle:
            for r in csv.DictReader(handle):
                jgi_pub[r["portal"]] = (r.get("is published") == "Y", r.get("pubmed id(s)", ""), r.get("numberof genes", ""))
    rows = []
    for acc in sorted(candidates):
        r = p10k.get(acc, {})
        published, pubmed, genes = jgi_pub.get(acc, (False, "", ""))
        rows.append({
            "genome_acc": acc,
            "refseq_pair": "yes" if acc in paired or acc in own else "no",
            "p10k_gff": "yes" if r.get("GFF", "").startswith("http") else "no",
            "p10k_refseq_gff": "yes" if r.get("RefSeq GFF", "").startswith("http") else "no",
            "jgi_published": "yes" if published else "no", "jgi_pubmed": pubmed, "jgi_genes": genes,
        })
    write_tsv(out / "annotation_flags.tsv", rows, ["genome_acc", "refseq_pair", "p10k_gff", "p10k_refseq_gff", "jgi_published", "jgi_pubmed", "jgi_genes"])
    print(f"ncbi: {sum(r['refseq_pair'] == 'yes' for r in rows)} candidates have a RefSeq pair")


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def stage_report(out, min_runs, min_gbp):
    candidates = read_tsv(out / "candidates.tsv")
    species_of = {r["taxid"]: r["species_taxid"] for r in read_tsv(out / "species_of_taxid.tsv")}
    ena = {r["species_taxid"]: r for r in read_tsv(out / "ena_rnaseq.tsv")}
    flags = {r["genome_acc"]: r for r in read_tsv(out / "annotation_flags.tsv")}
    rows = []
    for c in candidates:
        e = ena.get(species_of.get(c["taxid"], c["taxid"]), {})
        f = flags.get(c["genome_acc"], {})
        usable = int(to_float(e.get("short_runs_ge_0.5gbp"))) >= min_runs and to_float(e.get("short_gbp")) >= min_gbp
        long_read = to_float(e.get("long_runs")) > 0
        refseq = f.get("refseq_pair") == "yes"
        curated = refseq or (f.get("jgi_published") == "yes") or f.get("p10k_refseq_gff") == "yes" or f.get("p10k_gff") == "yes"
        rows.append({**c, "ena_runs": e.get("ena_runs", 0), "short_gbp": e.get("short_gbp", 0), "short_runs_ge_0.5gbp": e.get("short_runs_ge_0.5gbp", 0),
                     "short_studies": e.get("short_studies", 0), "long_runs": e.get("long_runs", 0),
                     "junction_split": "yes" if usable else "no", "long_read": "yes" if long_read else "no",
                     "refseq": "yes" if refseq else "no", "curated": "yes" if curated else "no",
                     "any_truth": "yes" if (usable or long_read or curated) else "no"})
    columns = list(rows[0].keys())
    write_tsv(out / "scan.tsv", rows, columns)

    families = defaultdict(lambda: Counter())
    phylum_of = {}
    for r in rows:
        key = (r["phylum"], r["family"])
        phylum_of[key] = r["phylum"]
        fam = families[key]
        fam["genomes"] += 1
        for k in ("junction_split", "long_read", "refseq", "curated", "any_truth"):
            fam[k] += r[k] == "yes"
    fam_rows = [{"phylum": p, "family": f, **{k: v for k, v in fam.items()}} for (p, f), fam in sorted(families.items())]
    write_tsv(out / "family_summary.tsv", fam_rows, ["phylum", "family", "genomes", "junction_split", "long_read", "refseq", "curated", "any_truth"])

    by_phylum = defaultdict(lambda: Counter())
    for fr in fam_rows:
        c = by_phylum[fr["phylum"]]
        c["families"] += 1
        c["genomes"] += fr["genomes"]
        for k in ("junction_split", "long_read", "refseq", "curated", "any_truth"):
            c["fam_" + k] += fr[k] > 0
    lines = [f"thresholds: >= {min_runs} short-read runs with >= 0.5 Gbp each and >= {min_gbp} Gbp in total",
             f"{'phylum':<22}{'families':>9}{'genomes':>9}{'fam:rna':>9}{'fam:long':>9}{'fam:refseq':>11}{'fam:curated':>12}{'fam:any':>9}"]
    total = Counter()
    for phylum, c in sorted(by_phylum.items(), key=lambda kv: -kv[1]["genomes"]):
        lines.append(f"{phylum:<22}{c['families']:>9}{c['genomes']:>9}{c['fam_junction_split']:>9}{c['fam_long_read']:>9}"
                     f"{c['fam_refseq']:>11}{c['fam_curated']:>12}{c['fam_any_truth']:>9}")
        total.update(c)
    lines.append(f"{'TOTAL':<22}{total['families']:>9}{total['genomes']:>9}{total['fam_junction_split']:>9}{total['fam_long_read']:>9}"
                 f"{total['fam_refseq']:>11}{total['fam_curated']:>12}{total['fam_any_truth']:>9}")
    text = "\n".join(lines)
    (out / "summary.txt").write_text(text + "\n", encoding="utf-8")
    print(text)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("config")
    parser.add_argument("outdir")
    parser.add_argument("--root", default=".")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--ena-limit", type=int, default=3000)
    parser.add_argument("--min-runs", type=int, default=2)
    parser.add_argument("--min-gbp", type=float, default=1.0)
    parser.add_argument("--stages", default="candidates,taxonomy,ena,ncbi,report")
    args = parser.parse_args(argv)
    cfg = yaml.safe_load(open(args.config, encoding="utf-8"))
    root, out = Path(args.root).resolve(), Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    stages = args.stages.split(",")
    if "candidates" in stages and not (out / "candidates.tsv").exists():
        stage_candidates(cfg, root, out)
    if "taxonomy" in stages and not (out / "species_of_taxid.tsv").exists():
        stage_taxonomy(out)
    if "ena" in stages:
        stage_ena(out, args.threads, args.ena_limit)
    if "ncbi" in stages and not (out / "annotation_flags.tsv").exists():
        stage_ncbi(cfg, root, out)
    if "report" in stages:
        stage_report(out, args.min_runs, args.min_gbp)


if __name__ == "__main__":
    sys.exit(main())
