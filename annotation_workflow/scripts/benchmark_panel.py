#!/usr/bin/env python3
"""Benchmark v2 panels: which genomes are annotated by every candidate tool and scored against the truth? (TODO V2, B5)

    benchmark_panel.py select --scan scan.tsv --flags annotation_flags.tsv --stats genome_assembly_stats.tsv --out panel.tsv [--genomes all_genomes.tsv]
                              [--panel-a 60] [--panel-b 250] [--seed 1] [--min-mb 5] [--max-mb 250] [--min-n50 20000]
    benchmark_panel.py discovery --scan ... --flags ... --stats ... [--genomes ...] --out discovery.tsv [--genera-per-family 3]
    benchmark_panel.py provenance panel.tsv out.tsv [--only-panel A]

``select`` needs the output of ``scan_truth_sources.py`` (``scan.tsv``, ``annotation_flags.tsv``) and the metapackage's
``genome_assembly_stats.tsv``. One genome per family, two panels:

* **A, truth-rich** (``--panel-a`` families): only families that have a genome with independent intron truth, i.e. RNA-seq runs that can
  be split into a training and a judging set (``rna`` in the tier; ``--allow-no-rna`` also accepts long reads and published annotations). Families are drawn at random within each phylum (seeded) with a quota per phylum: one for
  every phylum that has an eligible family, the rest in proportion to the number of eligible families (capped by that number). In a
  chosen family the genome with the best truth is taken (``truth_tier``), then the better assembly (level, contig N50).
* **B, tree-wide** (``--panel-b`` families): random families of every phylum (same quota rule, panel A genomes excluded, families not
  in A first), a random genome per family among the eligible ones. No truth is needed: reference-free metrics and the check that the
  winner of A generalises.

Eligible = genome size within ``--min-mb`` .. ``--max-mb`` (heavy tools are run on panel A) and a contig N50 of at least ``--min-n50``
when the N50 is known (JGI-metadata genomes have none: kept). Everything is deterministic for a given seed: the order of families and
genomes comes from a hash of ``seed:id``, not from a random generator.

``truth_tier`` (best first): ``refseq+rna`` (RefSeq annotation and >= 2 splittable short-read runs), ``refseq``, ``curated+rna``, ``rna``,
``curated`` (JGI genome with a publication, or a P10K genome with a published GFF), ``long_read``. ``rna`` is the independent truth
(splice junctions from runs no tool saw); the annotation tiers are the published yardstick.

``discovery`` is a third set (D) for finding marker families from the data itself (see ``discover_markers.py``): every family, up to
``--genera-per-family`` genera of each, one genome per genus.

``provenance`` adds where the annotation came from (B5): NCBI Datasets' assembly report gives the BioProject, the annotation
``pipeline`` / ``method`` (RefSeq: Gnomon / the Eukaryotic Annotation Pipeline), sequencing technology and assembly method; JGI genomes
carry the PubMed id of their publication from the scan. A genome whose truth is the RefSeq annotation takes the annotation fields from its RefSeq twin
(``paired_accession``, recorded as ``annotation_accession``); ``annotation_name`` / ``annotation_provider`` exist for old annotations, ``pipeline`` /
``method`` only for recent ones. Failed lookups are left empty (the NCBI API is not always reachable).
"""
import argparse
import csv
import hashlib
import json
import math
import os
import ssl
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

TIERS = ["refseq+rna", "refseq", "curated+rna", "rna", "curated", "long_read"]
RNA_TIERS = {"refseq+rna", "curated+rna", "rna"}
LEVEL_RANK = {"Complete Genome": 4, "Chromosome": 3, "Scaffold": 2, "Contig": 1}
DISCOVERY_EXTRA = ["genus_rank", "genera_sampled", "genera_in_family"]
COLUMNS = ["panel", "genome_acc", "group", "refset", "genome_path", "phylum", "class", "order", "family", "genus", "species", "taxid", "genome_mb", "contig_n50",
           "assembly_level", "refseq_category", "truth_tier", "refseq", "curated", "junction_split", "long_read", "short_gbp", "short_studies",
           "ena_runs", "annotation_source", "annotation_pubmed", "bioproject", "annotation_accession", "annotation_name", "annotation_provider", "annotation_pipeline", "annotation_method",
           "sequencing_tech", "assembly_method"]
CA_BUNDLE = "/etc/pki/tls/certs/ca-bundle.crt"


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def stable_hash(seed, key):
    return hashlib.sha1(f"{seed}:{key}".encode()).hexdigest()


def truth_tier(scan_row):
    """Best truth label of a genome, or ``""`` when it has none."""
    refseq, curated = scan_row.get("refseq") == "yes", scan_row.get("curated") == "yes"
    rna, long_read = scan_row.get("junction_split") == "yes", scan_row.get("long_read") == "yes"
    if refseq and rna:
        return "refseq+rna"
    if refseq:
        return "refseq"
    if curated and rna:
        return "curated+rna"
    if rna:
        return "rna"
    if curated:
        return "curated"
    if long_read:
        return "long_read"
    return ""


def annotation_source(flags_row):
    if flags_row.get("refseq_pair") == "yes":
        return "refseq"
    if flags_row.get("jgi_published") == "yes":
        return "jgi"
    if flags_row.get("p10k_gff") == "yes" or flags_row.get("p10k_refseq_gff") == "yes":
        return "p10k"
    return ""


def number(value, default=0.0):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def merge(scan, flags, stats, genomes=()):
    """One record per genome of the scan, with its flags and assembly statistics (genomes without statistics are dropped) and, when the
    annotation workflow's genome list is given, its ``genome_path`` and ``refset``."""
    flag_by, stat_by = {r["genome_acc"]: r for r in flags}, {r["genome_acc"]: r for r in stats}
    genome_by = {r["genome_acc"]: r for r in genomes}
    out = []
    for row in scan:
        acc = row["genome_acc"]
        if acc not in stat_by:
            continue
        s, f = stat_by[acc], flag_by.get(acc, {})
        rec = dict(row)
        rec.update({"genome_path": genome_by.get(acc, {}).get("genome_path", ""), "refset": genome_by.get(acc, {}).get("refset", "")})
        rec.update({"genome_mb": round(number(s.get("size_bp")) / 1e6, 2), "contig_n50": int(number(s.get("contig_n50"))),
                    "assembly_level": s.get("assembly_level", ""), "refseq_category": s.get("refseq_category", ""),
                    "truth_tier": truth_tier(row), "annotation_source": annotation_source(f), "annotation_pubmed": f.get("jgi_pubmed", "")})
        out.append(rec)
    return out


def eligible(rec, min_mb, max_mb, min_n50):
    if not (min_mb <= rec["genome_mb"] <= max_mb):
        return False
    return rec["contig_n50"] == 0 or rec["contig_n50"] >= min_n50       # N50 0 = unknown (JGI metadata): kept


def quality_key(rec, seed):
    """Sort key, best first: truth tier, assembly level, contig N50, NCBI reference genome, then a seeded hash."""
    tier = TIERS.index(rec["truth_tier"]) if rec["truth_tier"] else len(TIERS)
    return (tier, -LEVEL_RANK.get(rec["assembly_level"], 0), -rec["contig_n50"], rec["refseq_category"] == "", stable_hash(seed, rec["genome_acc"]))


def allocate(available, total):
    """Quota per phylum: ``available`` is ``{phylum: eligible families}``. One each (largest phyla first when ``total`` is smaller than
    the number of phyla), the rest in proportion to the number of families (largest remainder), never above what a phylum has."""
    total = min(total, sum(available.values()))
    phyla = sorted(available, key=lambda p: (-available[p], p))
    quota = {p: 0 for p in phyla}
    for p in phyla[:total]:
        quota[p] = 1
    left = total - sum(quota.values())
    while left > 0:
        room = {p: available[p] - quota[p] for p in phyla if available[p] > quota[p]}
        if not room:
            break
        weight = sum(available[p] for p in room)
        share = {p: left * available[p] / weight for p in room}
        add = {p: min(room[p], int(math.floor(share[p]))) for p in room}
        if sum(add.values()) == 0:                    # hand out the remainder one by one, largest fraction first
            for p in sorted(room, key=lambda p: (-(share[p] - math.floor(share[p])), p))[:left]:
                add[p] = 1
        for p, n in add.items():
            quota[p] += n
        left = total - sum(quota.values())
    return quota


def pick_families(families, quota, seed):
    """``families``: ``{phylum: [family, ...]}``. Per phylum the first ``quota`` families in a seeded random order."""
    chosen = []
    for phylum, n in sorted(quota.items()):
        order = sorted(families.get(phylum, []), key=lambda f: stable_hash(seed, f"family:{f}"))
        chosen += order[:n]
    return chosen


def select_panels(records, panel_a=60, panel_b=250, seed=1, min_mb=5.0, max_mb=250.0, min_n50=20000, require_rna=True):
    """``[record, ...]`` with a ``panel`` key (``A`` or ``B``); see the module docstring."""
    ok_tier = (lambda r: r["truth_tier"] in RNA_TIERS) if require_rna else (lambda r: bool(r["truth_tier"]))
    pool = [r for r in records if r["family"] and eligible(r, min_mb, max_mb, min_n50)]
    by_family = defaultdict(list)
    for r in pool:
        by_family[r["family"]].append(r)
    phylum_of = {f: rs[0]["phylum"] for f, rs in by_family.items()}

    def families_by_phylum(names):
        out = defaultdict(list)
        for f in names:
            out[phylum_of[f]].append(f)
        return out

    with_truth = [f for f, rs in by_family.items() if any(ok_tier(r) for r in rs)]
    fam_a = families_by_phylum(with_truth)
    chosen_a = pick_families(fam_a, allocate({p: len(v) for p, v in fam_a.items()}, panel_a), seed)
    out = []
    for f in sorted(chosen_a):
        best = min((r for r in by_family[f] if ok_tier(r)), key=lambda r: quality_key(r, seed))
        out.append({**best, "panel": "A"})
    used = {r["genome_acc"] for r in out}
    in_a = set(chosen_a)
    # B: families outside A first; if there are not enough, the A families again with another genome
    fresh = families_by_phylum([f for f in by_family if f not in in_a])
    chosen_b = pick_families(fresh, allocate({p: len(v) for p, v in fresh.items()}, panel_b), seed + 1)
    for f in sorted(chosen_b):
        genome = min(by_family[f], key=lambda r: stable_hash(seed, f"B:{r['genome_acc']}"))
        out.append({**genome, "panel": "B"})
    short = panel_b - len(chosen_b)
    if short > 0:
        again = families_by_phylum([f for f in in_a if len([r for r in by_family[f] if r["genome_acc"] not in used]) > 0])
        extra = pick_families(again, allocate({p: len(v) for p, v in again.items()}, short), seed + 2)
        for f in sorted(extra):
            genome = min((r for r in by_family[f] if r["genome_acc"] not in used), key=lambda r: stable_hash(seed, f"B:{r['genome_acc']}"))
            out.append({**genome, "panel": "B"})
    return out


def select_discovery(records, genera_per_family=3, seed=1, min_mb=5.0, max_mb=250.0, min_n50=20000, max_families=0):
    """Marker discovery set: every family with an eligible genome, up to ``genera_per_family`` genera of it, ONE genome per genus.

    The genera of a family are taken in a seeded random order; in a genus the genome with the best assembly (level, contig N50, NCBI reference
    genome, then a seeded hash) is used. Several genera per family are the point: an orthologous group found in one genus but not in its relatives
    is not a stable marker, so ``discover_markers.py`` scores how often a group seen in a family is seen in all its sampled genera.
    Rows carry ``panel`` = ``D``, ``genus_rank`` (1..n within the family), ``genera_sampled`` and ``genera_in_family`` (eligible genera there).
    ``max_families`` > 0 keeps that many families (seeded, phylum quotas as for panels A / B).
    """
    pool = [r for r in records if r["family"] and r["genus"] and eligible(r, min_mb, max_mb, min_n50)]
    by_family = defaultdict(lambda: defaultdict(list))
    for r in pool:
        by_family[r["family"]][r["genus"]].append(r)
    phylum_of = {f: next(iter(g.values()))[0]["phylum"] for f, g in by_family.items()}
    families = sorted(by_family)
    if max_families and max_families < len(families):
        grouped = defaultdict(list)
        for f in families:
            grouped[phylum_of[f]].append(f)
        families = pick_families(grouped, allocate({p: len(v) for p, v in grouped.items()}, max_families), seed)
    out = []
    for f in sorted(families):
        genera = sorted(by_family[f], key=lambda g: stable_hash(seed, f"genus:{f}:{g}"))[:genera_per_family]
        for rank, genus in enumerate(genera, 1):
            best = min(by_family[f][genus], key=lambda r: (-LEVEL_RANK.get(r["assembly_level"], 0), -r["contig_n50"], r["refseq_category"] == "",
                                                           stable_hash(seed, r["genome_acc"])))
            out.append({**best, "panel": "D", "genus_rank": rank, "genera_sampled": len(genera), "genera_in_family": len(by_family[f])})
    return out


def write_panel(rows, path, extra=()):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS + list(extra), delimiter="\t", extrasaction="ignore", restval="")
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda r: (r["panel"], r["phylum"], r["family"], r.get("genus_rank", 0))))


def discovery_summary(rows):
    families = defaultdict(list)
    for r in rows:
        families[r["family"]].append(r)
    sizes = defaultdict(int)
    for f in families.values():
        sizes[len(f)] += 1
    by_phylum = defaultdict(lambda: [0, 0])
    for f, rs in families.items():
        by_phylum[rs[0]["phylum"]][0] += 1
        by_phylum[rs[0]["phylum"]][1] += len(rs)
    lines = [f"discovery set: {len(rows)} genomes in {len(families)} families", "genera per family: " + ", ".join(f"{n}: {sizes[n]}" for n in sorted(sizes)), "",
             f"{'phylum':26} {'families':>8} {'genomes':>8}"]
    for p in sorted(by_phylum, key=lambda p: (-by_phylum[p][1], p)):
        lines.append(f"{p:26} {by_phylum[p][0]:>8} {by_phylum[p][1]:>8}")
    return "\n".join(lines)


def summary(rows):
    by = defaultdict(lambda: defaultdict(int))
    for r in rows:
        by[r["phylum"]][r["panel"]] += 1
    lines = [f"{'phylum':26} {'A':>4} {'B':>4}"]
    for phylum in sorted(by, key=lambda p: (-sum(by[p].values()), p)):
        lines.append(f"{phylum:26} {by[phylum]['A']:>4} {by[phylum]['B']:>4}")
    tiers = defaultdict(int)
    for r in rows:
        if r["panel"] == "A":
            tiers[r["truth_tier"]] += 1
    lines.append("")
    lines.append("panel A truth tiers: " + ", ".join(f"{t} {tiers[t]}" for t in TIERS if tiers[t]))
    lines.append(f"panel A {sum(r['panel'] == 'A' for r in rows)} genomes, panel B {sum(r['panel'] == 'B' for r in rows)} genomes")
    return "\n".join(lines)


# --- provenance (B5) -----------------------------------------------------------------------------------------------------------------

def parse_report(report):
    """Provenance fields from one NCBI Datasets genome ``dataset_report``."""
    info = report.get("assembly_info", {}) or {}
    annotation = report.get("annotation_info", {}) or {}
    lineage = info.get("bioproject_lineage") or []
    projects = [p.get("accession", "") for entry in lineage for p in entry.get("bioprojects", [])]
    return {"bioproject": ";".join(dict.fromkeys(p for p in projects if p)), "annotation_name": annotation.get("name", ""), "annotation_provider": annotation.get("provider", ""),
            "annotation_pipeline": annotation.get("pipeline", ""),
            "annotation_method": annotation.get("method", ""), "sequencing_tech": info.get("sequencing_tech", ""),
            "assembly_method": info.get("assembly_method", "")}


def fetch_report(accession, retries=3, pause=2.0, urlopen=None):
    """The NCBI Datasets ``dataset_report`` of an assembly, or ``None`` after ``retries`` failures (``urlopen(request, timeout)`` for tests)."""
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{accession}/dataset_report"
    context = ssl.create_default_context(cafile=CA_BUNDLE) if os.path.exists(CA_BUNDLE) else None
    open_url = urlopen or (lambda request, timeout: urllib.request.urlopen(request, context=context, timeout=timeout))
    for attempt in range(retries):
        try:
            with open_url(urllib.request.Request(url, headers={"accept": "application/json"}), 60) as response:
                reports = json.load(response).get("reports") or []
            return reports[0] if reports else None
        except Exception:
            time.sleep(pause * (attempt + 1))
    return None


def add_provenance(rows, fetch=fetch_report, only=None):
    done = 0
    for r in rows:
        if only and r["panel"] != only:
            continue
        if not r["genome_acc"].startswith("GC"):           # JGI ids (Aalte1): the PubMed id of the scan is the provenance
            continue
        report = fetch(r["genome_acc"])
        if report:
            r.update({k: v for k, v in parse_report(report).items() if v})
            done += 1
            paired = report.get("paired_accession", "") or ""
            if paired.startswith("GCF") and r.get("annotation_source") == "refseq":   # the truth is the RefSeq annotation: describe that one, not the submitter's
                twin = fetch(paired)
                if twin:
                    r.update({k: v for k, v in parse_report(twin).items() if v and k.startswith("annotation_")})
                    r["annotation_accession"] = paired
    return done


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    s = sub.add_parser("select")
    s.add_argument("--scan", required=True); s.add_argument("--flags", required=True); s.add_argument("--stats", required=True)
    s.add_argument("--genomes", default=None, help="the annotation workflow's genome list (build_genome_list.py): adds genome_path and refset")
    s.add_argument("--out", required=True); s.add_argument("--summary", default=None)
    s.add_argument("--panel-a", type=int, default=60); s.add_argument("--panel-b", type=int, default=250)
    s.add_argument("--seed", type=int, default=1)
    s.add_argument("--min-mb", type=float, default=5.0); s.add_argument("--max-mb", type=float, default=250.0)
    s.add_argument("--min-n50", type=int, default=20000)
    s.add_argument("--allow-no-rna", action="store_true", help="panel A may use families with only a published annotation or long reads")
    d = sub.add_parser("discovery", help="marker discovery set: up to N genera per family, one genome per genus")
    d.add_argument("--scan", required=True); d.add_argument("--flags", required=True); d.add_argument("--stats", required=True)
    d.add_argument("--genomes", default=None); d.add_argument("--out", required=True); d.add_argument("--summary", default=None)
    d.add_argument("--genera-per-family", type=int, default=3); d.add_argument("--max-families", type=int, default=0)
    d.add_argument("--seed", type=int, default=1)
    d.add_argument("--min-mb", type=float, default=5.0); d.add_argument("--max-mb", type=float, default=250.0)
    d.add_argument("--min-n50", type=int, default=20000)
    p = sub.add_parser("provenance")
    p.add_argument("panel"); p.add_argument("out"); p.add_argument("--only-panel", default=None, choices=["A", "B"])
    args = parser.parse_args(argv)
    if args.command == "select":
        records = merge(read_tsv(args.scan), read_tsv(args.flags), read_tsv(args.stats), read_tsv(args.genomes) if args.genomes else ())
        rows = select_panels(records, args.panel_a, args.panel_b, args.seed, args.min_mb, args.max_mb, args.min_n50,
                             not args.allow_no_rna)
        write_panel(rows, args.out)
        text = summary(rows)
        if args.summary:
            Path(args.summary).write_text(text + "\n")
        print(text)
    elif args.command == "discovery":
        records = merge(read_tsv(args.scan), read_tsv(args.flags), read_tsv(args.stats), read_tsv(args.genomes) if args.genomes else ())
        rows = select_discovery(records, args.genera_per_family, args.seed, args.min_mb, args.max_mb, args.min_n50, args.max_families)
        write_panel(rows, args.out, DISCOVERY_EXTRA)
        text = discovery_summary(rows)
        if args.summary:
            Path(args.summary).write_text(text + "\n")
        print(text)
    else:
        rows = read_tsv(args.panel)
        n = add_provenance(rows, only=args.only_panel)
        write_panel(rows, args.out)
        print(f"provenance found for {n} of {sum(1 for r in rows if not args.only_panel or r['panel'] == args.only_panel)} genomes")


if __name__ == "__main__":
    main()
