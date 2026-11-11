#!/usr/bin/env python3
"""Genome panel of the BUSCO predictor head-to-head (rules/busco_compare.smk; plan: PLAN_busco_predictor.md).

    busco_panel.py select --taxonomy taxonomy_mapping.tsv --stats genome_assembly_stats.tsv --manifest genomes_to_process.paths --root metapackage_workflow
                          --external external_genomes.tsv --out panel.tsv --summary panel_summary.txt
                          [--seed 1] [--min-mb 5] [--max-mb 0] [--min-n50 20000] [--external-n 0] [--include-unresolved] [--skip-phyla Chordata Arthropoda ...]
                          [--test --test-families 12 --test-external 6 --test-max-mb 900]
    busco_panel.py ceiling --panel panel.tsv --p10k p10k_meta.csv --refseq assembly_summary_*.txt --out ceiling.tsv

Two strata, one table (``panel.tsv``):

* ``reference``: **one genome per family**, uniformly at random (a seeded hash, not a random generator, so the choice does not depend on the
  order of the input) among the family's eligible genomes. Pool = genomes of the taxonomy table with ``tax_status`` complete and a family that are in
  the download manifest (TSA transcriptomes excluded) and have assembly statistics. Eligible = size >= ``--min-mb`` (and <= ``--max-mb`` when
  given; 0 = no cap) and contig N50 >= ``--min-n50`` (N50 0 / empty = unknown, as for JGI genomes: kept). Already processed genomes and the
  best-quality genome are deliberately NOT preferred (it would bias the test). The first candidate in hash order whose file exists is taken.
  ``--skip-phyla`` leaves phyla out (the user's scope for this test, 2026-11-11: micro-eukaryotes, protists and fungi; the config's ``skip_phyla`` = animals and land plants).
* ``bin_chicken``: the cluster representatives of the external (tree-only) genomes, optionally the unresolved P10K genomes; all of them, or
  ``--external-n`` of them (seeded). Their size is the size of the FASTA file (plain files; no statistics exist).

Columns: ``stratum, genome_acc, group, genome_path, phylum, class, order, family, genus, species, tax_status, major_group, clade, genome_mb, contig_n50, source``.
``major_group`` is Metazoa / Fungi / Viridiplantae / Other eukaryotes (the phylum table of the genome database notebook); ``clade`` is the phylum
when the reference stratum has at least ``MIN_CLADE`` genomes of it, otherwise ``other <major group>``.

``--test`` keeps a small, spread-out subset of the SAME panel (so a later full run reuses the pilot's results): ``--test-families`` families, three
phyla per major group (the largest by number of families), each at a different size quantile of the phylum (0.15 / 0.5 / 0.9 of the genomes up to
``--test-max-mb``), plus ``--test-external`` Bin Chicken genomes at evenly spaced size quantiles (smallest and largest included).

``ceiling`` lists the panel genomes that have a published proteome (P10K protein URL, or a RefSeq assembly whose GenBank twin is the genome), with the
URL: the genomes whose BUSCO-on-proteome result bounds what any predictor can find.
"""
import argparse
import csv
import hashlib
import math
import os
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import benchmark_genomes as bg  # noqa: E402
import benchmark_panel as bp    # noqa: E402

COLUMNS = ["stratum", "genome_acc", "group", "genome_path", "phylum", "class", "order", "family", "genus", "species", "tax_status",
           "major_group", "clade", "genome_mb", "contig_n50", "source"]
CEILING_COLUMNS = ["genome_acc", "stratum", "major_group", "clade", "genome_mb", "source", "protein_url", "annotation_provider"]
MIN_CLADE = 20
QUANTILES = (0.15, 0.5, 0.9)
GROUP_ORDER = ("Other eukaryotes", "Fungi", "Viridiplantae", "Metazoa")

# phylum -> major group: the table of metapackage_workflow/notebooks/build_genome_database.py (tests check that they agree)
METAZOA = {"Arthropoda", "Chordata", "Mollusca", "Cnidaria", "Nematoda", "Annelida", "Echinodermata", "Platyhelminthes", "Porifera",
           "Rotifera", "Nemertea", "Bryozoa", "Ctenophora", "Tardigrada", "Xenacoelomorpha", "Nematomorpha", "Hemichordata",
           "Acanthocephala", "Phoronida", "Brachiopoda", "Chaetognatha", "Priapulida", "Onychophora", "Dicyemida", "Gastrotricha",
           "Orthonectida", "Placozoa"}
FUNGI = {"Ascomycota", "Basidiomycota", "Mucoromycota", "Kickxellomycota", "Microsporidia", "Glomeromycota", "Mortierellomycota",
         "Chytridiomycota", "Basidiobolomycota", "Neocallimastigomycota", "Entomophthoromycota", "Blastocladiomycota", "Zoopagomycota",
         "Rozellomycota", "Monoblepharomycota", "Aphelidiomycota", "Sanchytriomycota", "Olpidiomycota", "Calcarisporiellomycota"}
VIRIDIPLANTAE = {"Streptophyta", "Chlorophyta", "Prasinodermophyta"}
GENOME_SUFFIXES = (".fasta.gz", ".fna.gz", ".fa.gz", ".fasta", ".fna", ".fa")


def major_group(phylum):
    if phylum in METAZOA:
        return "Metazoa"
    if phylum in FUNGI:
        return "Fungi"
    if phylum in VIRIDIPLANTAE:
        return "Viridiplantae"
    return "Other eukaryotes"


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def stable_hash(seed, key):
    return hashlib.sha1(f"{seed}:{key}".encode()).hexdigest()


def genome_acc_of(path):
    name = Path(path).name
    for suffix in GENOME_SUFFIXES:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return Path(path).stem


def manifest_genomes(lines, root):
    """``{genome_acc: (group, absolute path)}`` of a ``genomes_to_process.paths`` manifest (paths relative to ``root``; group = parent folder)."""
    out = {}
    for line in lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        path = Path(line)
        if not path.is_absolute():
            path = Path(root) / path
        out[genome_acc_of(path)] = (path.parent.name, str(path))
    return out


def reference_pool(taxonomy, stats, manifest, min_mb=5.0, max_mb=0.0, min_n50=20000, skip_phyla=()):
    """Eligible reference genomes: ``[record, ...]`` (see the module docstring). ``taxonomy``/``stats`` are lists of dict rows, ``manifest`` the output of ``manifest_genomes``;
    ``skip_phyla`` leaves out those phyla (the config's animals and land plants)."""
    stat_by = {r["genome_acc"]: r for r in stats}
    out = []
    for row in taxonomy:
        acc = row["acc"]
        if row.get("tax_status") != "complete" or not row.get("family") or acc not in manifest or acc not in stat_by or row.get("phylum", "") in skip_phyla:
            continue
        group, path = manifest[acc]
        if group == "tsa":
            continue
        s = stat_by[acc]
        rec = {"stratum": "reference", "genome_acc": acc, "group": group, "genome_path": path, "phylum": row.get("phylum", ""), "class": row.get("class", ""),
               "order": row.get("order", ""), "family": row["family"], "genus": row.get("genus", ""), "species": row.get("species", ""),
               "tax_status": row["tax_status"], "genome_mb": round(bp.number(s.get("size_bp")) / 1e6, 2), "contig_n50": int(bp.number(s.get("contig_n50"))),
               "source": group}
        if bp.eligible(rec, min_mb, max_mb if max_mb else math.inf, min_n50):
            out.append(rec)
    return out


def pick_one_per_family(pool, seed=1, usable=None):
    """One genome per family: the first of the family's eligible genomes in seeded-hash order for which ``usable(path)`` holds (default: the file exists and is not empty)."""
    if usable is None:
        usable = lambda path: os.path.isfile(path) and os.path.getsize(path) > 0   # noqa: E731
    families = defaultdict(list)
    for rec in pool:
        families[rec["family"]].append(rec)
    chosen = []
    for family in sorted(families):
        for rec in sorted(families[family], key=lambda r: stable_hash(seed, r["genome_acc"])):
            if usable(rec["genome_path"]):
                chosen.append(rec)
                break
    return chosen


def add_labels(rows, min_clade=MIN_CLADE):
    """``major_group`` and ``clade`` of every row (clade = phylum with >= ``min_clade`` reference genomes, else ``other <major group>``)."""
    counts = defaultdict(int)
    for r in rows:
        if r["stratum"] == "reference":
            counts[r["phylum"]] += 1
    for r in rows:
        r["major_group"] = major_group(r["phylum"])
        r["clade"] = r["phylum"] if counts.get(r["phylum"], 0) >= min_clade else ("other eukaryotes" if r["major_group"] == "Other eukaryotes" else f"other {r['major_group']}")
    return rows


def file_mb(path):
    try:
        size = os.path.getsize(path)
    except OSError:
        return 0.0
    return max(round(size / 1e6, 4), 1e-6) if size else 0.0


def bin_chicken(external, unresolved=(), n=0, seed=1, size_of=file_mb):
    """The Bin Chicken stratum: ``external`` = rows of ``external_genomes.tsv`` (group, genome_acc, genome_path), ``unresolved`` = optional extra rows of the
    same shape (unresolved P10K genomes); ``n`` > 0 keeps a seeded random subset. Genomes with a missing or empty file are dropped."""
    rows = []
    for source, table in (("external", external), ("unresolved_p10k", unresolved)):
        for r in table:
            on_disk = size_of(r["genome_path"])
            if on_disk <= 0:                                # missing or empty file
                continue
            mb = float(r["genome_mb"]) if r.get("genome_mb") else on_disk       # a known assembly size (unresolved P10K genomes are .fasta.gz) wins over the file size
            rows.append({"stratum": "bin_chicken", "genome_acc": r["genome_acc"], "group": r.get("group", "external"), "genome_path": r["genome_path"],
                         "phylum": r.get("phylum", ""), "class": r.get("class", ""), "order": r.get("order", ""), "family": r.get("family", ""),
                         "genus": r.get("genus", ""), "species": r.get("species", ""), "tax_status": r.get("tax_status", ""),
                         "genome_mb": mb, "contig_n50": 0, "source": source})
    rows.sort(key=lambda r: r["genome_acc"])
    if n and n < len(rows):
        rows = sorted(rows, key=lambda r: stable_hash(seed, r["genome_acc"]))[:n]
        rows.sort(key=lambda r: r["genome_acc"])
    return rows


def _by_quantile(rows, q):
    ordered = sorted(rows, key=lambda r: (r["genome_mb"], r["genome_acc"]))
    return ordered[int(round(q * (len(ordered) - 1)))]


def test_subset(rows, n_families=12, n_external=6, max_mb=900.0):
    """A spread-out subset of the panel (see the module docstring): ``n_families`` reference genomes and ``n_external`` Bin Chicken genomes."""
    reference = [r for r in rows if r["stratum"] == "reference" and r["genome_mb"] <= max_mb]
    by_phylum = defaultdict(list)
    for r in reference:
        by_phylum[r["phylum"]].append(r)
    phyla_of = defaultdict(list)
    for phylum in by_phylum:
        phyla_of[major_group(phylum)].append(phylum)
    for group in phyla_of:
        phyla_of[group].sort(key=lambda p: (-len(by_phylum[p]), p))
    slots = []                                    # (phylum, quantile): round-robin over the major groups, three phyla each, a size quantile per phylum
    for k in range(len(QUANTILES)):
        for group in GROUP_ORDER:
            names = phyla_of.get(group, [])
            if names:
                slots.append((names[k % len(names)], QUANTILES[k]))
    chosen, seen = [], set()
    for phylum, q in slots:
        if len(chosen) >= n_families:
            break
        left = [r for r in by_phylum[phylum] if r["genome_acc"] not in seen]
        if not left:
            continue
        pick = _by_quantile(left, q)
        seen.add(pick["genome_acc"])
        chosen.append(pick)
    external = sorted((r for r in rows if r["stratum"] == "bin_chicken"), key=lambda r: (r["genome_mb"], r["genome_acc"]))
    picked = []
    if external and n_external > 0:
        positions = sorted({int(round(i * (len(external) - 1) / max(n_external - 1, 1))) for i in range(n_external)})
        picked = [external[i] for i in positions]
    return chosen + picked


def write_panel(rows, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def summary(rows):
    ref = [r for r in rows if r["stratum"] == "reference"]
    bc = [r for r in rows if r["stratum"] == "bin_chicken"]
    lines = [f"BUSCO predictor panel: {len(ref)} reference genomes (one per family, {len({r['family'] for r in ref})} families) + {len(bc)} Bin Chicken genomes"]
    for title, subset in (("reference", ref), ("bin_chicken", bc)):
        if not subset:
            continue
        sizes = sorted(r["genome_mb"] for r in subset)
        q = lambda f: sizes[int(round(f * (len(sizes) - 1)))]   # noqa: E731
        lines.append(f"\n{title}: genome size Mb min {sizes[0]:.1f} / median {q(0.5):.1f} / p90 {q(0.9):.1f} / max {sizes[-1]:.1f}; total {sum(sizes) / 1e3:.1f} Gb")
        for thr in (150, 500, 1000):
            lines.append(f"  <= {thr} Mb: {sum(s <= thr for s in sizes)}")
    lines.append("\nreference genomes by major group / clade:")
    groups = defaultdict(lambda: defaultdict(int))
    for r in ref:
        groups[r["major_group"]][r["clade"]] += 1
    for group in sorted(groups, key=lambda g: -sum(groups[g].values())):
        lines.append(f"  {group}: {sum(groups[group].values())}")
        for clade, n in sorted(groups[group].items(), key=lambda kv: (-kv[1], kv[0])):
            lines.append(f"      {clade}: {n}")
    return "\n".join(lines) + "\n"


def ceiling_candidates(panel, p10k_rows, refseq_rows):
    """Panel genomes with a published proteome: ``[{... protein_url ...}]`` (RefSeq wins over P10K, as in the annotator benchmark)."""
    genomes = [{"genome_acc": r["genome_acc"], "group": r["group"], "refset": "", "genome_path": r["genome_path"], "taxid": ""} for r in panel]
    found = bg.p10k_candidates(genomes, p10k_rows, 0.0, math.inf)
    found.update(bg.refseq_candidates(genomes, refseq_rows, 0.0, math.inf))
    by = {r["genome_acc"]: r for r in panel}
    out = []
    for acc in sorted(found):
        r, f = by[acc], found[acc]
        out.append({"genome_acc": acc, "stratum": r["stratum"], "major_group": r["major_group"], "clade": r["clade"], "genome_mb": r["genome_mb"],
                    "source": f["source"], "protein_url": f["protein_url"], "annotation_provider": f.get("annotation_provider", "")})
    return out


def read_panel(path):
    rows = read_tsv(path)
    for r in rows:
        r["genome_mb"] = float(r["genome_mb"] or 0)
        r["contig_n50"] = int(float(r["contig_n50"] or 0))
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    s = sub.add_parser("select")
    s.add_argument("--taxonomy", required=True)
    s.add_argument("--stats", required=True)
    s.add_argument("--manifest", required=True)
    s.add_argument("--root", required=True, help="folder the manifest paths are relative to")
    s.add_argument("--external", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--summary")
    s.add_argument("--seed", type=int, default=1)
    s.add_argument("--min-mb", type=float, default=5.0)
    s.add_argument("--max-mb", type=float, default=0.0)
    s.add_argument("--min-n50", type=int, default=20000)
    s.add_argument("--external-n", type=int, default=0)
    s.add_argument("--include-unresolved", action="store_true")
    s.add_argument("--skip-phyla", nargs="*", default=[], help="phyla left out of the reference stratum (animals and land plants: the config's skip_phyla)")
    s.add_argument("--test", action="store_true")
    s.add_argument("--test-families", type=int, default=12)
    s.add_argument("--test-external", type=int, default=6)
    s.add_argument("--test-max-mb", type=float, default=900.0)
    c = sub.add_parser("ceiling")
    c.add_argument("--panel", required=True)
    c.add_argument("--p10k", required=True)
    c.add_argument("--refseq", nargs="*", default=[])
    c.add_argument("--out", required=True)
    args = parser.parse_args(argv)

    if args.command == "select":
        taxonomy = read_tsv(args.taxonomy)
        manifest = manifest_genomes(Path(args.manifest).read_text().splitlines(), args.root)
        pool = reference_pool(taxonomy, read_tsv(args.stats), manifest, args.min_mb, args.max_mb, args.min_n50, set(args.skip_phyla))
        reference = pick_one_per_family(pool, args.seed)
        external = read_tsv(args.external) if Path(args.external).is_file() else []
        unresolved = []
        if args.include_unresolved:
            tax = {r["acc"]: r for r in taxonomy}
            sized = {r["genome_acc"]: round(bp.number(r.get("size_bp")) / 1e6, 2) for r in read_tsv(args.stats)}
            unresolved = [dict(group=g, genome_acc=a, genome_path=p, genome_mb=sized.get(a, ""), **{k: tax[a].get(k, "") for k in ("phylum", "class", "order", "family", "genus", "species", "tax_status")})
                          for a, (g, p) in sorted(manifest.items()) if a in tax and tax[a].get("tax_status") == "unresolved"]
        rows = add_labels(reference + bin_chicken(external, unresolved, args.external_n, args.seed))
        if args.test:
            rows = test_subset(rows, args.test_families, args.test_external, args.test_max_mb)
        write_panel(rows, args.out)
        text = summary(rows)
        if args.summary:
            Path(args.summary).write_text(text)
        print(text)
    else:
        panel = read_panel(args.panel)
        out = ceiling_candidates(panel, bg_read_csv(args.p10k), bg.read_refseq(args.refseq))
        with open(args.out, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=CEILING_COLUMNS, delimiter="\t")
            writer.writeheader()
            writer.writerows(out)
        print(f"{len(out)} of {len(panel)} panel genomes have a published proteome (RefSeq {sum(r['source'] == 'refseq' for r in out)}, P10K {sum(r['source'] == 'p10k' for r in out)})")


def bg_read_csv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


if __name__ == "__main__":
    main()
