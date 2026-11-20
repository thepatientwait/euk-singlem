#!/usr/bin/env python3
"""Benchmark inputs: choose genomes that have a published annotation, and take the genome's own relatives out of the references.

    benchmark_genomes.py select CONFIG.yaml GENOMES.tsv P10K_META.csv OUT.tsv [--per-refset 3] [--refseq SUMMARY...]
                                [--panel panel.tsv --panel-n 28 --panel-max-mb 100 --exclude-phyla Euglenozoa Ciliophora]
                                [--per-phylum --stats genome_assembly_stats.tsv --taxonomy taxonomy_mapping.tsv
                                 [--species-taxid species_of_taxid.tsv --rna-seq --min-gbp 0.5 --max-gbp-set 10 --max-runs-set 6 --seed 1 --no-rna-phyla Euglenozoa Ciliophora]]
    benchmark_genomes.py contigs GFF GENOME OUT.tsv
    benchmark_genomes.py fix-contigs GFF GENOME OUT.tsv [--report-url URL]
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

``select --panel`` (benchmark v2, `--config benchmark_panel_a=true`): instead of ``--per-refset`` genomes the benchmark takes ``--panel-n`` genomes of panel A of
``outputs/benchmark_panel/panel.tsv`` (families with RNA-seq that can be split into independent runs), small genomes first (the RNA-seq alignment budget is the cost),
spread over the phyla (one per phylum in turn, the smallest first; a genome with a published annotation counts as 1.5x smaller). A panel genome without a published
annotation in the two sources above stays in the table with empty ``gff_url`` / ``protein_url`` (``source`` = ``panel_rna``): it is scored against the RNA-seq truth
(genome-wide metrics) and BUSCO only, not against marker truth. ``--exclude-phyla`` drops clades whose introns the RNA-seq truth cannot judge (Euglenozoa:
trans-splicing; Ciliophora: introns of 15-25 bp).

``select --per-phylum`` (`--config benchmark_per_phylum=true`): instead of ``--per-refset`` genomes, two genomes of every phylum that has a candidate: the one with the highest and the one with
the lowest contig N50 (a phylum with one candidate gives one genome), to see the tools and the intron accuracy on assemblies of different quality. Candidates without a phylum
(``taxonomy_mapping.tsv``) or a contig N50 (``genome_assembly_stats.tsv``) are left out; the size limits of the config still apply. Extra columns: ``phylum``, ``contig_n50``, ``n50_rank`` (high / low / only), ``rna_seq`` (yes / no).

With ``--rna-seq`` the two genomes are the highest and the lowest contig N50 genome *that has a usable RNA-seq judge set*: ENA is asked live, the same way the ``rt_plan`` rule asks it (``rnaseq_truth.py``: runs
of the species, at least ``--min-gbp`` Gbp, separable into sets), walking inwards from each end of the phylum's N50 ranking until a genome has one. A phylum with one such genome gives it plus the opposite N50 extreme
(``rna_seq`` = no); a phylum with none (or in ``--no-rna-phyla``: trans-splicing, introns of 15-25 bp) gives the plain N50 extremes. ENA changes over time: the list is fixed once the table exists.

The two genomes of a phylum are always different species when the phylum has two (the same species twice, e.g. two assemblies of *Giardia*, adds assembly quality but no taxa and shares one RNA-seq set): the second
is the N50 extreme of another species, with RNA-seq if one has it, otherwise without (``rna_seq`` = no). Species are the same when their species tax ids are (``--species-taxid``) or their binomial names are.

``fix-contigs``: ``contigs`` and, when the sequence names of the GFF are not the genome's (a RefSeq GFF, ``NW_003163326.1``, with the GenBank genome,
``GG738845.1``: P10K genomes such as *Naegleria gruberi*), the GFF is renamed in place with the NCBI assembly report (``--report-url``, a
``<assembly>_assembly_report.txt``; every alias of a sequence, name / GenBank / RefSeq / UCSC, is mapped to the one the genome file uses). The table then has
``share_before``, ``renamed`` (sequence names changed) and ``report_error`` (why no fix was possible, e.g. the report is not downloadable).

``filter-refs``: the reference proteins are named ``<gene>|<og>`` with gene ids ``<taxid>_<n>:<hash>``, i.e. the organism is
``<taxid>_<n>``. A benchmark genome's own species may be in OrthoDB (published genomes often are); a search that includes its own
proteins would find the markers trivially. ``--exclude species`` drops the organisms of the same tax id, ``genus`` (default) also
drops every organism whose name starts with the genus (read from the species table), and ``family`` is not available here.
"""
import argparse
import csv
import gzip
import hashlib
import shutil
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import yaml

from benchmark_cost import number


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


def rna_checker(species_rows, min_gbp, max_gbp_set, max_runs_set, seed):
    """``has_rna(row)``: does the genome's species have RNA-seq runs that ``rnaseq_truth.py plan`` separates into a judge set? ENA is asked once per species."""
    import rnaseq_truth
    species = {r["taxid"]: r["species_taxid"] for r in species_rows}
    cache = {}

    def has_rna(row):
        taxid = species.get(row["taxid"], row["taxid"])
        if not taxid:
            return False
        if taxid not in cache:
            runs = rnaseq_truth.split_runs(rnaseq_truth.usable_runs(rnaseq_truth.ena_runs(taxid), min_gbp), max_gbp_set, max_runs_set, seed)
            cache[taxid] = any(r["set"] == "judge" for r in runs)
        return cache[taxid]
    return has_rna


def same_species(a, b, species=None):
    """Are two genome rows the same species? Same species tax id (``species``: taxid -> species_taxid) or same binomial name; an ``sp.`` name is only the same as itself."""
    def key(row):
        taxid = row.get("taxid", "")
        return (species or {}).get(taxid, taxid)
    def binomial(row):
        words = row.get("name", "").lower().split()
        return " ".join(words[:2]) if len(words) > 1 and not words[1].startswith("sp") else row.get("name", "").lower()
    return (bool(key(a)) and key(a) == key(b)) or (bool(binomial(a)) and binomial(a) == binomial(b))


def extreme_picks(ranked, has_rna=None, species=None):
    """``[(item, n50_rank, rna_seq)]`` of one phylum from ``ranked`` (ascending N50): the two N50 extremes, of two different species where the phylum has two, among the genomes with RNA-seq when ``has_rna`` is given (module doc)."""
    n = len(ranked)
    if n == 1:
        return [(ranked[0], "only", "yes" if has_rna and has_rna(ranked[0][2]) else "no")]
    other = lambda i, j: i != j and not same_species(ranked[i][2], ranked[j][2], species)
    from_top, from_bottom = list(reversed(range(n))), list(range(n))
    top = next((i for i in from_top if has_rna(ranked[i][2])), None) if has_rna else None
    if top is None:                                                     # no RNA-seq to prefer: the highest, and the lowest of another species
        first = n - 1
        second, rna = next((i for i in from_bottom if other(i, first)), 0), "no"
        firstrna = "no"
    else:
        first, firstrna = top, "yes"
        second = next((i for i in from_bottom if has_rna(ranked[i][2]) and other(i, first)), None)           # the lowest other species with RNA-seq ...
        rna = "yes"
        if second is None:                                              # ... else the N50 extreme of another species on the far side of the phylum's middle, without RNA-seq ...
            order = from_bottom if first >= n / 2 else from_top
            second, rna = next((i for i in order if other(i, first)), None), "no"
        if second is None:                                              # ... else (one species only) the lowest genome with RNA-seq, or the plain extreme
            second = next((i for i in from_bottom if has_rna(ranked[i][2]) and i != first), None)
            rna = "yes"
            if second is None:
                second, rna = (0 if first >= n / 2 else n - 1), "no"
    picks = sorted([(first, firstrna), (second, rna)])
    return [(ranked[picks[1][0]], "high", picks[1][1]), (ranked[picks[0][0]], "low", picks[0][1])]


def phylum_extremes(candidates, stats_rows, taxonomy_rows, has_rna=None, no_rna_phyla=(), species=None):
    """``[row]`` of the highest and the lowest contig N50 genome of every phylum (see the module doc); rows have the columns of ``select`` plus ``phylum``, ``contig_n50``, ``n50_rank``, ``rna_seq``."""
    phylum = {r["acc"]: r.get("phylum", "") for r in taxonomy_rows}
    n50 = {r["genome_acc"]: number(r.get("contig_n50")) for r in stats_rows}
    by_phylum = defaultdict(list)
    for acc, row in candidates.items():
        if phylum.get(acc) and n50.get(acc):
            by_phylum[phylum[acc]].append((n50[acc], hashlib.md5(acc.encode()).hexdigest(), row))
    chosen = []
    for name in sorted(by_phylum):
        ranked = sorted(by_phylum[name], key=lambda item: item[:2])      # the hash breaks ties the same way every time
        for (value, _, row), rank, rna in extreme_picks(ranked, None if name in no_rna_phyla else has_rna, species):
            chosen.append({**row, "phylum": name, "contig_n50": int(value), "n50_rank": rank, "rna_seq": rna})
    return chosen


def panel_genomes(candidates, panel_rows, n=28, max_mb=100.0, exclude_phyla=(), annotated_bonus=1.5):
    """``[row]`` for ``n`` genomes of panel A (see the module doc); rows have the columns of ``select`` plus ``phylum``.

    ``candidates``: ``{genome_acc: row}`` of the genomes with a published annotation (P10K and RefSeq). Rounds over the phyla (phyla with the fewest eligible genomes
    first); within a phylum the smallest genome (annotated ones count ``annotated_bonus`` times smaller) is taken first.
    """
    eligible = [r for r in panel_rows if r.get("panel") == "A" and r.get("phylum") not in set(exclude_phyla) and 0 < float(r.get("genome_mb") or 0) <= max_mb]
    by_phylum = defaultdict(list)
    for r in eligible:
        size = float(r["genome_mb"]) / (annotated_bonus if r["genome_acc"] in candidates else 1.0)
        by_phylum[r["phylum"]].append((size, r["genome_acc"], r))
    for rows in by_phylum.values():
        rows.sort(key=lambda t: (t[0], t[1]))
    chosen, order = [], sorted(by_phylum, key=lambda k: (len(by_phylum[k]), k))
    while len(chosen) < n and any(by_phylum.values()):
        for phylum in order:
            if by_phylum[phylum] and len(chosen) < n:
                chosen.append(by_phylum[phylum].pop(0)[2])
    out = []
    for r in sorted(chosen, key=lambda r: (r["phylum"], float(r["genome_mb"]))):
        base = dict(candidates.get(r["genome_acc"]) or {
            "genome_acc": r["genome_acc"], "group": r["group"], "refset": r["refset"], "genome_path": r["genome_path"], "name": r["species"], "taxid": r["taxid"],
            "genus": r["genus"], "genome_mb": r["genome_mb"], "gff_url": "", "protein_url": "", "source": "panel_rna", "annotation_provider": "",
            "annotation_name": "", "bioproject": "", "pubmed_id": ""})
        base["phylum"] = r["phylum"]
        out.append(base)
    return out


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


def report_url(gff_url):
    """URL of the NCBI assembly report next to a ``..._genomic.gff.gz`` (same folder, same stem); ``""`` for any other name."""
    suffix = "_genomic.gff.gz"
    return gff_url[: -len(suffix)] + "_assembly_report.txt" if gff_url.endswith(suffix) else ""


def report_aliases(lines):
    """Alias sets of the sequences of an NCBI assembly report: sequence name, GenBank, RefSeq and UCSC-style name of each row (``na`` skipped)."""
    out = []
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        names = [f[i] for i in (0, 4, 6, 9) if len(f) > i and f[i] not in ("", "na")]
        if names:
            out.append(names)
    return out


def alias_map(alias_sets, genome_names):
    """``{alias: name used by the genome file}`` for the sequences whose genome name is one of their aliases (other aliases are renamed to it)."""
    genome = set(genome_names)
    mapping = {}
    for names in alias_sets:
        target = next((n for n in names if n in genome), None)
        if target is None:
            continue
        for n in names:
            if n != target and n not in genome:
                mapping[n] = target
    return mapping


def rename_gff(src, dst, mapping):
    """Copy a GFF renaming the sequence names (column 1 and ``##sequence-region``); returns the number of distinct names that were changed."""
    changed = set()
    opener_in = gzip.open if str(src).endswith(".gz") else open
    opener_out = gzip.open if str(dst).endswith(".gz") else open
    with opener_in(src, "rt", encoding="utf-8") as fin, opener_out(dst, "wt", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith("##sequence-region"):
                parts = line.split(" ", 2)
                if len(parts) == 3 and parts[1] in mapping:
                    changed.add(parts[1])
                    line = f"{parts[0]} {mapping[parts[1]]} {parts[2]}"
            elif not line.startswith("#"):
                name, sep, rest = line.partition("\t")
                if name in mapping:
                    changed.add(name)
                    line = mapping[name] + sep + rest
            fout.write(line)
    return len(changed)


def fix_contigs(gff, genome, report_source=None, threshold=0.5, download=None):
    """Contig check of a published GFF; renames its sequences with the assembly report when most of them are not in the genome. Returns the table row.

    ``report_source``: URL (or ``file://`` path) of the assembly report; ``download(url, path)`` fetches it (default: ``fetch_file.download``).
    """
    genome_names = fasta_names(genome)
    before = contig_check(gff_seqids(gff), genome_names)
    row = {**before, "share_before": before["share"], "renamed": 0, "report_error": ""}
    if before["share"] >= threshold:
        return row
    if not report_source:
        row["report_error"] = "no assembly report URL"
        return row
    try:
        if download is None:
            from fetch_file import download as fetch
            download = lambda url, path: fetch(url, path, min_bytes=100)
        with tempfile.TemporaryDirectory() as tmp:
            report = Path(tmp) / "report.txt"
            download(report_source, report)
            mapping = alias_map(report_aliases(report.read_text(encoding="utf-8", errors="replace").splitlines(True)), genome_names)
            if not mapping:
                row["report_error"] = "the assembly report has no sequence that is in the genome file"
                return row
            fixed = Path(tmp) / ("fixed.gff.gz" if str(gff).endswith(".gz") else "fixed.gff")
            row["renamed"] = rename_gff(gff, fixed, mapping)
            shutil.move(str(fixed), str(gff))
    except Exception as err:  # noqa: BLE001 - a missing report must not stop the benchmark; the contig share says what is wrong
        row["report_error"] = str(err)[:200]
        return row
    row.update(contig_check(gff_seqids(gff), genome_names))
    return row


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
    a.add_argument("--panel", default=None, help="outputs/benchmark_panel/panel.tsv: take the genomes from panel A instead of --per-refset per refset")
    a.add_argument("--panel-n", type=int, default=28); a.add_argument("--panel-max-mb", type=float, default=100.0)
    a.add_argument("--exclude-phyla", nargs="*", default=[])
    a.add_argument("--per-phylum", action="store_true", help="the highest and the lowest contig N50 genome of every phylum (needs --stats and --taxonomy)")
    a.add_argument("--rna-seq", action="store_true", help="with --per-phylum: choose among the genomes that have a usable RNA-seq judge set (asks ENA)")
    a.add_argument("--species-taxid", default=None, help="species_of_taxid.tsv (taxid -> species_taxid; ENA is searched by species)")
    a.add_argument("--min-gbp", type=float, default=0.5); a.add_argument("--max-gbp-set", type=float, default=10.0); a.add_argument("--max-runs-set", type=int, default=6)
    a.add_argument("--seed", type=int, default=1); a.add_argument("--no-rna-phyla", nargs="*", default=[])
    a.add_argument("--stats", default=None, help="genome_assembly_stats.tsv (contig_n50)"); a.add_argument("--taxonomy", default=None, help="taxonomy_mapping.tsv (phylum)")
    c = sub.add_parser("contigs")
    c.add_argument("gff"); c.add_argument("genome"); c.add_argument("out")
    x = sub.add_parser("fix-contigs")
    x.add_argument("gff"); x.add_argument("genome"); x.add_argument("out")
    x.add_argument("--report-url", default="", help="NCBI assembly report of the annotation's assembly (default: next to the GFF's URL, given by the rule)")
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
        refseq = read_refseq(args.refseq)
        if args.panel:
            with open(args.panel, newline="", encoding="utf-8") as h:
                panel = list(csv.DictReader(h, delimiter="\t"))
            candidates = p10k_candidates(genomes, p10k, 0.0, 1e9)
            candidates.update(refseq_candidates(genomes, refseq, 0.0, 1e9))
            rows = panel_genomes(candidates, panel, args.panel_n, args.panel_max_mb, args.exclude_phyla)
        elif args.per_phylum:
            with open(args.stats, newline="", encoding="utf-8") as h:
                stats = list(csv.DictReader(h, delimiter="\t"))
            with open(args.taxonomy, newline="", encoding="utf-8") as h:
                taxonomy = list(csv.DictReader(h, delimiter="\t"))
            candidates = p10k_candidates(genomes, p10k, float(cfg.get("min_genome_mb", 5)), float(cfg.get("max_genome_mb", 150)))
            candidates.update(refseq_candidates(genomes, refseq, float(cfg.get("min_genome_mb", 5)), float(cfg.get("max_genome_mb", 150))))
            species_rows, has_rna = [], None
            if args.species_taxid:
                with open(args.species_taxid, newline="", encoding="utf-8") as h:
                    species_rows = list(csv.DictReader(h, delimiter="\t"))
            if args.rna_seq:
                has_rna = rna_checker(species_rows, args.min_gbp, args.max_gbp_set, args.max_runs_set, args.seed)
            rows = phylum_extremes(candidates, stats, taxonomy, has_rna, args.no_rna_phyla, {r["taxid"]: r["species_taxid"] for r in species_rows})
        else:
            rows = select(genomes, p10k, args.per_refset or int(cfg.get("genomes_per_refset", 3)),
                          float(cfg.get("min_genome_mb", 5)), float(cfg.get("max_genome_mb", 150)), refseq)
        columns = ["genome_acc", "group", "refset", "genome_path", "name", "taxid", "genus", "genome_mb", "gff_url", "protein_url", *PROVENANCE]
        if args.panel:
            columns.append("phylum")
        if args.per_phylum:
            columns += ["phylum", "contig_n50", "n50_rank", "rna_seq"]
        with open(args.out, "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=columns, delimiter="\t")
            w.writeheader(); w.writerows(rows)
        print(f"{len(rows)} benchmark genomes ({sum(r['source'] == 'refseq' for r in rows)} RefSeq, {sum(r['source'] == 'p10k' for r in rows)} P10K, "
              f"{sum(r['source'] == 'panel_rna' for r in rows)} without a published annotation): "
              + ", ".join(f"{k}={sum(1 for r in rows if r['refset'] == k)}" for k in sorted({r['refset'] for r in rows})))
    elif args.command == "contigs":
        row = contig_check(gff_seqids(args.gff), fasta_names(args.genome))
        with open(args.out, "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=list(row), delimiter="\t")
            w.writeheader(); w.writerow(row)
        print(f"contigs: {row['shared']} of the {row['gff_contigs']} sequence names of the GFF are in the genome ({row['genome_contigs']} sequences)"
              + ("  <-- MISMATCH: published-annotation numbers of this genome are meaningless" if row["share"] < 0.5 else ""))
    elif args.command == "fix-contigs":
        row = fix_contigs(args.gff, args.genome, args.report_url)
        with open(args.out, "w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=list(row), delimiter="\t")
            w.writeheader(); w.writerow(row)
        print(f"contigs: {row['shared']} of the {row['gff_contigs']} sequence names of the GFF are in the genome ({row['genome_contigs']} sequences); "
              f"share before the fix {row['share_before']}, renamed {row['renamed']}" + (f"; NOT FIXED: {row['report_error']}" if row["report_error"] else "")
              + ("  <-- MISMATCH: published-annotation numbers of this genome are meaningless" if row["share"] < 0.5 else ""))
    else:
        drop = organisms_to_drop(read_species(args.species), args.taxid, args.name, args.exclude)
        kept, dropped = filter_fasta(args.refs, args.out, drop)
        print(f"filter-refs: dropped {dropped:,} reference proteins of {len(drop)} organisms ({args.exclude} of {args.name}); kept {kept:,}")


if __name__ == "__main__":
    main()
