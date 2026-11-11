#!/usr/bin/env python3
"""RNA-seq splice-junction truth for the annotator benchmark (TODO V3, B4).

    rnaseq_truth.py plan     --taxid 5874 --out runs.tsv [--min-gbp 0.5] [--max-gbp-set 20] [--max-runs-set 6] [--seed 1] [--runs-tsv RUNS]
    rnaseq_truth.py sam      ALIGNMENTS.sam|-  junctions.tsv [--min-mapq 1] [--min-overhang 8] [--min-intron 20] [--max-intron 500000]
    rnaseq_truth.py star-sj  SJ.out.tab junctions.tsv
    rnaseq_truth.py report   --evidence evidence_junctions.tsv --judge judge_junctions.tsv --truth judge_truth.tsv [--reference ref.gff.gz] --out report.tsv
    rnaseq_truth.py urls     runs.tsv RUN                    # kind (1, 2 or U), FASTQ url and md5 of a run
    rnaseq_truth.py merge    A.tsv B.tsv ... --out set_junctions.tsv
    rnaseq_truth.py truth    set_junctions.tsv truth.tsv [--min-reads 3] [--min-runs 1] [--genome GENOME.fa[.gz]] [--canonical-only]

Why the split: a tool that is allowed to see RNA-seq (arm E2) must not be scored against the same reads. ``plan`` divides the public RNA-seq
runs of a species into an **evidence** set (what E2 tools may use: training genes, hints) and a **judge** set (what the truth is built from; no tool sees it):

* only short-read RNA-seq (``library_source=TRANSCRIPTOMIC``), runs with >= ``--min-gbp`` Gbp;
* the sets are separated by the strongest unit available: whole *studies* when there are two or more, else *samples*, else single *runs*;
  the units are dealt out in a seeded order, always to the set with fewer bases so far, so both sets get a comparable depth;
* each set is capped (``--max-runs-set`` runs and ``--max-gbp-set`` Gbp) to keep the alignment cheap: runs of distinct samples first, preferring runs
  of an even share of the budget (several moderate runs give replicates; one huge run would use it all).

Output columns: ``run, study, sample, platform, layout, gbp, set, unit, fastq_urls, fastq_md5, fastq_bytes`` (``set`` = evidence / judge / unused). The ``unit`` says
how the sets were separated (study / sample / run): the judge set is less independent when it is ``run``.

The alignments themselves (HISAT2 or STAR) are made by the workflow. ``sam`` turns any SAM stream into a junction table from the ``N``
operations of the CIGAR of uniquely mapped reads (``NH:i:1``, or MAPQ >= ``--min-mapq``), requiring ``--min-overhang`` aligned bases on both
sides; ``star-sj`` reads STAR's ``SJ.out.tab``. Junction tables have the columns ``contig, start, end, strand, reads, runs`` with the intron
coordinates 1-based and inclusive, the same as ``gff_models.Model.introns()``; strand is ``+``, ``-`` or ``.`` (unstranded: the ``XS`` tag when present).
``report`` describes the quality of one genome's truth (size, depth, motifs, reproducibility between the evidence and judge runs, agreement with the published
annotation). ``merge`` sums the reads of several runs (``runs`` = number of runs that saw the junction). ``truth`` keeps the junctions supported by
``--min-reads`` reads in ``--min-runs`` runs and, with ``--genome``, adds the splice motif (``GT-AG`` ...) and ``canonical`` (GT-AG, GC-AG, AT-AC); ``--canonical-only``
drops the rest (noisy alignments).
"""
import argparse
import csv
import gzip
import hashlib
from bisect import bisect_right
import io
import os
import re
import ssl
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

ENA = "https://www.ebi.ac.uk/ena/portal/api"
CA_BUNDLE = "/etc/pki/tls/certs/ca-bundle.crt"
LONG_READ = {"OXFORD_NANOPORE", "PACBIO_SMRT"}
RUN_FIELDS = "run_accession,study_accession,sample_accession,instrument_platform,library_layout,library_source,base_count,fastq_ftp,fastq_md5,fastq_bytes"
RUN_COLUMNS = ["run", "study", "sample", "platform", "layout", "gbp", "set", "unit", "fastq_urls", "fastq_md5", "fastq_bytes"]
JUNCTION_COLUMNS = ["contig", "start", "end", "strand", "reads", "runs"]
CANONICAL = {"GT-AG", "GC-AG", "AT-AC"}
COMPLEMENT = str.maketrans("ACGTacgtN", "TGCAtgcaN")
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def stable_hash(seed, key):
    return hashlib.sha1(f"{seed}:{key}".encode()).hexdigest()


# --- plan: which runs, and which side of the split ---------------------------------------------------------------------------------

def http_get(url, retries=4, timeout=120):
    context = ssl.create_default_context(cafile=CA_BUNDLE) if os.path.exists(CA_BUNDLE) else None
    last = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=timeout, context=context) as response:
                return response.read()
        except Exception as exc:
            last = exc
            time.sleep(2 ** attempt)
    raise RuntimeError(f"{url}: {last}")


def ena_runs(taxid, limit=2000):
    """Public short-read RNA-seq runs of a taxon (``tax_tree``), with their FASTQ links."""
    query = f'tax_tree({taxid}) AND library_strategy="RNA-Seq" AND library_source="TRANSCRIPTOMIC"'
    url = f"{ENA}/search?result=read_run&query={urllib.parse.quote(query)}&fields={RUN_FIELDS}&limit={limit}&format=tsv"
    return list(csv.DictReader(io.StringIO(http_get(url, timeout=300).decode()), delimiter="\t"))


def usable_runs(runs, min_gbp=0.5):
    """Short-read runs with at least ``min_gbp`` Gbp and a FASTQ link."""
    out = []
    for r in runs:
        try:
            gbp = float(r.get("base_count") or 0) / 1e9
        except ValueError:
            continue
        if r.get("instrument_platform") in LONG_READ or gbp < min_gbp or not r.get("fastq_ftp"):
            continue
        out.append({"run": r["run_accession"], "study": r.get("study_accession", ""), "sample": r.get("sample_accession", ""),
                    "platform": r.get("instrument_platform", ""), "layout": r.get("library_layout", ""), "gbp": round(gbp, 3),
                    "fastq_urls": r["fastq_ftp"], "fastq_md5": r.get("fastq_md5", ""), "fastq_bytes": r.get("fastq_bytes", "")})
    return out


def cap_set(members, max_gbp, max_runs):
    """At most ``max_runs`` runs and about ``max_gbp`` Gbp, spread over as many samples as possible: the run of every sample whose size is
    closest to an even share of the budget (``max_gbp / max_runs``) first, then second runs, and so on. The first run is always kept."""
    target = max_gbp / max_runs
    by_sample = defaultdict(list)
    for r in sorted(members, key=lambda r: (abs(r["gbp"] - target), r["run"])):
        by_sample[r["sample"] or r["run"]].append(r)
    lanes = sorted(by_sample.values(), key=lambda rs: (abs(rs[0]["gbp"] - target), rs[0]["run"]))
    kept, total, depth = [], 0.0, 0
    while len(kept) < max_runs and any(len(lane) > depth for lane in lanes):
        for lane in lanes:
            if depth < len(lane) and len(kept) < max_runs and (not kept or total + lane[depth]["gbp"] <= max_gbp):
                kept.append(lane[depth])
                total += lane[depth]["gbp"]
        depth += 1
    return kept


def split_runs(runs, max_gbp_set=20.0, max_runs_set=6, seed=1):
    """Divide usable runs into ``evidence`` / ``judge`` / ``unused`` (module docstring). Returns the runs with ``set`` and ``unit`` added;
    with fewer than two independent units (one study, one sample, one run) nothing can be separated and every run is ``unused`` (unit ``none``)."""
    if not runs:
        return []
    for unit in ("study", "sample", "run"):
        groups = defaultdict(list)
        for r in runs:
            groups[r[unit] or r["run"]].append(r)
        if len(groups) >= 2:
            break
    else:
        return sorted(({**r, "set": "unused", "unit": "none"} for r in runs), key=lambda r: r["run"])
    bases = {"evidence": 0.0, "judge": 0.0}
    side = {}
    for g in sorted(groups, key=lambda g: stable_hash(seed, f"{unit}:{g}")):     # each unit goes to the set with fewer bases so far
        if bases["judge"] != bases["evidence"]:
            pick = "judge" if bases["judge"] < bases["evidence"] else "evidence"
        else:
            pick = "judge" if len(side) % 2 == 0 else "evidence"
        side[g] = pick
        bases[pick] += sum(r["gbp"] for r in groups[g])
    out = []
    for chosen in ("evidence", "judge"):
        members = [r for g, set_ in side.items() if set_ == chosen for r in groups[g]]
        kept = {r["run"] for r in cap_set(members, max_gbp_set, max_runs_set)}
        out += [{**r, "set": chosen if r["run"] in kept else "unused", "unit": unit} for r in members]
    return sorted(out, key=lambda r: (r["set"], r["run"]))


def fastq_files(row):
    """The FASTQ files of one run of ``plan``'s table: ``[(kind, url, md5), ...]`` with kind ``1`` / ``2`` (paired) or ``U`` (single).
    ENA lists ``ftp.sra.ebi.ac.uk/...`` paths (fetched over https); it lists ``X_1.fastq.gz;X_2.fastq.gz`` for paired runs (sometimes also an unpaired ``X.fastq.gz``, ignored) and ``X.fastq.gz`` for single."""
    urls = [u for u in row["fastq_urls"].split(";") if u]
    md5s = (row.get("fastq_md5") or "").split(";")
    md5s += [""] * (len(urls) - len(md5s))
    named = {}
    for url, md5 in zip(urls, md5s):
        full = url if "://" in url else f"https://{url}"
        for suffix, kind in (("_1.fastq.gz", "1"), ("_2.fastq.gz", "2")):
            if url.endswith(suffix):
                named[kind] = (kind, full, md5)
        if not url.endswith(("_1.fastq.gz", "_2.fastq.gz")) and "U" not in named and "1" not in named:
            named["U"] = ("U", full, md5)
    if "1" in named and "2" in named:
        return [named["1"], named["2"]]
    if "U" in named and len(named) == 1:
        return [named["U"]]
    if "1" in named:                                  # a paired run with only one mate listed: use it as single-end
        return [("U", named["1"][1], named["1"][2])]
    return list(named.values())


def write_tsv(rows, path, columns):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore", restval="")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


# --- junctions from alignments -------------------------------------------------------------------------------------------------------

def junctions_from_cigar(pos, cigar, min_overhang=8):
    """Introns of one alignment, ``[(start, end), ...]`` (1-based inclusive): the ``N`` operations of the CIGAR whose aligned blocks on both
    sides (the M / = / X bases between two introns) have >= ``min_overhang`` bases. ``pos`` is the 1-based start on the reference."""
    blocks, current, ref, introns = [], 0, pos, []
    for length, op in ((int(n), o) for n, o in CIGAR_RE.findall(cigar)):
        if op in "M=X":
            current += length
            ref += length
        elif op == "D":
            ref += length
        elif op == "N":
            introns.append((ref, ref + length - 1))
            blocks.append(current)
            current = 0
            ref += length
    blocks.append(current)
    return [introns[i] for i in range(len(introns)) if blocks[i] >= min_overhang and blocks[i + 1] >= min_overhang]


def junctions_from_sam(lines, min_mapq=1, min_overhang=8, min_intron=20, max_intron=500000):
    """``{(contig, start, end, strand): reads}`` from SAM text lines; uniquely mapped reads only."""
    counts = defaultdict(int)
    for line in lines:
        if line.startswith("@") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 11 or int(f[1]) & 0x4 or int(f[1]) & 0x100 or "N" not in f[5]:
            continue
        tags = {t[:2]: t[5:] for t in f[11:] if len(t) > 5}
        if not (int(tags["NH"]) == 1 if "NH" in tags else int(f[4]) >= min_mapq):          # uniquely mapped (NH, else MAPQ)
            continue
        strand = tags.get("XS", ".")
        if strand not in "+-":
            strand = "."
        for start, end in junctions_from_cigar(int(f[3]), f[5], min_overhang):
            if min_intron <= end - start + 1 <= max_intron:
                counts[(f[2], start, end, strand)] += 1
    return counts


def read_star_sj(lines):
    """``{(contig, start, end, strand): unique reads}`` from STAR ``SJ.out.tab`` (strand 0 = undefined, 1 = +, 2 = -)."""
    counts = defaultdict(int)
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < 7:
            continue
        counts[(f[0], int(f[1]), int(f[2]), {"1": "+", "2": "-"}.get(f[3], "."))] += int(f[6])
    return counts


def junction_rows(counts):
    return [{"contig": c, "start": s, "end": e, "strand": st, "reads": n, "runs": 1} for (c, s, e, st), n in sorted(counts.items())]


def merge_junctions(tables):
    """Sum several junction tables (one per run). An unstranded (``.``) junction is merged into a stranded one at the same coordinates."""
    total, runs = defaultdict(int), defaultdict(int)
    for rows in tables:
        for r in rows:
            key = (r["contig"], int(r["start"]), int(r["end"]), r["strand"])
            total[key] += int(r["reads"])
            runs[key] += int(r.get("runs") or 1)
    for key in [k for k in total if k[3] == "."]:
        stranded = [k for k in total if k[:3] == key[:3] and k[3] in "+-"]
        if stranded:
            best = max(stranded, key=lambda k: total[k])
            total[best] += total.pop(key)
            runs[best] = max(runs[best], runs.pop(key))
    return [{"contig": c, "start": s, "end": e, "strand": st, "reads": total[(c, s, e, st)], "runs": runs[(c, s, e, st)]} for (c, s, e, st) in sorted(total)]


# --- truth set -----------------------------------------------------------------------------------------------------------------------

def read_fasta(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    seqs, name, parts = {}, None, []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        seqs[name] = "".join(parts)
    return seqs


def motif(genome, contig, start, end, strand):
    """Splice motif of an intron on its transcript strand, e.g. ``GT-AG`` (``""`` when the contig or coordinates are not in ``genome``)."""
    seq = genome.get(contig)
    if seq is None or start < 1 or end > len(seq) or end - start < 3:
        return ""
    donor, acceptor = seq[start - 1:start + 1].upper(), seq[end - 2:end].upper()
    if strand == "-":
        donor, acceptor = acceptor.translate(COMPLEMENT)[::-1], donor.translate(COMPLEMENT)[::-1]
    return f"{donor}-{acceptor}"


def truth_junctions(rows, min_reads=3, min_runs=1, genome=None, canonical_only=False):
    """Junctions with enough support; with a genome their motif is added and unstranded ones get the strand of a canonical motif."""
    out = []
    for r in rows:
        if int(r["reads"]) < min_reads or int(r.get("runs") or 1) < min_runs:
            continue
        row = {"contig": r["contig"], "start": int(r["start"]), "end": int(r["end"]), "strand": r["strand"], "reads": int(r["reads"]),
               "runs": int(r.get("runs") or 1), "motif": "", "canonical": ""}
        if genome is not None:
            strands = [row["strand"]] if row["strand"] in "+-" else ["+", "-"]
            found = [(s, motif(genome, row["contig"], row["start"], row["end"], s)) for s in strands]
            good = [(s, m) for s, m in found if m in CANONICAL]
            s, m = good[0] if good else found[0]
            row.update({"motif": m, "canonical": "yes" if good else "no", "strand": s if good else row["strand"]})
            if canonical_only and not good:
                continue
        out.append(row)
    return out


class JunctionIndex:
    """Truth junctions by contig for the comparison with gene models (``gff_models`` coordinates)."""

    def __init__(self, rows):
        self.exact = {}
        self.reads = {}                                   # (contig, start, end) -> reads (the largest over strands)
        self.by_contig = defaultdict(list)
        for r in rows:
            key = (r["contig"], int(r["start"]), int(r["end"]))
            self.exact.setdefault(key, set()).add(r["strand"])
            self.reads[key] = max(self.reads.get(key, 0), int(float(r.get("reads") or 0)))
            self.by_contig[r["contig"]].append((int(r["start"]), int(r["end"]), r["strand"]))
        for v in self.by_contig.values():
            v.sort()

    def supports(self, contig, start, end, strand):
        """Is the intron (contig, start, end) a truth junction on a compatible strand (``.`` fits either)?"""
        strands = self.exact.get((contig, start, end))
        return bool(strands) and (strand == "." or "." in strands or strand in strands)

    def inside(self, contig, start, end, strand):
        """Truth junctions lying within [start, end] of a gene on a compatible strand: ``[(start, end), ...]``."""
        return [(s, e) for s, e, st in self.by_contig.get(contig, []) if s >= start and e <= end and (st == "." or strand == "." or st == strand)]


def model_junction_support(model, index):
    """``(introns, supported, missed)`` of a gene model: its introns, those in the truth, and truth junctions inside the gene it lacks."""
    introns = model.introns()
    supported = [i for i in introns if index.supports(model.contig, i[0], i[1], model.strand)]
    inside = set(index.inside(model.contig, model.start, model.end, model.strand))
    return len(introns), len(supported), len(inside - set(introns))


# --- genome-wide assessment of a set of gene models against the truth ------------------------------------------------------------------------

DEPTH_BINS = [("3_9", 3, 9), ("10_99", 10, 99), ("100plus", 100, None)]          # reads supporting a truth junction
BIN_LABELS = {"3_9": "3-9 reads", "10_99": "10-99 reads", "100plus": ">= 100 reads"}


def depth_bin(reads):
    for name, low, high in DEPTH_BINS:
        if reads >= low and (high is None or reads <= high):
            return name
    return None


def _strand_ok(a, b):
    """Strands ``a`` and ``b`` can describe the same intron (``.`` = unknown fits either)."""
    return a == "." or b == "." or a == b


class SpanIndex:
    """Gene spans per contig and strand for "is this junction inside a gene?" in O(log n): spans sorted by start with the running maximum end."""

    def __init__(self, models):
        spans = defaultdict(list)
        for m in models:
            spans[(m.contig, m.strand)].append((m.start, m.end))
        self.starts, self.max_end = {}, {}
        for key, items in spans.items():
            items.sort()
            self.starts[key] = [s for s, _ in items]
            running, ends = 0, []
            for _, e in items:
                running = max(running, e)
                ends.append(running)
            self.max_end[key] = ends

    def contains(self, contig, start, end, strand):
        """Is there a span of a compatible strand with span_start <= start and end <= span_end?"""
        for s in ("+", "-") if strand == "." else (strand,):
            starts = self.starts.get((contig, s))
            if starts:
                i = bisect_right(starts, start)
                if i and self.max_end[(contig, s)][i - 1] >= end:
                    return True
        return False


def genome_wide_junction_metrics(models, index, prefix="gw"):
    """How well do the introns of a set of gene models (``{id: Model}``, any annotator, or the published annotation) agree with the RNA-seq truth?

    * ``<p>_pred_introns`` unique predicted introns (contig, start, end, strand); ``<p>_intron_precision`` = those that are truth junctions / all of them
      (a lower bound: an intron of a gene that is not expressed in the RNA-seq cannot be confirmed);
      ``<p>_intron_precision_expressed`` = the same over the introns of *expressed* predicted genes (a gene with >= 1 truth junction inside it);
    * ``<p>_truth_junctions`` truth junctions; ``<p>_junction_recall`` = those that are an intron of some predicted model. For a tool that predicts every gene
      (Augustus) this is genome-wide sensitivity; for a tool that only places marker genes it is small by design;
    * ``<p>_truth_in_loci`` truth junctions that lie inside a predicted gene, and ``<p>_junction_recall_in_loci`` the share of those that are predicted
      introns: the fair sensitivity of any tool, since it only asks about the genes the tool has;
    * the recall in loci by the depth of the junction (``_3_9``, ``_10_99``, ``_100plus`` reads): a tool that misses only the rare junctions is better than
      one that misses the well-supported ones.
    """
    predicted = defaultdict(set)                                  # (contig, start, end) -> strands of predicted introns
    expressed_introns, supported_introns, all_introns = set(), set(), set()
    for m in models.values():
        introns = m.introns()
        if not introns:
            continue
        expressed = bool(index.inside(m.contig, m.start, m.end, m.strand))
        for start, end in introns:
            key = (m.contig, start, end, m.strand)
            all_introns.add(key)
            predicted[(m.contig, start, end)].add(m.strand)
            if index.supports(m.contig, start, end, m.strand):
                supported_introns.add(key)
            if expressed:
                expressed_introns.add(key)
    spans = SpanIndex(models.values())
    share = lambda a, b: round(a / b, 4) if b else None
    out = {f"{prefix}_pred_introns": len(all_introns), f"{prefix}_intron_precision": share(len(supported_introns), len(all_introns)),
           f"{prefix}_intron_precision_expressed": share(len(expressed_introns & supported_introns), len(expressed_introns))}
    total = recovered = in_loci = in_loci_recovered = 0
    per_bin = {name: [0, 0] for name, _, _ in DEPTH_BINS}            # in loci, recovered
    for key, strands in index.exact.items():
        contig, start, end = key
        truth_strand = "." if "." in strands else sorted(strands)[0] if len(strands) == 1 else "."
        found = any(_strand_ok(truth_strand, ps) for ps in predicted.get(key, ()))
        total += 1
        recovered += found
        if spans.contains(contig, start, end, truth_strand):
            in_loci += 1
            in_loci_recovered += found
            b = depth_bin(index.reads.get(key, 0))
            if b:
                per_bin[b][0] += 1
                per_bin[b][1] += found
    out.update({f"{prefix}_truth_junctions": total, f"{prefix}_junction_recall": share(recovered, total), f"{prefix}_truth_in_loci": in_loci,
                f"{prefix}_junction_recall_in_loci": share(in_loci_recovered, in_loci)})
    for name, (n, hit) in per_bin.items():
        out[f"{prefix}_junction_recall_in_loci_{name}"] = share(hit, n)
    return out


def truth_report(evidence_rows, judge_rows, truth_rows, reference_models=None, min_reads=3, min_published_introns=500, min_supported=0.2, min_intron_length=20,
                 min_truth_junctions=500, min_canonical=0.7):
    """Quality of one genome's RNA-seq truth: size, depth, splice motifs, reproducibility between the evidence and judge runs, and agreement with the published annotation.

    * ``reproducibility``: the junctions of the evidence runs (>= ``min_reads`` reads) against the judge runs: ``evidence_confirmed`` = share of evidence junctions that are
      also in the judge set, ``judge_found`` = share of judge junctions that are in the evidence set, and the same restricted to deeply supported judge junctions
      (``judge_found_10plus``). Two independent sets of runs should find the same well-expressed junctions; the numbers are a ceiling for what any tool can agree on.
    * with the published models: ``published_introns_supported`` = share of the published introns that the judge truth confirms, and ``truth_in_published`` =
      share of the truth junctions inside a published gene that are published introns (low = the annotation misses real introns).
    * ``truth_ok`` / ``truth_issue``: can this truth be used to judge introns? Not when the published annotation has fewer than ``min_published_introns`` introns
      (an intron-poor genome, or trans-splicing: in trypanosomes the spliced-leader joins read as thousands of long "junctions" that are not introns), when its
      median intron is shorter than ``min_intron_length`` (the aligner cannot see it: ciliate introns of 15 bp), when the truth junctions are on contigs the annotation
      does not have (``contig_overlap`` < 0.5: RefSeq and GenBank sequence names differ), or when the RNA-seq confirms fewer than ``min_supported`` of the published
      introns (wrong species or strain, or a coordinate mismatch). Without published models (panel genomes with no annotation) the checks that need none are used:
      fewer than ``min_truth_junctions`` truth junctions (intron-poor, shallow, or the wrong species) or a canonical (GT-AG, GC-AG, AT-AC) share below ``min_canonical``
      (spurious junctions: trans-splicing, a bad alignment); a report without evidence runs (``judge_only``) has empty reproducibility columns.
    """
    keyset = lambda rows, k=min_reads: {(r["contig"], int(r["start"]), int(r["end"])) for r in rows if int(float(r["reads"])) >= k}
    evidence, judge = keyset(evidence_rows), keyset(judge_rows)
    judge_reads = {(r["contig"], int(r["start"]), int(r["end"])): int(float(r["reads"])) for r in judge_rows}
    share = lambda a, b: round(a / b, 4) if b else None
    deep = {k for k in judge if judge_reads[k] >= 10}
    out = {"evidence_junctions": len(evidence), "judge_junctions": len(judge), "truth_junctions": len(truth_rows),
           "evidence_confirmed": share(len(evidence & judge), len(evidence)), "judge_found": share(len(evidence & judge), len(judge)),
           "judge_found_10plus": share(len(evidence & deep), len(deep)), "jaccard": share(len(evidence & judge), len(evidence | judge))}
    canonical = [r for r in truth_rows if r.get("canonical")]
    out["canonical_share"] = share(sum(r["canonical"] == "yes" for r in canonical), len(canonical))
    reads = sorted(int(float(r["reads"])) for r in truth_rows)
    out["median_reads"] = reads[len(reads) // 2] if reads else None
    for name, low, high in DEPTH_BINS:
        out[f"truth_{name}"] = sum(1 for n in reads if n >= low and (high is None or n <= high))
    if reference_models is not None:
        index = JunctionIndex(truth_rows)
        published = {(m.contig, a, b, m.strand) for m in reference_models.values() for a, b in m.introns()}
        supported = sum(index.supports(c, a, b, st) for c, a, b, st in published)
        spans = SpanIndex(reference_models.values())
        pub_keys = {(c, a, b) for c, a, b, _ in published}
        in_published = [k for k, strands in index.exact.items() if spans.contains(k[0], k[1], k[2], "." if len(strands) != 1 else next(iter(strands)))]
        lengths = sorted(b - a + 1 for _, a, b, _ in published)
        ref_contigs = {m.contig for m in reference_models.values()}
        truth_contigs = {r["contig"] for r in truth_rows}
        overlap = share(len(truth_contigs & ref_contigs), len(truth_contigs))
        out.update({"published_introns": len(published), "published_introns_supported": share(supported, len(published)),
                    "published_median_intron": lengths[len(lengths) // 2] if lengths else None, "contig_overlap": overlap,
                    "truth_in_published_genes": len(in_published), "truth_in_published": share(sum(k in pub_keys for k in in_published), len(in_published))})
        issues = []
        if overlap is not None and overlap < 0.5:
            issues.append("the contig names of the annotation and the genome differ")
        if len(published) < min_published_introns:
            issues.append(f"the published annotation has only {len(published)} introns (intron-poor, or trans-splicing that makes spurious junctions)")
        elif out["published_median_intron"] is not None and out["published_median_intron"] < min_intron_length:
            issues.append(f"the published introns (median {out['published_median_intron']} bp) are shorter than the aligner can detect ({min_intron_length} bp)")
        elif share(supported, len(published)) is not None and share(supported, len(published)) < min_supported:
            issues.append(f"RNA-seq confirms only {100 * supported / len(published):.0f} % of the published introns (species or strain mismatch?)")
        out.update({"truth_ok": "no" if issues else "yes", "truth_issue": "; ".join(issues)})
    else:
        issues = []
        if len(truth_rows) < min_truth_junctions:
            issues.append(f"only {len(truth_rows)} truth junctions (intron-poor, shallow RNA-seq, or the wrong species)")
        if out["canonical_share"] is not None and out["canonical_share"] < min_canonical:
            issues.append(f"only {100 * out['canonical_share']:.0f} % canonical splice motifs (spurious junctions: trans-splicing, tiny introns, a bad alignment)")
        out.update({"truth_ok": "no" if issues else "yes", "truth_issue": "; ".join(issues)})
    return out


# --- command line --------------------------------------------------------------------------------------------------------------------

def open_text(path):
    if str(path) == "-":
        return sys.stdin
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r", encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("plan")
    p.add_argument("--taxid"); p.add_argument("--runs-tsv", help="ENA run table to use instead of querying ENA (tests, offline)")
    p.add_argument("--out", required=True)
    p.add_argument("--min-gbp", type=float, default=0.5); p.add_argument("--max-gbp-set", type=float, default=20.0)
    p.add_argument("--max-runs-set", type=int, default=6); p.add_argument("--seed", type=int, default=1)
    s = sub.add_parser("sam")
    s.add_argument("sam"); s.add_argument("out")
    s.add_argument("--min-mapq", type=int, default=1); s.add_argument("--min-overhang", type=int, default=8)
    s.add_argument("--min-intron", type=int, default=20); s.add_argument("--max-intron", type=int, default=500000)
    j = sub.add_parser("star-sj")
    j.add_argument("sj"); j.add_argument("out")
    u = sub.add_parser("urls")
    u.add_argument("runs"); u.add_argument("run")
    m = sub.add_parser("merge")
    m.add_argument("tables", nargs="+"); m.add_argument("--out", required=True)
    rp = sub.add_parser("report")
    rp.add_argument("--evidence", default=None, help="evidence-set junctions (omitted with rnaseq_truth.judge_only: no reproducibility columns)")
    rp.add_argument("--judge", required=True); rp.add_argument("--truth", required=True)
    rp.add_argument("--reference", default=None); rp.add_argument("--min-reads", type=int, default=3); rp.add_argument("--out", required=True)
    rp.add_argument("--genome", default="")
    t = sub.add_parser("truth")
    t.add_argument("junctions"); t.add_argument("out")
    t.add_argument("--min-reads", type=int, default=3); t.add_argument("--min-runs", type=int, default=1)
    t.add_argument("--genome", default=None); t.add_argument("--canonical-only", action="store_true")
    args = parser.parse_args(argv)
    if args.command == "plan":
        if bool(args.taxid) == bool(args.runs_tsv):
            parser.error("give --taxid or --runs-tsv")
        raw = read_tsv(args.runs_tsv) if args.runs_tsv else ena_runs(args.taxid)
        rows = split_runs(usable_runs(raw, args.min_gbp), args.max_gbp_set, args.max_runs_set, args.seed)
        write_tsv(rows, args.out, RUN_COLUMNS)
        n = lambda name: sum(r["set"] == name for r in rows)
        gb = lambda name: sum(r["gbp"] for r in rows if r["set"] == name)
        print(f"{len(raw)} runs listed, {len(rows)} usable; evidence {n('evidence')} runs / {gb('evidence'):.1f} Gbp, judge {n('judge')} runs / {gb('judge'):.1f} Gbp, "
              f"separated by {rows[0]['unit'] if rows else '-'}")
    elif args.command == "sam":
        with open_text(args.sam) as handle:
            counts = junctions_from_sam(handle, args.min_mapq, args.min_overhang, args.min_intron, args.max_intron)
        write_tsv(junction_rows(counts), args.out, JUNCTION_COLUMNS)
        print(f"{len(counts)} junctions, {sum(counts.values())} reads")
    elif args.command == "star-sj":
        with open_text(args.sj) as handle:
            counts = read_star_sj(handle)
        write_tsv(junction_rows(counts), args.out, JUNCTION_COLUMNS)
        print(f"{len(counts)} junctions")
    elif args.command == "urls":
        row = next((r for r in read_tsv(args.runs) if r["run"] == args.run), None)
        if row is None:
            parser.error(f"run {args.run} is not in {args.runs}")
        for kind, url, md5 in fastq_files(row):
            print(f"{kind}\t{url}\t{md5}")
    elif args.command == "report":
        reference = None
        if args.reference:
            from gff_models import read_models
            reference = read_models(args.reference)
        row = truth_report(read_tsv(args.evidence) if args.evidence else [], read_tsv(args.judge), read_tsv(args.truth), reference, args.min_reads)
        row = {"genome_acc": args.genome, **row}
        write_tsv([row], args.out, list(row))
        print(f"truth {row['truth_junctions']} junctions; evidence confirmed {row['evidence_confirmed']}, judge found {row['judge_found']} (>=10 reads: {row['judge_found_10plus']})"
              + (f"; published introns supported {row['published_introns_supported']}, truth in published {row['truth_in_published']}" if reference is not None else ""))
    elif args.command == "merge":
        rows = merge_junctions([read_tsv(t) for t in args.tables])
        write_tsv(rows, args.out, JUNCTION_COLUMNS)
        print(f"{len(rows)} junctions from {len(args.tables)} runs")
    else:
        genome = read_fasta(args.genome) if args.genome else None
        rows = truth_junctions(read_tsv(args.junctions), args.min_reads, args.min_runs, genome, args.canonical_only)
        write_tsv(rows, args.out, JUNCTION_COLUMNS + ["motif", "canonical"])
        known = [r for r in rows if r["canonical"]]
        print(f"{len(rows)} truth junctions" + (f", {sum(r['canonical'] == 'yes' for r in known)} canonical" if known else ""))


if __name__ == "__main__":
    main()
