#!/usr/bin/env python3
"""Which marker OGs does a published annotation contain? (the yardstick of the annotator benchmark)

    reference_truth.py HITS.tsv REFERENCE.gff[.gz] OUT.tsv [--min-coverage 0.5] [--ratio 0.5]
    reference_truth.py --diamond REFS.faa PROTEOME.faa OUT.tsv --gff REFERENCE.gff [--threads 4]

HITS.tsv is DIAMOND blastp of the marker reference proteins (``<gene>|<og>``, query) against the published proteome (subject),
``--outfmt 6 qseqid sseqid qlen qstart qend bitscore`` (all HSPs). For each OG:

* a published protein *supports* the OG when some reference protein of the OG aligns over >= ``--min-coverage`` of its length.
  This is deliberately more lenient than the 0.8 a Complete call needs in ``orthodb_place.py``: a single HSP of a distant (or
  very long) reference rarely spans 80% of it, and the truth should contain every gene that is really the marker;
* proteins are collapsed to genes with the GFF (isoforms of one gene count once);
* ``single``  exactly one gene supports it, or a second gene's best score is below ``--ratio`` of the first's (a distant paralog);
  ``multi``   two or more genes support it comparably (not used as truth: which one is the marker is ambiguous);
  ``missing`` no gene supports it.

Output ``og, protein, gene, status, score`` (``protein`` = best supporting protein of the winning gene).

The same ``decide`` is used for a tool's predicted proteome (see ``gff_to_proteins.py``), so every annotator, and the published
annotation, is judged by one rule: which marker OGs does its protein set contain?
"""
import argparse
import csv
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gff_models import read_models  # noqa: E402


def protein_to_gene(models):
    out = {}
    for model in models.values():
        for protein in model.proteins:
            out[protein] = model.gene
    return out


def union_length(intervals):
    """Number of positions covered by 1-based inclusive ``(start, end)`` intervals."""
    total, last = 0, 0
    for start, end in sorted(intervals):
        start = max(start, last + 1)
        if end >= start:
            total += end - start + 1
            last = end
    return total


def decide(hits, gene_of, ogs=None, min_coverage=0.5, ratio=0.5):
    """``hits``: iterable of (query, subject, qlen, qstart, qend, bitscore), any number of HSPs per pair.

    The covered share of a query is the union of its HSPs on that subject (a distant protein aligns in several pieces).
    Returns ``{og: row}`` (``ogs``: also list the OGs without hits).
    """
    pairs = defaultdict(lambda: [0, [], 0.0])        # (query, subject) -> [qlen, intervals, summed bitscore]
    for query, subject, qlen, qstart, qend, score in hits:
        entry = pairs[(query, subject)]
        entry[0] = float(qlen)
        entry[1].append((int(qstart), int(qend)))
        entry[2] += float(score)
    support = defaultdict(dict)              # og -> gene -> (best score, protein)
    for (query, subject), (qlen, intervals, score) in pairs.items():
        if union_length(intervals) / qlen < min_coverage:
            continue
        og = query.rpartition("|")[2]
        gene = gene_of.get(subject, subject)
        if gene not in support[og] or score > support[og][gene][0]:
            support[og][gene] = (score, subject)
    rows = {}
    for og in sorted(set(support) | set(ogs or ())):
        genes = sorted(support.get(og, {}).items(), key=lambda kv: (-kv[1][0], kv[0]))
        if not genes:
            rows[og] = {"og": og, "protein": "", "gene": "", "status": "missing", "score": 0}
            continue
        (gene, (score, protein)) = genes[0]
        status = "multi" if len(genes) > 1 and genes[1][1][0] >= ratio * score else "single"
        rows[og] = {"og": og, "protein": protein, "gene": gene, "status": status, "score": score}
    return rows


def read_hits(path):
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if row and not row[0].startswith("#"):
                yield tuple(row[:6])


def og_names(refs_fasta):
    with open(refs_fasta, encoding="utf-8") as handle:
        return sorted({l[1:].strip().rpartition("|")[2] for l in handle if l.startswith(">")})


def run_diamond(refs, proteome, out, threads=4, diamond="diamond", evalue="1e-5"):
    with tempfile.TemporaryDirectory() as tmp:
        db = Path(tmp) / "db"
        subprocess.run([diamond, "makedb", "--in", str(proteome), "--db", str(db), "--threads", str(threads), "--quiet"], check=True)
        subprocess.run([diamond, "blastp", "-q", str(refs), "-d", str(db), "-o", str(out), "--outfmt", "6", "qseqid", "sseqid", "qlen",
                        "qstart", "qend", "bitscore", "--more-sensitive", "--evalue", evalue, "--threads", str(threads), "--quiet",
                        "--max-target-seqs", "20"], check=True)


def write_truth(rows, path):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["og", "protein", "gene", "status", "score"], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows[k] for k in sorted(rows))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("a"); parser.add_argument("b"); parser.add_argument("out")
    parser.add_argument("--diamond", action="store_true", help="a = reference proteins FASTA, b = proteome FASTA: run DIAMOND first")
    parser.add_argument("--gff", default=None, help="reference GFF (with --diamond; otherwise the second positional argument)")
    parser.add_argument("--min-coverage", type=float, default=0.5)
    parser.add_argument("--ratio", type=float, default=0.5)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--diamond-path", default="diamond")
    args = parser.parse_args(argv)
    if args.diamond:
        refs, proteome, gff = args.a, args.b, args.gff
        hits_path = str(Path(args.out).with_suffix(".hits.tsv"))
        run_diamond(refs, proteome, hits_path, args.threads, args.diamond_path)
        ogs = og_names(refs)
    else:
        hits_path, gff, ogs = args.a, args.b, None
    rows = decide(read_hits(hits_path), protein_to_gene(read_models(gff)), ogs, args.min_coverage, args.ratio)
    write_truth(rows, args.out)
    counts = defaultdict(int)
    for r in rows.values():
        counts[r["status"]] += 1
    print(f"truth: {dict(counts)}")


if __name__ == "__main__":
    main()
