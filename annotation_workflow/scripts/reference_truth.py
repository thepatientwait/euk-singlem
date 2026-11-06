#!/usr/bin/env python3
"""Which marker OGs does a published annotation contain? (the yardstick of the annotator benchmark)

    reference_truth.py HITS.tsv REFERENCE.gff[.gz] OUT.tsv [--min-coverage 0.5] [--ratio 0.5]
    reference_truth.py --diamond REFS.faa PROTEOME.faa OUT.tsv --gff REFERENCE.gff [--threads 4]

HITS.tsv is DIAMOND blastp of the marker reference proteins (``<gene>|<og>``, query) against the published proteome (subject),
``--outfmt 6 qseqid sseqid qlen qstart qend bitscore [slen sstart send]`` (all HSPs; the last three columns are optional). For each OG:

* a published protein *supports* the OG when some reference protein of the OG aligns over >= ``--min-coverage`` of its length.
  This is deliberately more lenient than the 0.8 a Complete call needs in ``orthodb_place.py``: a single HSP of a distant (or
  very long) reference rarely spans 80% of it, and the truth should contain every gene that is really the marker;
* proteins are collapsed to genes with the GFF (isoforms of one gene count once);
* ``single``  exactly one gene supports it, or a second gene's best score is below ``--ratio`` of the first's (a distant paralog);
  ``multi``   two or more genes support it comparably (not used as truth: which one is the marker is ambiguous);
  ``missing`` no gene supports it.

Output ``og, protein, gene, status, score, tier, qcov, scov, rbh, weak_reason`` (``protein`` = best supporting protein of the winning gene).

``tier`` grades the evidence for the winning gene, so the yardstick can be restricted to genes that really are the marker
(``compare_models.py --truth-tier strong``). It is ``strong`` when the best reference protein of the winning gene

* aligns over >= ``--strong-qcov`` (0.8) of its own length (``qcov``) and, when HITS has the subject columns (``slen sstart send``),
  covers >= ``--strong-scov`` (0.7) of the published protein (``scov``): a full-length match in both directions, not a domain hit;
* scores >= ``--min-score`` bits (100): weak look-alikes (bitscore < 100) are not accepted as the marker;
* is a reciprocal best hit (``rbh`` = 1): the published protein's best-scoring reference gene belongs to this OG and no reference gene
  outside the OG scores within ``--rbh-ratio`` (0.9) of it. Genes in several (nested) OGs count for each of them.

otherwise ``weak``; ``weak_reason`` lists the failed criteria (``qcov``, ``scov``, ``score``, ``rbh``). OGs without a gene stay ``missing``
(no tier). The ``multi`` exclusion is independent of the tier.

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


def _pair_table(hits):
    """``(query, subject) -> {qlen, q: intervals, slen, s: intervals, score}`` (HSPs of one pair combined)."""
    pairs = {}
    for hit in hits:
        query, subject, qlen, qstart, qend, score = hit[:6]
        entry = pairs.setdefault((query, subject), {"qlen": float(qlen), "q": [], "slen": None, "s": [], "score": 0.0})
        entry["q"].append((int(qstart), int(qend)))
        entry["score"] += float(score)
        if len(hit) >= 9 and hit[6] not in ("", None):
            entry["slen"] = float(hit[6])
            sstart, send = int(hit[7]), int(hit[8])
            entry["s"].append((min(sstart, send), max(sstart, send)))
    return pairs


def _reciprocal_best(og, subject, pairs_of_subject, genes_of_og, ratio):
    """Is ``subject``'s best-scoring reference gene a member of ``og``, with no gene outside the OG within ``ratio`` of it?"""
    best_score = max(p["score"] for p in pairs_of_subject.values())
    top = sorted((q for q, p in pairs_of_subject.items() if p["score"] == best_score))[0]
    if top.rpartition("|")[0] not in genes_of_og[og]:
        return False
    return not any(p["score"] >= ratio * best_score and q.rpartition("|")[0] not in genes_of_og[og] for q, p in pairs_of_subject.items())


def decide(hits, gene_of, ogs=None, min_coverage=0.5, ratio=0.5, strong_qcov=0.8, strong_scov=0.7, min_score=100.0, rbh_ratio=0.9):
    """``hits``: iterable of (query, subject, qlen, qstart, qend, bitscore[, slen, sstart, send]), any number of HSPs per pair.

    The covered share of a query is the union of its HSPs on that subject (a distant protein aligns in several pieces).
    Returns ``{og: row}`` (``ogs``: also list the OGs without hits); the row has the evidence ``tier`` (module doc).
    """
    pairs = _pair_table(hits)
    by_subject = defaultdict(dict)
    genes_of_og = defaultdict(set)
    for (query, subject), entry in pairs.items():
        by_subject[subject][query] = entry
        genes_of_og[query.rpartition("|")[2]].add(query.rpartition("|")[0])
    support = defaultdict(dict)              # og -> gene -> (best score, protein, query)
    for (query, subject), entry in pairs.items():
        if union_length(entry["q"]) / entry["qlen"] < min_coverage:
            continue
        og = query.rpartition("|")[2]
        gene = gene_of.get(subject, subject)
        if gene not in support[og] or entry["score"] > support[og][gene][0]:
            support[og][gene] = (entry["score"], subject, query)
    rows = {}
    for og in sorted(set(support) | set(ogs or ())):
        genes = sorted(support.get(og, {}).items(), key=lambda kv: (-kv[1][0], kv[0]))
        if not genes:
            rows[og] = {"og": og, "protein": "", "gene": "", "status": "missing", "score": 0, "tier": "", "qcov": "", "scov": "",
                        "rbh": "", "weak_reason": ""}
            continue
        (gene, (score, protein, query)) = genes[0]
        status = "multi" if len(genes) > 1 and genes[1][1][0] >= ratio * score else "single"
        entry = pairs[(query, protein)]
        qcov = union_length(entry["q"]) / entry["qlen"]
        scov = union_length(entry["s"]) / entry["slen"] if entry["slen"] else None
        rbh = _reciprocal_best(og, protein, by_subject[protein], genes_of_og, rbh_ratio)
        failed = [name for name, ok in (("qcov", qcov >= strong_qcov), ("scov", scov is None or scov >= strong_scov),
                                        ("score", score >= min_score), ("rbh", rbh)) if not ok]
        rows[og] = {"og": og, "protein": protein, "gene": gene, "status": status, "score": score, "tier": "weak" if failed else "strong",
                    "qcov": round(qcov, 3), "scov": "" if scov is None else round(scov, 3), "rbh": int(rbh), "weak_reason": ",".join(failed)}
    return rows


def read_hits(path):
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if row and not row[0].startswith("#"):
                yield tuple(row[:9])


def og_names(refs_fasta):
    with open(refs_fasta, encoding="utf-8") as handle:
        return sorted({l[1:].strip().rpartition("|")[2] for l in handle if l.startswith(">")})


def run_diamond(refs, proteome, out, threads=4, diamond="diamond", evalue="1e-5"):
    with tempfile.TemporaryDirectory() as tmp:
        db = Path(tmp) / "db"
        subprocess.run([diamond, "makedb", "--in", str(proteome), "--db", str(db), "--threads", str(threads), "--quiet"], check=True)
        subprocess.run([diamond, "blastp", "-q", str(refs), "-d", str(db), "-o", str(out), "--outfmt", "6", "qseqid", "sseqid", "qlen",
                        "qstart", "qend", "bitscore", "slen", "sstart", "send", "--more-sensitive", "--evalue", evalue, "--threads", str(threads), "--quiet",
                        "--max-target-seqs", "20"], check=True)


TRUTH_COLUMNS = ["og", "protein", "gene", "status", "score", "tier", "qcov", "scov", "rbh", "weak_reason"]


def write_truth(rows, path):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=TRUTH_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows[k] for k in sorted(rows))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("a"); parser.add_argument("b"); parser.add_argument("out")
    parser.add_argument("--diamond", action="store_true", help="a = reference proteins FASTA, b = proteome FASTA: run DIAMOND first")
    parser.add_argument("--gff", default=None, help="reference GFF (with --diamond; otherwise the second positional argument)")
    parser.add_argument("--min-coverage", type=float, default=0.5)
    parser.add_argument("--ratio", type=float, default=0.5)
    parser.add_argument("--strong-qcov", type=float, default=0.8, help="strong tier: share of the reference protein aligned")
    parser.add_argument("--strong-scov", type=float, default=0.7, help="strong tier: share of the published protein aligned (needs slen/sstart/send)")
    parser.add_argument("--min-score", type=float, default=100.0, help="strong tier: minimum bitscore")
    parser.add_argument("--rbh-ratio", type=float, default=0.9, help="strong tier: no reference gene outside the OG within this share of the best score")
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
    rows = decide(read_hits(hits_path), protein_to_gene(read_models(gff)), ogs, args.min_coverage, args.ratio,
                  args.strong_qcov, args.strong_scov, args.min_score, args.rbh_ratio)
    write_truth(rows, args.out)
    counts = defaultdict(int)
    for r in rows.values():
        counts[r["status"]] += 1
    tiers = defaultdict(int)
    for r in rows.values():
        if r["tier"]:
            tiers[f"{r['status']}/{r['tier']}"] += 1
    print(f"truth: {dict(counts)}; evidence tiers: {dict(tiers)}")


if __name__ == "__main__":
    main()
