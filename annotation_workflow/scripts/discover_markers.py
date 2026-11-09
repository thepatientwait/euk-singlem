#!/usr/bin/env python3
"""Find marker families in the genomes themselves: predicted genes -> OrthoDB orthologous groups -> groups that are present, single-copy and
conserved within families (the data-driven candidate list for the annotation workflow).

    discover_markers.py augustus-proteins GFF[.gz] OUT.faa[.gz] --prefix ACC [--min-length 30]
    discover_markers.py assign HITS.tsv PROTEINS.faa[.gz] ASSIGN.tsv --stats STATS.tsv [--min-bitscore 60] [--min-qcov 0.5] [--max-evalue 1e-5]
    discover_markers.py candidates DISCOVERY.tsv ASSIGN_DIR OUT.tsv --refset NAME=Clade,Clade ... [--min-presence 0.8] [--min-single 0.8]
                        [--min-conservation 0] [--min-conservation-families 8] [--min-genomes 8] [--per-clade 1500] [--summary SUMMARY.txt]

The discovery set (``benchmark_panel.py discovery``) has up to three genera of every family, one genome per genus. Each genome is annotated
genome-wide by one gene predictor (the pipeline's choice; Augustus is the default), the predicted proteins are searched against the OrthoDB
eukaryote sequences with DIAMOND (hits are named ``<gene>|<og>``), and the best hit gives a protein its OG (``assign``: bitscore, query coverage and
e-value cut-offs). A genome then has, for every OG, a number of copies.

``candidates`` scores every OG in every clade (a clade is a refset's clade list; a genome belongs to the clades of its refset):

* ``presence``: share of the clade's discovery genomes that have the OG; ``single_share``: of those, the share with exactly one copy;
* ``family_presence``: share of the clade's families with the OG in at least one sampled genus;
* ``conservation`` (within-family): among the families with >= 2 sampled genera that have the OG somewhere, the mean share of their sampled genera
  that have it (1.0 = every genus of every such family). A group found in one genus but not in its relatives is a prediction accident or a lineage-specific
  gene, not a stable marker. It is only judged when >= ``--min-conservation-families`` such families exist; otherwise the OG is kept and the column is empty;
* an OG is a candidate for a clade when presence >= ``--min-presence``, single_share >= ``--min-single`` and the clade has >= ``--min-genomes`` genomes; the best
  ``--per-clade`` by presence x single_share are kept. Conservation is REPORTED, not used: ``--min-conservation`` is 0 (no filter) unless set, and it never
  enters the ranking. ``candidates_summary.txt`` gives the rates (how many candidates have conservation >= 0.9 / 0.95 / 1.0, per clade).

The output has the format of ``og_candidates.py select`` (``og, clades, species, <clade>_presence, <clade>_single_share, ...``) plus
``<clade>_family_presence``, ``<clade>_conservation`` and ``<clade>_genomes``, so the reference-protein step takes it unchanged.

Caveats: single-copy is judged on predicted genes, and a predictor that splits a gene in two counts it twice, so ``single_share`` is a lower bound;
proteins without an OrthoDB hit are not scored (their share is in the stats), so a gene family that OrthoDB lacks cannot become a candidate here.
"""
import argparse
import csv
import gzip
import sys
from collections import Counter, defaultdict
from pathlib import Path

CLADE_COLUMNS = ("presence", "single_share", "family_presence", "conservation", "genomes")


def open_text(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode, encoding="utf-8")


# --- proteins from Augustus ----------------------------------------------------------------------------------------------------------

def augustus_proteins(lines, prefix, min_length=30):
    """``(id, sequence)`` of every gene of an Augustus run made with ``--protein=on`` (the sequence sits in ``# protein sequence = [...]`` comments)."""
    gene, buffer = "", None
    for raw in lines:
        line = raw.rstrip("\n")
        if line.startswith("# start gene "):
            gene = line.split()[-1]
        if buffer is None and line.startswith("# protein sequence = ["):
            buffer = []
            line = line.split("[", 1)[1]
        elif buffer is not None:
            line = line[2:] if line.startswith("# ") else line.lstrip("#")
        else:
            continue
        line = line.strip()
        done = line.endswith("]")
        buffer.append(line[:-1] if done else line)
        if done:
            sequence = "".join(buffer).replace("*", "")
            if gene and len(sequence) >= min_length:
                yield f"{prefix}|{gene}", sequence
            buffer = None


# --- protein -> OG ---------------------------------------------------------------------------------------------------------------------

def best_assignments(hits, min_bitscore=60.0, min_qcov=0.5, max_evalue=1e-5):
    """``{protein: (og, bitscore, qcov)}`` from DIAMOND rows ``(query, subject, qlen, slen, qstart, qend, sstart, send, bitscore, evalue)``.

    The best-scoring hit of a protein decides (subjects are named ``<gene>|<og>``); it must pass the bitscore, e-value and query-coverage cut-offs,
    otherwise the protein stays unassigned.
    """
    best = {}
    for row in hits:
        query, subject = row[0], row[1]
        bits, evalue = float(row[8]), float(row[9])
        if query not in best or bits > best[query][0]:
            qlen = float(row[2])
            qcov = (abs(int(row[5]) - int(row[4])) + 1) / qlen if qlen else 0.0
            best[query] = (bits, evalue, qcov, subject.rpartition("|")[2])
    return {q: (og, bits, round(qcov, 3)) for q, (bits, evalue, qcov, og) in best.items() if bits >= min_bitscore and qcov >= min_qcov and evalue <= max_evalue}


def read_hits(path):
    with open_text(path) as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) >= 10:
                yield tuple(row[:10])


def count_proteins(path):
    with open_text(path) as handle:
        return sum(1 for line in handle if line.startswith(">"))


def write_assignment(assigned, path):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        handle.write("protein\tog\tbitscore\tqcov\n")
        for protein in sorted(assigned):
            og, bits, qcov = assigned[protein]
            handle.write(f"{protein}\t{og}\t{bits}\t{qcov}\n")


def copies(assigned):
    """``{og: number of proteins}``."""
    return Counter(og for og, _, _ in assigned.values())


def read_copies(path):
    out = Counter()
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            out[row["og"]] += 1
    return out


# --- candidates ------------------------------------------------------------------------------------------------------------------------

def read_panel(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def clade_genomes(panel, refsets):
    """``{clade: [panel rows]}``; a genome belongs to every clade of its refset."""
    out = defaultdict(list)
    for row in panel:
        for clade in refsets.get(row.get("refset", ""), ()):
            out[clade].append(row)
    return dict(out)


def score_candidates(panel, copies_by_genome, refsets, clade_order, min_presence=0.8, min_single=0.8, min_conservation=0.0,
                     min_conservation_families=8, min_genomes=8, per_clade=1500):
    """``(chosen, stats)``: ``chosen`` = ``{og: [clades it was chosen for]}``; ``stats`` = ``{clade: {og: dict of presence, single_share, ...}}`` for every chosen OG in
    every clade with enough genomes (not only the clades it was chosen for).

    ``copies_by_genome``: ``{genome_acc: {og: copies}}`` (genomes without a table are ignored).
    """
    members = clade_genomes([r for r in panel if r["genome_acc"] in copies_by_genome], refsets)
    chosen, everything = defaultdict(list), {}
    for clade in clade_order:
        genomes = members.get(clade, [])
        if len(genomes) < min_genomes:
            continue
        family_of = {g["genome_acc"]: g["family"] for g in genomes}
        sampled = Counter(family_of.values())                       # sampled genera (= genomes) per family
        present, single = Counter(), Counter()
        in_family = defaultdict(Counter)                           # og -> family -> genomes with it
        for g in genomes:
            for og, n in copies_by_genome[g["genome_acc"]].items():
                if n < 1:
                    continue
                present[og] += 1
                single[og] += n == 1
                in_family[og][family_of[g["genome_acc"]]] += 1
        n_families = len(sampled)
        scored, everything[clade] = [], {}
        for og, n_present in present.items():
            presence = n_present / len(genomes)
            single_share = single[og] / n_present
            multi = [in_family[og][f] / sampled[f] for f in in_family[og] if sampled[f] >= 2]
            conservation = sum(multi) / len(multi) if len(multi) >= min_conservation_families else None
            everything[clade][og] = {"presence": presence, "single_share": single_share, "family_presence": len(in_family[og]) / n_families,
                                     "conservation": conservation, "genomes": len(genomes)}
            if presence < min_presence or single_share < min_single:
                continue
            if conservation is not None and conservation < min_conservation:          # off by default (0)
                continue
            scored.append((-presence * single_share, og))                            # conservation is reported, not ranked on
        for _, og in sorted(scored)[:per_clade]:
            chosen[og].append(clade)
    # the numbers of a chosen OG in EVERY clade (also where it was not chosen), so the table shows where it is widespread and where it is not
    stats = {clade: {og: values for og, values in table.items() if og in chosen} for clade, table in everything.items()}
    return dict(chosen), stats


def write_candidates(path, chosen, stats, clade_order, n_genomes_with_og):
    header = ["og", "clades", "species"] + [f"{c}_{col}" for c in clade_order for col in CLADE_COLUMNS]
    fmt = lambda v: "" if v is None else (f"{v:.3f}" if isinstance(v, float) else str(v))
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\t".join(header) + "\n")
        for og in sorted(chosen):
            cells = []
            for c in clade_order:
                row = stats.get(c, {}).get(og)
                cells += [fmt(row[col]) if row else "" for col in CLADE_COLUMNS]
            handle.write("\t".join([og, ",".join(chosen[og]), str(n_genomes_with_og.get(og, 0))] + cells) + "\n")


def read_stats_tables(directory, accessions):
    """Per-genome stats written by ``assign --stats`` (``<dir>/<acc>/assign_stats.tsv``): ``{acc: {proteins, assigned, ogs}}``."""
    out = {}
    for acc in accessions:
        path = Path(directory) / acc / "assign_stats.tsv"
        if path.is_file():
            with open(path, newline="", encoding="utf-8") as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            out[acc] = {k: int(v) for k, v in row.items()}
    return out


def summary_text(panel, chosen, stats, clade_order, refsets, assign_stats, min_conservation_families):
    per_clade = Counter(c for clades in chosen.values() for c in clades)
    lines = []
    members = clade_genomes(panel, refsets)
    lines.append(f"discovery genomes with an OG table: {len(assign_stats)} of {len(panel)}")
    proteins = sum(s["proteins"] for s in assign_stats.values())
    assigned = sum(s["assigned"] for s in assign_stats.values())
    lines.append(f"predicted proteins {proteins:,}, with an OrthoDB OG {assigned:,} ({100 * assigned / max(proteins, 1):.1f} %)")
    lines.append("")
    lines.append("Within-family conservation of the candidates (not used to choose them): among the families with >= 2 sampled genera that carry an OG, the mean share of")
    lines.append("the sampled genera that have it. Rates = share of the clade's candidates with conservation at or above the value.")
    lines.append(f"{'clade':16} {'genomes':>8} {'families':>9} {'multi-genus':>12} {'candidates':>11} {'measured':>9} {'median':>7} {'>=0.9':>7} {'>=0.95':>7} {'=1.0':>7}")
    for c in clade_order:
        gs = members.get(c, [])
        fam = Counter(g["family"] for g in gs)
        multi = sum(1 for n in fam.values() if n >= 2)
        cons = sorted(v["conservation"] for og, v in stats.get(c, {}).items() if c in chosen[og] and v["conservation"] is not None)
        rate = lambda t: f"{100 * sum(x >= t - 1e-9 for x in cons) / len(cons):.0f} %" if cons else "-"
        lines.append(f"{c:16} {len(gs):>8} {len(fam):>9} {multi:>12} {per_clade[c]:>11} {len(cons):>9} {(f'{cons[len(cons) // 2]:.3f}' if cons else '-'):>7} "
                     f"{rate(0.9):>7} {rate(0.95):>7} {rate(1.0):>7}")
    lines.append("")
    lines.append(f"conservation is measured for an OG only with >= {min_conservation_families} families that have >= 2 sampled genera and carry it (else the column is empty)")
    return "\n".join(lines)


# --- command line ------------------------------------------------------------------------------------------------------------------------

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    a = sub.add_parser("augustus-proteins")
    a.add_argument("gff"); a.add_argument("out"); a.add_argument("--prefix", required=True); a.add_argument("--min-length", type=int, default=30)
    s = sub.add_parser("assign")
    s.add_argument("hits"); s.add_argument("proteins"); s.add_argument("out"); s.add_argument("--stats", required=True)
    s.add_argument("--min-bitscore", type=float, default=60.0); s.add_argument("--min-qcov", type=float, default=0.5); s.add_argument("--max-evalue", type=float, default=1e-5)
    c = sub.add_parser("candidates")
    c.add_argument("discovery"); c.add_argument("assign_dir"); c.add_argument("out")
    c.add_argument("--refset", action="append", required=True, help="NAME=Clade,Clade (as in the config's refsets)")
    c.add_argument("--clades", default=None, help="clade order of the output (default: order of first appearance in --refset)")
    c.add_argument("--min-presence", type=float, default=0.8); c.add_argument("--min-single", type=float, default=0.8)
    c.add_argument("--min-conservation", type=float, default=0.0, help="0 = report conservation, do not filter on it"); c.add_argument("--min-conservation-families", type=int, default=8)
    c.add_argument("--min-genomes", type=int, default=8); c.add_argument("--per-clade", type=int, default=1500)
    c.add_argument("--summary", default=None)
    args = parser.parse_args(argv)
    if args.command == "augustus-proteins":
        with open_text(args.gff) as handle, open_text(args.out, "wt") as out:
            n = 0
            for name, sequence in augustus_proteins(handle, args.prefix, args.min_length):
                out.write(f">{name}\n{sequence}\n")
                n += 1
        print(f"{n} proteins")
    elif args.command == "assign":
        assigned = best_assignments(read_hits(args.hits), args.min_bitscore, args.min_qcov, args.max_evalue)
        write_assignment(assigned, args.out)
        total = count_proteins(args.proteins)
        og_copies = copies(assigned)
        with open(args.stats, "w", encoding="utf-8") as handle:
            handle.write("proteins\tassigned\togs\tsingle_copy_ogs\n")
            handle.write(f"{total}\t{len(assigned)}\t{len(og_copies)}\t{sum(1 for n in og_copies.values() if n == 1)}\n")
        print(f"{len(assigned)} of {total} proteins assigned to {len(og_copies)} OGs")
    else:
        refsets = {r.split("=", 1)[0]: r.split("=", 1)[1].split(",") for r in args.refset}
        order = args.clades.split(",") if args.clades else list(dict.fromkeys(c for clades in refsets.values() for c in clades))
        panel = read_panel(args.discovery)
        by_genome = {}
        for row in panel:
            path = Path(args.assign_dir) / row["genome_acc"] / "og_assign.tsv"
            if path.is_file():
                by_genome[row["genome_acc"]] = read_copies(path)
        chosen, stats = score_candidates(panel, by_genome, refsets, order, args.min_presence, args.min_single, args.min_conservation,
                                         args.min_conservation_families, args.min_genomes, args.per_clade)
        n_with = Counter(og for table in by_genome.values() for og in table)
        write_candidates(args.out, chosen, stats, order, n_with)
        text = summary_text(panel, chosen, stats, order, refsets, read_stats_tables(args.assign_dir, [r["genome_acc"] for r in panel]), args.min_conservation_families)
        if args.summary:
            Path(args.summary).write_text(text + "\n")
        print(f"{len(chosen)} candidate OGs from {len(by_genome)} genomes\n{text}")


if __name__ == "__main__":
    main()
