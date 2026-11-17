#!/usr/bin/env python3
"""The predicted proteome of a tool: translate the CDS of its gene models (any of the GFF3 dialects of ``gff_models.py``).

    predicted_proteome.py GENOME.fa[.gz] MODELS.gff[.gz] OUT.faa[.gz] [--min-aa 30] [--keep-overlapping] [--stats stats.json]

Why: BUSCO in protein mode (``busco -m proteins``) scores what a tool predicted without any truth or published annotation, so every tool's
models (miniprot, MetaEuk, Augustus) must become a protein FASTA the same way. Rules (``bm_proteome``):

* one model per gene (the longest CDS, ``gff_models.longest_per_gene``);
* the CDS exons are joined in transcript order (reverse-complemented on the minus strand) and translated from the phase of the first CDS (0 when
  the file gives none, as MetaEuk's); an incomplete last codon is dropped;
* a terminal stop is removed; a model with an INTERNAL stop is cut at it (a frameshifted or read-through model is not a full protein; it can then
  only count as Fragmented), and counted in the statistics;
* models shorter than ``--min-aa`` residues are dropped;
* models of one tool that overlap on the same strand (>= ``--overlap`` of the shorter one's CDS, e.g. two references placed at one locus) are reduced
  to the longest, so that no tool is penalised or favoured with Duplicated BUSCOs by redundancy (``--keep-overlapping`` switches that off).

Output headers: ``>{model id} {contig}:{start}-{end}({strand})``. The statistics (printed, and written with ``--stats``) have the model counts.
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gff_models import _attrs, _open, longest_per_gene, read_models  # noqa: E402

BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AMINO[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
COMPLEMENT = str.maketrans("ACGTRYKMBDHVacgtrykmbdhv", "TGCAYRMKVHDBtgcayrmkvhdb")


def read_genome(path):
    """``{sequence name: upper-case sequence}`` of a FASTA file (plain or .gz); the name is the first word of the header."""
    out, name, parts = {}, None, []
    with _open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        out[name] = "".join(parts).upper()
    return out


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def translate(dna):
    """Standard-code translation; codons with an ambiguous base become X; an incomplete last codon is dropped."""
    return "".join(CODON.get(dna[i:i + 3], "X") for i in range(0, len(dna) - len(dna) % 3, 3))


def first_phases(gff_path):
    """``{(contig, start, end, strand): phase}`` of the CDS lines that give a numeric phase."""
    phases = {}
    with _open(gff_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 8 and f[2] == "CDS" and f[7] in ("0", "1", "2"):
                phases[(f[0], int(f[3]), int(f[4]), f[6])] = int(f[7])
    return phases


def model_dna(genome, model):
    """Spliced CDS of a model in transcript orientation, or None if its contig is not in the genome."""
    seq = genome.get(model.contig)
    if seq is None:
        return None
    exons = sorted(model.exons)
    if model.strand == "-":
        return "".join(revcomp(seq[s - 1:e]) for s, e in reversed(exons))
    return "".join(seq[s - 1:e] for s, e in exons)


def model_protein(genome, model, phases=None):
    """``(protein, status)``; ``status`` is ``ok``, ``internal_stop`` (cut at the first internal stop) or ``missing_contig``. A terminal stop is removed."""
    dna = model_dna(genome, model)
    if dna is None:
        return "", "missing_contig"
    first = sorted(model.exons)[-1] if model.strand == "-" else sorted(model.exons)[0]
    phase = (phases or {}).get((model.contig, first[0], first[1], model.strand), 0)
    protein = translate(dna[phase:])
    stop = protein.find("*")
    if stop == -1:
        return protein, "ok"
    if stop == len(protein) - 1:
        return protein[:-1], "ok"
    return protein[:stop], "internal_stop"


def reduce_overlapping(models, min_overlap=0.5):
    """Keep the longest of the models that overlap on the same strand (CDS bases shared >= ``min_overlap`` of the shorter model's CDS)."""
    def shared(a, b):
        total, i, j = 0, 0, 0
        ea, eb = sorted(a.exons), sorted(b.exons)
        while i < len(ea) and j < len(eb):
            lo, hi = max(ea[i][0], eb[j][0]), min(ea[i][1], eb[j][1])
            if hi >= lo:
                total += hi - lo + 1
            if ea[i][1] < eb[j][1]:
                i += 1
            else:
                j += 1
        return total

    by_strand = {}
    for m in models:
        by_strand.setdefault((m.contig, m.strand), []).append(m)
    kept = []
    for group in by_strand.values():
        group.sort(key=lambda m: (m.start, m.end))
        cluster, reach = [], -1
        for m in group + [None]:
            if m is not None and (not cluster or m.start <= reach):
                cluster.append(m)
                reach = max(reach, m.end)
                continue
            chosen = []
            for cand in sorted(cluster, key=lambda x: (-x.cds_length, x.id)):
                if not any(shared(cand, other) >= min_overlap * min(cand.cds_length, other.cds_length) for other in chosen):
                    chosen.append(cand)
            kept += chosen
            cluster, reach = ([m], m.end) if m is not None else ([], -1)
    return kept


def proteome(genome_path, gff_path, min_aa=30, keep_overlapping=False, min_overlap=0.5):
    """``(records, stats)``: ``records`` = ``[(header, protein)]``."""
    genome = read_genome(genome_path)
    models = list(longest_per_gene(read_models(gff_path)).values())
    n_models = len(models)
    if not keep_overlapping:
        models = reduce_overlapping(models, min_overlap)
    phases = first_phases(gff_path)
    stats = {"models": n_models, "after_overlap_reduction": len(models), "written": 0, "internal_stop": 0, "short": 0, "missing_contig": 0, "residues": 0}
    records = []
    for model in sorted(models, key=lambda m: (m.contig, m.start, m.id)):
        protein, status = model_protein(genome, model, phases)
        if status == "missing_contig":
            stats["missing_contig"] += 1
            continue
        stats["internal_stop"] += status == "internal_stop"
        if len(protein) < min_aa:
            stats["short"] += 1
            continue
        records.append((f"{model.id} {model.contig}:{model.start}-{model.end}({model.strand})", protein))
        stats["written"] += 1
        stats["residues"] += len(protein)
    return records, stats


def write_fasta(records, path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as handle:
        for header, protein in records:
            handle.write(f">{header}\n")
            for i in range(0, len(protein), 60):
                handle.write(protein[i:i + 60] + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("genome"); parser.add_argument("gff"); parser.add_argument("out")
    parser.add_argument("--min-aa", type=int, default=30)
    parser.add_argument("--overlap", type=float, default=0.5)
    parser.add_argument("--keep-overlapping", action="store_true")
    parser.add_argument("--stats", default=None)
    args = parser.parse_args(argv)
    records, stats = proteome(args.genome, args.gff, args.min_aa, args.keep_overlapping, args.overlap)
    write_fasta(records, args.out)
    if args.stats:
        Path(args.stats).write_text(json.dumps(stats, indent=1) + "\n")
    print(f"{stats['written']} proteins written ({stats['models']} gene models; {stats['models'] - stats['after_overlap_reduction']} dropped as overlapping, "
          f"{stats['short']} shorter than {args.min_aa} aa, {stats['internal_stop']} cut at an internal stop, {stats['missing_contig']} on an unknown contig)")
    if stats["models"] and stats["missing_contig"] > 0.5 * stats["models"]:
        sys.exit("most gene models are on contigs that are not in the genome file: wrong genome or sequence names")


if __name__ == "__main__":
    main()
