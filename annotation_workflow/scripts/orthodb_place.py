#!/usr/bin/env python3
"""Find the genes of reference OGs in one genome (miniprot) and write the result like a BUSCO run.

    orthodb_place.py GENOME.fasta[.gz] REFS.faa OUTDIR [--threads N] [--min-coverage 0.8] [--min-fragment 0.3]

REFS.faa has a few protein sequences per OG, named ``<gene>|<og>`` (``og_candidates.py references``). miniprot aligns them
to the genome (spliced, so introns are found); the hits of one OG are grouped into loci and each OG is called, as BUSCO
does:

* ``Complete``    exactly one locus is covered by >= ``--min-coverage`` of a reference protein;
* ``Duplicated``  two or more such loci;
* ``Fragmented``  the best locus covers >= ``--min-fragment`` but less than ``--min-coverage``;
* ``Missing``     otherwise.

OUTDIR/run_orthodb/ then holds what BUSCO's condensed run directory holds (see metapackage_workflow/scripts/busco_run.py):
``full_table.tsv`` (same columns), ``proteins.faa.gz`` and ``models.gff.gz``, so everything downstream that reads BUSCO runs
(aggregation, intron survey, marker CDS, tree) reads this too. ``summary.json`` has the counts. The genome index is never
written to disk (miniprot builds it in memory), and the whole run happens in a scratch folder.
"""
import argparse
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

LOCUS_OVERLAP = 0.5       # hits on the same contig overlapping by more than this fraction of the shorter one are one locus
TABLE_HEADER = ("# OrthoDB marker set (miniprot against reference OG proteins)\n"
                "# The reference sequences are named <gene>|<og>; columns as in a BUSCO full_table.tsv\n"
                "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tOrthoDB url\tDescription\n")


def fasta_lengths(path):
    """``{name: length}`` of a protein FASTA (name = first word of the header)."""
    lengths, name = {}, None
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name is not None:
                lengths[name] += len(line.strip())
    return lengths


def og_of(name):
    return name.rpartition("|")[2]


def parse_miniprot(lines):
    """Alignments of a miniprot ``--gff --trans`` run.

    Each alignment is ``{id, contig, start, end, strand, score, identity, positive, target, tstart, tend, exons, protein,
    irregular, mrna_line, cds_lines}``; ``protein`` is the translated alignment (the ``##STA`` line before it).
    """
    hits, current, protein = [], None, None
    for raw in lines:
        line = raw.rstrip("\n")
        if line.startswith("##STA"):
            protein = line.split("\t", 1)[1] if "\t" in line else ""
            continue
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        feature = parts[2]
        attrs = dict(kv.split("=", 1) for kv in parts[8].split(";") if "=" in kv)
        if feature == "mRNA":
            target = attrs.get("Target", "").split()
            current = {
                "id": attrs.get("ID", ""), "contig": parts[0], "start": int(parts[3]), "end": int(parts[4]),
                "strand": parts[6], "score": int(float(parts[5])), "identity": float(attrs.get("Identity", 0) or 0),
                "positive": float(attrs.get("Positive", 0) or 0), "target": target[0] if target else "",
                "tstart": int(target[1]) if len(target) > 2 else 0, "tend": int(target[2]) if len(target) > 2 else 0,
                "exons": [], "protein": protein or "", "irregular": False, "mrna_line": line, "cds_lines": []}
            protein = None
            hits.append(current)
        elif feature == "CDS" and current is not None and attrs.get("Parent") == current["id"]:
            current["exons"].append((int(parts[3]), int(parts[4])))
            current["cds_lines"].append(line)
            if "Frameshift" in attrs or "StopCodon" in attrs:
                current["irregular"] = True
    return hits


def _overlap(a, b):
    if a["contig"] != b["contig"]:
        return 0.0
    inter = min(a["end"], b["end"]) - max(a["start"], b["start"]) + 1
    shorter = min(a["end"] - a["start"], b["end"] - b["start"]) + 1
    return max(0.0, inter) / shorter if shorter > 0 else 0.0


def call_markers(hits, ref_lengths, ogs, min_coverage=0.8, min_fragment=0.3):
    """One result per OG: ``{og: {"status", "loci": [hit, ...]}}`` for every OG in ``ogs`` (the others are not searched).

    ``loci`` are the best hit of each locus, best first; for Complete / Duplicated only the loci that reach
    ``min_coverage``, for Fragmented the best one.
    """
    per_og = defaultdict(list)
    for hit in hits:
        ln = ref_lengths.get(hit["target"])
        if not ln:
            continue
        hit["coverage"] = (hit["tend"] - hit["tstart"] + 1) / ln
        per_og[og_of(hit["target"])].append(hit)
    result = {}
    for og in ogs:
        loci = []
        for hit in sorted(per_og.get(og, []), key=lambda h: (-h["score"], h["contig"], h["start"])):
            if not any(_overlap(hit, kept) > LOCUS_OVERLAP for kept in loci):
                loci.append(hit)
        good = [h for h in loci if h["coverage"] >= min_coverage]
        if len(good) >= 2:
            result[og] = {"status": "Duplicated", "loci": good}
        elif len(good) == 1:
            result[og] = {"status": "Complete", "loci": good}
        elif loci and loci[0]["coverage"] >= min_fragment:
            result[og] = {"status": "Fragmented", "loci": loci[:1]}
        else:
            result[og] = {"status": "Missing", "loci": []}
    return result


def _gff_with_og_target(hit, og, suffix):
    """GFF lines of a hit with ``Target=<og>_<id> start end`` (so the condensed models are filed under the OG)."""
    new = f"Target={og}_{suffix} {hit['tstart']} {hit['tend']}"
    return [re.sub(r"Target=[^;]*", new, line) for line in [hit["mrna_line"]] + hit["cds_lines"]]


def write_run(called, run_dir):
    """Write ``full_table.tsv``, ``models.gff.gz``, ``proteins.faa.gz`` to ``run_dir``; returns the status counts."""
    run_dir = Path(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    counts = defaultdict(int)
    with open(run_dir / "full_table.tsv", "w") as table, gzip.open(run_dir / "models.gff.gz", "wt") as gff, \
            gzip.open(run_dir / "proteins.faa.gz", "wt") as faa:
        table.write(TABLE_HEADER)
        for og in sorted(called):
            status, loci = called[og]["status"], called[og]["loci"]
            counts[status] += 1
            if not loci:
                table.write(f"{og}\t{status}\n")
                continue
            for hit in loci:
                begin, finish = (hit["start"], hit["end"]) if hit["strand"] == "+" else (hit["end"], hit["start"])
                length = hit["tend"] - hit["tstart"] + 1
                table.write(f"{og}\t{status}\t{hit['contig']}\t{begin}\t{finish}\t{hit['strand']}\t{hit['score']}\t{length}\t\t\n")
                suffix = hit["id"]
                for line in _gff_with_og_target(hit, og, suffix):
                    gff.write(line + "\n")
                if hit["protein"]:
                    faa.write(f">{og}_{suffix}|{hit['contig']}:{min(hit['start'], hit['end'])}-{max(hit['start'], hit['end'])}|{hit['strand']}\n"
                              f"{hit['protein']}\n")
    return dict(counts)


def place(genome, refs, outdir, threads=4, min_coverage=0.8, min_fragment=0.3, miniprot="miniprot", extra_args=()):
    """Run miniprot and write the run directory ``outdir/run_orthodb``. Returns the status counts."""
    genome, refs, outdir = Path(genome), Path(refs), Path(outdir)
    lengths = fasta_lengths(refs)
    ogs = sorted({og_of(n) for n in lengths})
    scratch = Path(tempfile.mkdtemp(prefix="orthodb_place_"))
    try:
        fasta = genome
        if str(genome).endswith(".gz"):
            fasta = scratch / "genome.fa"
            with gzip.open(genome, "rb") as src, open(fasta, "wb") as dst:
                shutil.copyfileobj(src, dst, 1 << 22)
        out = scratch / "miniprot.gff"
        with open(out, "w") as handle:
            result = subprocess.run([miniprot, "-t", str(threads), *extra_args, "--gff", "--trans", str(fasta), str(refs)],
                                    stdout=handle, stderr=subprocess.PIPE, text=True)
        if result.returncode != 0:
            raise RuntimeError(f"miniprot failed ({result.returncode}): {result.stderr[-500:]}")
        with open(out) as handle:
            hits = parse_miniprot(handle)
        called = call_markers(hits, lengths, ogs, min_coverage, min_fragment)
        run_dir = scratch / "result" / "run_orthodb"
        counts = write_run(called, run_dir)
        (run_dir.parent / "summary.json").write_text(json.dumps({
            "markers_searched": len(ogs), "references": len(lengths), "alignments": len(hits), "min_coverage": min_coverage,
            "min_fragment": min_fragment, **{k.lower(): v for k, v in counts.items()}}, indent=1))
        if outdir.exists():
            shutil.rmtree(outdir)
        outdir.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(run_dir.parent), str(outdir))
        return counts
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("genome"); parser.add_argument("refs"); parser.add_argument("outdir")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--min-coverage", type=float, default=0.8)
    parser.add_argument("--min-fragment", type=float, default=0.3)
    parser.add_argument("--miniprot", default="miniprot")
    parser.add_argument("--miniprot-args", default="", help='extra miniprot options, e.g. "-k 5 -M 0" (more sensitive, slower)')
    args = parser.parse_args(argv)
    counts = place(args.genome, args.refs, args.outdir, args.threads, args.min_coverage, args.min_fragment, args.miniprot,
                   tuple(args.miniprot_args.split()))
    print(counts)


if __name__ == "__main__":
    try:
        main()
    except (RuntimeError, OSError) as err:
        sys.exit(str(err))
