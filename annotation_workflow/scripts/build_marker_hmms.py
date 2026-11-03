#!/usr/bin/env python3
"""Profile HMMs (and a gene-name table) for the exported OrthoDB markers.

    build_marker_hmms.py MARKERS.txt SEQUENCES.faa OGS.tab.gz OUTDIR [--min-seqs 5] [--threads 4]

The metapackage workflow builds GraftM / SingleM packages from one HMM per marker (the BUSCO lineage ships them) and numbers the
SingleM windows in HMM match columns. For OrthoDB markers there is no shipped HMM, so one is made per OG here: the OG's reference
proteins (``SEQUENCES.faa``, records named ``<gene>|<og>``) are aligned with MAFFT and ``hmmbuild`` makes the profile.

OUTDIR/hmms/<og>.hmm        one profile per marker with at least ``--min-seqs`` sequences (the others are listed in skipped.tsv);
OUTDIR/gene_names.tsv       ``og<TAB>name<TAB>url`` from OrthoDB's OG table (the format of BUSCO's links_to_ODB12.txt), for every
                            marker that has an HMM.
Markers without an HMM must not be used downstream: ``OUTDIR/markers_with_hmm.txt`` is the list to hand to the aggregation.
"""
import argparse
import gzip
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def read_markers(path):
    return [l.split("\t")[0].strip() for l in Path(path).read_text().splitlines() if l.strip() and not l.startswith("#")]


def group_sequences(fasta, wanted):
    """``{og: [(header, sequence)]}`` for the OGs in ``wanted`` (headers ``<gene>|<og>``)."""
    wanted = set(wanted)
    groups, header, chunks = {}, None, []

    def take():
        if header is not None:
            og = header.rpartition("|")[2]
            if og in wanted:
                groups.setdefault(og, []).append((header, "".join(chunks)))

    with open(fasta, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                take()
                header, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
        take()
    return groups


def og_names(path, wanted):
    """``{og: name}`` from OrthoDB's ``OGs`` table (columns: OG id, level tax id, name)."""
    wanted, names = set(wanted), {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if f[0] in wanted:
                names[f[0]] = f[2] if len(f) > 2 else f[0]
                if len(names) == len(wanted):
                    break
    return names


def build_one(og, records, outdir, mafft="mafft", hmmbuild="hmmbuild"):
    """Align and build ``outdir/hmms/<og>.hmm``; returns an error message or None."""
    with tempfile.TemporaryDirectory() as tmp:
        fasta, aln = Path(tmp) / "seqs.faa", Path(tmp) / "aln.faa"
        fasta.write_text("".join(f">{h}\n{s.replace('*', '')}\n" for h, s in records))
        with open(aln, "w") as out:
            r = subprocess.run([mafft, "--auto", "--quiet", str(fasta)], stdout=out, stderr=subprocess.PIPE, text=True)
        if r.returncode != 0 or aln.stat().st_size == 0:
            return f"mafft failed: {r.stderr[-200:]}"
        hmm = Path(outdir) / "hmms" / f"{og}.hmm"
        r = subprocess.run([hmmbuild, "--amino", "-n", og, "--cpu", "1", str(hmm), str(aln)], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if r.returncode != 0 or not hmm.exists():
            return f"hmmbuild failed: {r.stderr[-200:]}"
    return None


def run(markers, sequences, ogs_table, outdir, min_seqs=5, threads=4, mafft="mafft", hmmbuild="hmmbuild"):
    outdir = Path(outdir)
    (outdir / "hmms").mkdir(parents=True, exist_ok=True)
    groups = group_sequences(sequences, markers)
    todo = [m for m in markers if len(groups.get(m, [])) >= min_seqs]
    skipped = [(m, len(groups.get(m, [])), "too few sequences") for m in markers if len(groups.get(m, [])) < min_seqs]
    with ThreadPoolExecutor(max(1, threads)) as pool:
        errors = list(pool.map(lambda m: build_one(m, groups[m], outdir, mafft, hmmbuild), todo))
    built = []
    for m, err in zip(todo, errors):
        if err:
            skipped.append((m, len(groups[m]), err))
        else:
            built.append(m)
    names = og_names(ogs_table, built)
    with open(outdir / "gene_names.tsv", "w", encoding="utf-8") as h:
        h.writelines(f"{m}\t{names.get(m, m)}\thttps://www.orthodb.org/?query={m}\n" for m in built)
    (outdir / "markers_with_hmm.txt").write_text("".join(f"{m}\n" for m in built))
    with open(outdir / "skipped.tsv", "w", encoding="utf-8") as h:
        h.write("marker\tsequences\treason\n")
        h.writelines(f"{m}\t{n}\t{why}\n" for m, n, why in skipped)
    return built, skipped


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("markers"); parser.add_argument("sequences"); parser.add_argument("ogs"); parser.add_argument("outdir")
    parser.add_argument("--min-seqs", type=int, default=5)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--mafft", default="mafft"); parser.add_argument("--hmmbuild", default="hmmbuild")
    args = parser.parse_args(argv)
    built, skipped = run(read_markers(args.markers), args.sequences, args.ogs, args.outdir, args.min_seqs, args.threads, args.mafft, args.hmmbuild)
    print(f"{len(built)} HMMs built, {len(skipped)} markers skipped (see skipped.tsv)")
    return 0 if built else 1


if __name__ == "__main__":
    sys.exit(main())
