#!/usr/bin/env python3
"""Candidate marker OGs from OrthoDB's own tables, before any of our genomes is looked at.

    og_candidates.py stats OG2GENES.gz LEVEL2SPECIES.gz clades.tsv OUT.tsv
    og_candidates.py select OUT.tsv candidates.tsv --min-presence 0.8 --min-single 0.8 --per-clade 400 --min-species 10
    og_candidates.py references candidates.tsv OGFASTA LEVEL2SPECIES.gz clades.tsv refs.faa --per-clade 2 --max-per-og 8
    og_candidates.py split refs.faa candidates.tsv OUTDIR --refset fungi=Eukaryota,Fungi --refset alga=Eukaryota,Chlorophyta

* ``stats``: for every OG, in each clade (``clades.tsv``: ``name<TAB>taxid``), how many species have it
  (``<clade>_present``) and in how many of those it is single-copy (``<clade>_single``). One streaming pass over the
  eukaryote ``OG2genes`` table, which is grouped by OG. A species belongs to a clade when the clade's tax id is in its
  list of levels in ``level2species``.
* ``select``: keep OGs that are widespread and single-copy *within a clade*: presence >= ``--min-presence`` of the
  clade's species, single-copy in >= ``--min-single`` of those, best ``--per-clade`` by presence x single-copy share.
  Within the whole of Eukaryota almost nothing is universal (3 of 1.28 million OGs are in half of the species), so
  markers are found per clade; the greedy selector (select_markers.py) later chooses among them using our own genomes.
* ``references``: a few protein sequences per candidate OG (``--per-clade`` from each clade, at most ``--max-per-og``)
  to search the genomes with.
"""
import argparse
import csv
import gzip
import io
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from orthodb_tables import open_binary  # noqa: E402


def read_clades(path):
    """``[(name, taxid)]`` from a two-column TSV (comment lines start with #)."""
    clades = []
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) >= 2 and not row[0].startswith("#"):
                clades.append((row[0], row[1].strip()))
    return clades


def organism_clades(level2species, clades, top_level="2759"):
    """``({organism: tuple of clade indices}, [species per clade])`` for the organisms under ``top_level``."""
    taxid_to_index = defaultdict(list)
    for i, (_, taxid) in enumerate(clades):
        taxid_to_index[taxid].append(i)
    members, sizes = {}, [0] * len(clades)
    with open_binary(level2species) as handle:
        for line in handle:
            fields = line.decode().rstrip("\n").split("\t")
            if len(fields) < 4 or fields[0] != top_level:
                continue
            levels = fields[3].strip("{}").split(",")
            idx = tuple(sorted({i for lv in levels for i in taxid_to_index.get(lv, ())}))
            members[fields[1]] = idx
            for i in idx:
                sizes[i] += 1
    return members, sizes


def og_stats(og2genes, members, n_clades):
    """Yield ``(og, [present per clade], [single per clade], species_total)`` for each OG block of the table."""
    done, current, counts = set(), None, Counter()

    def finish():
        present, single = [0] * n_clades, [0] * n_clades
        for organism, n in counts.items():
            for i in members.get(organism.decode(), ()):
                present[i] += 1
                if n == 1:
                    single[i] += 1
        return current.decode(), present, single, len(counts)

    with open_binary(og2genes) as handle:
        for line in handle:
            og, _, rest = line.partition(b"\t")
            if og != current:
                if current is not None:
                    yield finish()
                    done.add(current)
                if og in done:
                    raise ValueError(f"{og.decode()} appears in two separate blocks: the table must be grouped by OG")
                current, counts = og, Counter()
            counts[rest.split(b":", 1)[0]] += 1
    if current is not None:
        yield finish()


def write_stats(og2genes, level2species, clades_path, out):
    clades = read_clades(clades_path)
    members, sizes = organism_clades(level2species, clades)
    n = 0
    with open(out, "w", encoding="utf-8") as handle:
        header = ["og", "species"] + [f"{name}_{kind}" for name, _ in clades for kind in ("present", "single")]
        handle.write("\t".join(header) + "\n")
        handle.write("#clade_size\t" + "\t".join(f"{s}\t{s}" for s in sizes) + "\n")
        for og, present, single, total in og_stats(og2genes, members, len(clades)):
            handle.write(og + "\t" + str(total) + "\t" + "\t".join(f"{p}\t{s}" for p, s in zip(present, single)) + "\n")
            n += 1
    return n, clades, sizes


def read_stats(path):
    """``(clade names, sizes, rows)``; a row is ``(og, species, [present], [single])``."""
    with open(path, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        names = [h[: -len("_present")] for h in header[2::2]]
        sizes = [int(x) for x in handle.readline().rstrip("\n").split("\t")[1::2]]
        rows = []
        for line in handle:
            f = line.rstrip("\n").split("\t")
            rows.append((f[0], int(f[1]), [int(x) for x in f[2::2]], [int(x) for x in f[3::2]]))
    return names, sizes, rows


def select_candidates(names, sizes, rows, min_presence=0.8, min_single=0.8, per_clade=400, min_species=10):
    """``{og: [clades it was chosen for]}`` (best ``per_clade`` OGs of each clade that pass the thresholds)."""
    chosen = defaultdict(list)
    for c, name in enumerate(names):
        if sizes[c] < min_species:
            continue
        scored = []
        for og, _, present, single in rows:
            if present[c] < min_presence * sizes[c] or present[c] == 0:
                continue
            single_share = single[c] / present[c]
            if single_share >= min_single:
                scored.append((-(present[c] / sizes[c]) * single_share, og))
        for _, og in sorted(scored)[:per_clade]:
            chosen[og].append(name)
    return dict(chosen)


def write_candidates(path, chosen, names, sizes, rows):
    by_og = {r[0]: r for r in rows}
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("og\tclades\tspecies\t" + "\t".join(f"{n}_presence\t{n}_single_share" for n in names) + "\n")
        for og in sorted(chosen):
            _, species, present, single = by_og[og]
            cells = []
            for c in range(len(names)):
                cells += [f"{present[c] / sizes[c]:.3f}" if sizes[c] else "0", f"{single[c] / present[c]:.3f}" if present[c] else "0"]
            handle.write(f"{og}\t{','.join(chosen[og])}\t{species}\t" + "\t".join(cells) + "\n")


def reference_sequences(candidates, og_fasta, members, n_clades, per_clade=2, max_per_og=8):
    """Yield ``(header, sequence)`` for a few sequences of each candidate OG, spread over the clades.

    ``og_fasta``: ``>gene|og`` records (output of ``orthodb_tables.py join-fasta``); the organism is the part of the gene
    id before ``:``. Sequences are taken first-come per clade (``per_clade`` each), then topped up round-robin.
    """
    wanted = set(candidates)
    kept = defaultdict(lambda: defaultdict(list))      # og -> clade index (-1 = none) -> [(header, seq)]
    header, chunks = None, []

    def take():
        if header is None:
            return
        gene, _, og = header.rpartition("|")
        if og not in wanted:
            return
        organism = gene.split(":", 1)[0]
        for c in members.get(organism, ()) or (-1,):
            if len(kept[og][c]) < per_clade:
                kept[og][c].append((header, "".join(chunks)))
                return

    with open_binary(og_fasta) as handle:
        for raw in handle:
            line = raw.decode().rstrip("\n")
            if line.startswith(">"):
                take()
                header, chunks = line[1:], []
            else:
                chunks.append(line.strip())
        take()
    for og in sorted(kept):
        picked, seen = [], set()
        pools = [list(v) for _, v in sorted(kept[og].items())]
        while pools and len(picked) < max_per_og:
            for pool in list(pools):
                if not pool:
                    pools.remove(pool)
                    continue
                item = pool.pop(0)
                if item[0] not in seen and len(picked) < max_per_og:
                    seen.add(item[0])
                    picked.append(item)
        yield from picked


def split_refsets(refs_fasta, candidates, refsets, out_dir):
    """Write ``<out_dir>/<refset>.faa`` with the reference sequences of the OGs that were chosen for any clade of the refset.

    ``refsets``: ``{refset name: [clade names]}``. Returns ``{refset: (OGs, sequences)}``.
    """
    og_clades = {}
    with open(candidates, encoding="utf-8") as handle:
        next(handle)
        for line in handle:
            f = line.rstrip("\n").split("\t")
            og_clades[f[0]] = set(f[1].split(","))
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    wanted = {name: {og for og, cl in og_clades.items() if cl & set(clades)} for name, clades in refsets.items()}
    handles = {name: open(out_dir / f"{name}.faa", "w", encoding="utf-8") for name in refsets}
    counts = {name: [len(wanted[name]), 0] for name in refsets}
    try:
        keep, header = [], None
        with open_binary(refs_fasta) as handle:
            for raw in handle:
                line = raw.decode()
                if line.startswith(">"):
                    og = line[1:].strip().rpartition("|")[2]
                    keep = [n for n in refsets if og in wanted[n]]
                    for n in keep:
                        counts[n][1] += 1
                for n in keep:
                    handles[n].write(line)
    finally:
        for h in handles.values():
            h.close()
    return {n: tuple(v) for n, v in counts.items()}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    a = sub.add_parser("stats")
    a.add_argument("og2genes"); a.add_argument("level2species"); a.add_argument("clades"); a.add_argument("out")
    b = sub.add_parser("select")
    b.add_argument("stats"); b.add_argument("out")
    b.add_argument("--min-presence", type=float, default=0.8)
    b.add_argument("--min-single", type=float, default=0.8)
    b.add_argument("--per-clade", type=int, default=400)
    b.add_argument("--min-species", type=int, default=10)
    c = sub.add_parser("references")
    c.add_argument("candidates"); c.add_argument("og_fasta"); c.add_argument("level2species"); c.add_argument("clades"); c.add_argument("out")
    c.add_argument("--per-clade", type=int, default=2)
    c.add_argument("--max-per-og", type=int, default=8)
    d = sub.add_parser("split")
    d.add_argument("refs"); d.add_argument("candidates"); d.add_argument("out_dir")
    d.add_argument("--refset", action="append", required=True, help="NAME=clade1,clade2 (repeat)")
    args = parser.parse_args(argv)
    if args.command == "stats":
        n, clades, sizes = write_stats(args.og2genes, args.level2species, args.clades, args.out)
        print(f"stats: {n:,} OGs; clade sizes " + ", ".join(f"{c[0]}={s}" for c, s in zip(clades, sizes)))
    elif args.command == "select":
        names, sizes, rows = read_stats(args.stats)
        chosen = select_candidates(names, sizes, rows, args.min_presence, args.min_single, args.per_clade, args.min_species)
        write_candidates(args.out, chosen, names, sizes, rows)
        per = Counter(c for v in chosen.values() for c in v)
        print(f"select: {len(chosen):,} candidate OGs; per clade {dict(per)}")
    elif args.command == "split":
        refsets = {a.split("=", 1)[0]: a.split("=", 1)[1].split(",") for a in args.refset}
        counts = split_refsets(args.refs, args.candidates, refsets, args.out_dir)
        print("split: " + ", ".join(f"{n}: {o} OGs, {q} sequences" for n, (o, q) in counts.items()))
    else:
        clades = read_clades(args.clades)
        members, _ = organism_clades(args.level2species, clades)
        with open(args.candidates, encoding="utf-8") as handle:
            candidates = [line.split("\t", 1)[0] for line in handle][1:]
        n = 0
        with open(args.out, "w", encoding="utf-8") as out:
            for header, seq in reference_sequences(candidates, args.og_fasta, members, len(clades), args.per_clade, args.max_per_og):
                out.write(f">{header}\n{seq}\n")
                n += 1
        print(f"references: {n:,} sequences for {len(candidates):,} OGs")


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        sys.exit(str(err))
