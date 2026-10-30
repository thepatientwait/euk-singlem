#!/usr/bin/env python3
"""Reduce OrthoDB's big tables to one clade, and build the sequence file of that clade's orthologous groups (OGs).

    orthodb_tables.py subset IN.gz OUT.gz --column N --level-taxid 2759
    orthodb_tables.py join-fasta OG2GENES.gz FASTA.gz OUT.faa --level-taxid 2759 [--allow-truncated]

OrthoDB (data dump, ``odb_data_dump/``, tab-separated, no header lines) names an OG ``<number>at<taxid of its level>``
(BUSCO uses the same kind of id), so the OGs of a clade are recognised by the ``at<taxid>`` suffix in the OG column.

* ``subset`` copies the lines whose ``--column`` is an OG of the level (``OGs`` and ``OG2genes`` have the OG id in column 0).
* ``join-fasta`` writes ``>gene|og`` records for the genes that ``OG2genes`` puts into an OG of the level. The dump's
  sequence file (``og_aa_fasta``) has headers ``>gene<TAB>organism`` and no OG id, so the OG comes from ``OG2genes``
  (OG, gene). Genes are matched on a 64-bit hash of the gene id (kept in sorted numpy arrays, about 12 bytes per gene,
  so tens of millions of genes fit in a few GB); a gene that is in several OGs of the level keeps the first.
  With ``--allow-truncated`` a gzip file that ends early (a ranged download used by the test subset) is read as far
  as it goes and its last, possibly cut, record is dropped.

Everything streams; the input tables are tens of gigabytes.
"""
import argparse
import gzip
import io
import sys
import zlib
from array import array

import numpy as np

BATCH = 200_000


CHUNK = 1 << 22


class open_binary:
    """Context manager over the lines (bytes, newline kept) of a plain or gzipped file.

    The gzip stream is inflated chunk by chunk with zlib, so the complete lines of a file that ends early are still
    delivered; the early end then raises EOFError after the last complete line (the standard gzip reader raises before
    handing over the data it has already inflated). Concatenated gzip members are read as one stream.
    """

    def __init__(self, path):
        self.path = str(path)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def __iter__(self):
        if not self.path.endswith(".gz"):
            with open(self.path, "rb") as handle:
                yield from handle
            return
        inflater, tail, in_member = zlib.decompressobj(31), b"", False
        with open(self.path, "rb") as handle:
            while True:
                chunk = handle.read(CHUNK)
                if not chunk:
                    break
                while chunk:
                    in_member = True
                    data = inflater.decompress(chunk)
                    if inflater.eof:
                        chunk, in_member = inflater.unused_data, False
                        inflater = zlib.decompressobj(31)
                    else:
                        chunk = b""
                    if data:
                        lines = (tail + data).split(b"\n")
                        tail = lines.pop()
                        for line in lines:
                            yield line + b"\n"
        if in_member:   # the last member never reached its end-of-stream marker: the file was cut, drop the partial line
            raise EOFError("compressed file ended before the end-of-stream marker was reached")
        if tail:
            yield tail


def og_suffix(level_taxid):
    return f"at{int(level_taxid)}".encode()


def is_level_og(og, suffix):
    """True for ``<digits>at<level>`` (so ``at27590`` is not ``at2759``)."""
    return og.endswith(suffix) and og[: -len(suffix)].isdigit()


def subset(src, dst, column, level_taxid):
    """Copy the lines whose ``column`` is an OG of ``level_taxid``. Returns (kept, total)."""
    suffix = og_suffix(level_taxid)
    kept = total = 0
    with open_binary(src) as fin, gzip.open(dst, "wb", compresslevel=3) if str(dst).endswith(".gz") else open(dst, "wb") as fout:
        for line in fin:
            total += 1
            fields = line.split(b"\t", column + 1)
            if len(fields) > column and is_level_og(fields[column].rstrip(b"\n"), suffix):
                fout.write(line)
                kept += 1
    if total and not kept:
        raise ValueError(f"no line of {src} has an OG of level {level_taxid} in column {column}: "
                         "is the column number right for this OrthoDB release?")
    return kept, total


def gene_hash(gene):
    return hash(gene)   # 64-bit; randomised per process, so only comparable inside one run (both passes are)


def load_gene_to_og(og2genes, level_taxid):
    """(sorted gene hashes, OG index per hash, OG names) from an OG2genes table.

    Only OGs of ``level_taxid`` are used; a gene in several of them keeps its first OG.
    """
    suffix = og_suffix(level_taxid)
    og_index, og_names = {}, []
    hashes, ogs = array("q"), array("i")
    with open_binary(og2genes) as fin:
        for line in fin:
            og, _, rest = line.partition(b"\t")
            gene = rest.split(b"\t", 1)[0].rstrip(b"\n")
            if not gene or not is_level_og(og, suffix):
                continue
            idx = og_index.get(og)
            if idx is None:
                idx = og_index[og] = len(og_names)
                og_names.append(og.decode())
            hashes.append(gene_hash(gene))
            ogs.append(idx)
    keys, og_of = np.frombuffer(hashes, dtype=np.int64), np.frombuffer(ogs, dtype=np.int32)
    keys, first = np.unique(keys, return_index=True)    # first occurrence of every gene
    return keys, og_of[first], og_names


def fasta_records(path, allow_truncated=False):
    """Yield ``(gene id bytes, sequence bytes)``; headers are ``>gene<TAB or space>organism``.

    A file cut short (``allow_truncated``) ends without error and without its last, possibly incomplete, record.
    """
    gene, chunks = None, []
    truncated = False
    with open_binary(path) as handle:
        try:
            for line in handle:
                if line[:1] == b">":
                    if gene is not None:
                        yield gene, b"".join(chunks)
                    gene = line[1:].split(None, 1)[0] if len(line) > 1 else b""
                    chunks = []
                else:
                    chunks.append(line.strip())
        except (EOFError, zlib.error):
            if not allow_truncated:
                raise
            truncated = True
    if gene is not None and not truncated:
        yield gene, b"".join(chunks)


def join_fasta(og2genes, fasta, dst, level_taxid, allow_truncated=False):
    """Write ``>gene|og`` for the genes of OGs of ``level_taxid``. Returns (records written, records read, OGs used)."""
    keys, og_of, og_names = load_gene_to_og(og2genes, level_taxid)
    written = read = 0
    used = set()
    batch = []

    def flush(out):
        nonlocal written
        if not batch:
            return
        h = np.fromiter((gene_hash(g) for g, _ in batch), dtype=np.int64, count=len(batch))
        pos = np.minimum(np.searchsorted(keys, h), len(keys) - 1) if len(keys) else np.zeros(len(h), dtype=int)
        hit = (keys[pos] == h) if len(keys) else np.zeros(len(h), dtype=bool)
        for (gene, seq), ok, p in zip(batch, hit, pos):
            if not ok:
                continue
            sequence = seq.replace(b"*", b"").replace(b" ", b"")
            if not sequence:
                continue
            idx = int(og_of[p])
            used.add(idx)
            out.write(b">" + gene + b"|" + og_names[idx].encode() + b"\n" + sequence + b"\n")
            written += 1
        batch.clear()

    with open(dst, "wb") as out:
        for record in fasta_records(fasta, allow_truncated):
            read += 1
            batch.append(record)
            if len(batch) >= BATCH:
                flush(out)
        flush(out)
    if read and not written:
        raise ValueError(f"no gene of {fasta} is in an OG of level {level_taxid} in {og2genes}: "
                         "are these files from the same OrthoDB release (the sequence file needs the gene ids of OG2genes)?")
    return written, read, len(used)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    a = sub.add_parser("subset")
    a.add_argument("src"); a.add_argument("dst")
    a.add_argument("--column", type=int, required=True)
    a.add_argument("--level-taxid", type=int, default=2759)
    b = sub.add_parser("join-fasta")
    b.add_argument("og2genes"); b.add_argument("fasta"); b.add_argument("dst")
    b.add_argument("--level-taxid", type=int, default=2759)
    b.add_argument("--allow-truncated", action="store_true")
    args = parser.parse_args(argv)
    if args.command == "subset":
        kept, total = subset(args.src, args.dst, args.column, args.level_taxid)
        print(f"subset: kept {kept:,} of {total:,} lines")
    else:
        written, read, ogs = join_fasta(args.og2genes, args.fasta, args.dst, args.level_taxid, args.allow_truncated)
        print(f"join-fasta: wrote {written:,} of {read:,} sequences, in {ogs:,} OGs of level {args.level_taxid}")


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        sys.exit(str(err))
