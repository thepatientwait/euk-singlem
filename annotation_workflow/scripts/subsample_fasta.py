#!/usr/bin/env python3
"""Every k-th record of a FASTA file so that about N records remain (evenly spread, reproducible).

    subsample_fasta.py IN.faa OUT.faa N

Used by the cost-scaling runs of the annotator benchmark (a tool's CPU time against the number of reference proteins). N at or above the number of records copies
the file. Prints the number of records written.
"""
import sys


def subsample(src, dst, n):
    records, current = [], []
    with open(src, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">") and current:
                records.append(current)
                current = []
            current.append(line)
    if current:
        records.append(current)
    total = len(records)
    keep = records if n >= total else [records[i] for i in range(total) if (i * n) // total != ((i + 1) * n) // total]
    with open(dst, "w", encoding="utf-8") as handle:
        for rec in keep:
            handle.writelines(rec)
    return len(keep)


if __name__ == "__main__":
    print(subsample(sys.argv[1], sys.argv[2], int(sys.argv[3])))
