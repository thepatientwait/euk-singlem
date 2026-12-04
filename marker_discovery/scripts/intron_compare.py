#!/usr/bin/env python3
"""Compare the introns miniprot and MetaEuk call for the same marker genes of one genome.

Reads a miniprot GFF (BUSCO's models.gff) and a native MetaEuk GFF (easy-predict's .gff; BUSCO's kept
models.gff.gz has only gene lines). Every miniprot intron is classed as matched (both ends within --tol of a
MetaEuk intron), outside (beyond the MetaEuk model's extent) or missed (inside it, no intron called).

    intron_compare.py miniprot.gff[.gz] metaeuk.gff
"""

import argparse
import collections
import gzip
import re


def read_models(path, min_intron=20):
    """{marker id: [(contig, start, end, frozenset of (intron start, intron end))]}; works for both tools."""
    opener = gzip.open if str(path).endswith('gz') else open
    models, exons = {}, collections.defaultdict(list)
    with opener(path, 'rt') as handle:
        for line in handle:
            f = line.rstrip('\n').split('\t')
            if len(f) < 9:
                continue
            attrs = f[8]
            if f[2] == 'mRNA':
                # MetaEuk names the model in TCS_ID (suffix _mRNA); miniprot in ID
                key = re.search(r'TCS_ID=([^;]+)_mRNA', attrs) or re.search(r'ID=([^;]+)', attrs)
                target = re.search(r'Target(?:_ID)?=(\d+at\d+)', attrs)
                if target:
                    models[key.group(1)] = (f[0], target.group(1))
            elif f[2] == 'CDS':
                parent = re.sub(r'_exon_\d+$', '', re.search(r'Parent=([^;]+)', attrs).group(1))
                exons[parent].append((int(f[3]), int(f[4])))
    by_marker = collections.defaultdict(list)
    for key, (contig, marker) in models.items():
        e = sorted(exons[key])
        if e:
            # gaps under min_intron are frameshifts, not introns
            introns = frozenset((a[1] + 1, b[0] - 1) for a, b in zip(e, e[1:]) if b[0] - a[1] - 1 >= min_intron)
            by_marker[marker].append((contig, e[0][0], e[-1][1], introns))
    return by_marker


def compare(miniprot, metaeuk, tol=15):
    """Counter of miniprot introns by class, plus 'metaeuk_only' for MetaEuk introns miniprot lacks."""
    close = lambda x, y: abs(x[0] - y[0]) <= tol and abs(x[1] - y[1]) <= tol
    count = collections.Counter()
    for marker, mp_models in miniprot.items():
        for contig, start, end, mp_introns in mp_models:
            for c2, s2, e2, me_introns in metaeuk.get(marker, []):
                if c2 != contig or s2 > end or start > e2:
                    continue
                for intron in mp_introns:
                    if any(close(intron, other) for other in me_introns):
                        count['matched'] += 1
                    elif intron[1] < s2 or intron[0] > e2:
                        count['outside'] += 1
                    else:
                        count['missed'] += 1
                count['metaeuk_only'] += sum(not any(close(i, o) for o in mp_introns) for i in me_introns)
    return count


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('miniprot')
    parser.add_argument('metaeuk')
    parser.add_argument('--tol', type=int, default=15)
    args = parser.parse_args()
    for name, n in sorted(compare(read_models(args.miniprot), read_models(args.metaeuk), args.tol).items()):
        print(f'{name}\t{n}')
