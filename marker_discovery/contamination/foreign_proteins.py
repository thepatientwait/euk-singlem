"""
Which proteins of a species table are foreign, from their DIAMOND hits (check.sh).

A protein is foreign if its best hit is in another group at >= MIN_IDENTITY, with >= MIN_RATIO times the bits of its
best hit in its own group (no such hit = 0). Not foreign: proteins that several groups have nearly unchanged, and those
whose only match is a dataset known to hold proteins of this species' group (the contamination is on that side).

2026-12-16, gene trees of 126 broad markers: copies with >= 85% identity and no hit in their own group sit next to the
source 38-53% of the time (genuine genes next to their own group: 52%), at 50-60% identity only 10%. At 70% one species
lost >= 10 broad markers, at 60% five did and at 50% 41.
"""
# imports
# -------
import collections
import csv
import gzip
import itertools
import sys
from pathlib import Path

# constants
# ---------
FOLDER          = Path(__file__).resolve().parent
MIN_IDENTITY    = 70        # %
MIN_RATIO       = 1.15
MIN_LENGTH      = 100       # residues of the protein; of the alignment: MIN_ALIGNED
MIN_ALIGNED     = 80
CONSERVED       = 3         # this many other groups at >= CONSERVED_ID % identity: a slow gene, not a foreign one
CONSERVED_ID    = 85
MIN_SOURCE      = 20        # foreign proteins of a group for a dataset to be known to hold that group


# functions
# ---------

def best_foreign(
    own:        str,
    hits:       list,
    group_of:   dict,
    ) ->        dict:
    """The foreign source of a protein of dataset own, or None; hits are (dataset, identity, aligned, bits)."""

    best = {}           # dataset: (bits, identity)
    for dataset, identity, aligned, bits in hits:
        if dataset != own and aligned >= MIN_ALIGNED and bits > best.get(dataset, (0, 0))[0]:
            best[dataset] = (bits, identity)
    groups = collections.defaultdict(list)
    for dataset, (bits, identity) in best.items():
        groups[group_of[dataset]].append((bits, identity, dataset))
    own_bits = max(groups.pop(group_of[own], [(0, 0, '')]))[0]
    if not groups:
        return None
    source                  = max(groups, key=lambda group: max(groups[group]))
    bits, identity, dataset = max(groups[source])
    conserved = sum(max(hit[1] for hit in found) >= CONSERVED_ID for found in groups.values())
    if identity < MIN_IDENTITY or bits < MIN_RATIO * own_bits or conserved >= CONSERVED:
        return None
    # datasets of the source group that also match: with one only, either side can be the contaminated one
    support = sum(hit[0] > 1.1 * own_bits and hit[1] >= 0.8 * identity for hit in groups[source])
    return {'group': source, 'dataset': dataset, 'support': support}


def drop_reversed(
    found:      dict,
    group_of:   dict,
    ) ->        dict:
    """found ({(dataset, protein): source}) without the proteins whose only match is a dataset known to hold proteins of
    their own group."""

    held = collections.Counter((dataset, source['group']) for (dataset, _), source in found.items()
                               if source['support'] >= 2)
    kept = {}
    for (dataset, protein), source in found.items():
        theirs = held[source['dataset'], group_of[dataset]]
        if source['support'] < 2 and theirs >= MIN_SOURCE and theirs > 2 * held[dataset, source['group']]:
            continue
        kept[dataset, protein] = source
    return kept


def main():
    table, work = sys.argv[1:]
    with open(FOLDER / 'datasets.tsv') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    group_of, names = {row['dataset']: row['group'] for row in rows}, {row['dataset']: row['name'] for row in rows}
    with open(table) as handle:
        species = [row['id'] for row in csv.DictReader(handle, delimiter='\t')]
    with open(f'{work}/query.faa') as handle:
        proteins = collections.Counter(line[1:].split('|')[0] for line in handle if line[0] == '>')
    missing = [dataset for dataset in species if not proteins[dataset]]
    assert not missing, f'no sequences (add them to datasets.tsv?): {missing}'

    found = {}
    with gzip.open(f'{work}/hits.tsv.gz', 'rt') as handle:
        for query, lines in itertools.groupby((line.split('\t') for line in handle), key=lambda line: line[0]):
            lines           = list(lines)
            own, protein    = query.split('|', 1)
            if int(lines[0][4]) >= MIN_LENGTH:
                source = best_foreign(own, [(line[1].split('|')[0], float(line[2]), int(line[3]), float(line[5]))
                                            for line in lines], group_of)
                if source:
                    found[own, protein] = source
    found = drop_reversed(found, group_of)

    with gzip.open(FOLDER / 'foreign_proteins.txt.gz', 'wt') as handle:
        handle.writelines(f'{protein}\n' for _, protein in sorted(found))
    per_species = collections.defaultdict(list)
    for (dataset, _), source in found.items():
        per_species[dataset].append(source)
    with open(FOLDER / 'summary.tsv', 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['id', 'name', 'group', 'proteins', 'foreign', 'foreign_pct', 'sources', 'datasets'])
        for dataset in sorted(species, key=lambda d: -len(per_species[d]) / proteins[d]):
            sources = per_species[dataset]
            top     = [collections.Counter(values).most_common(3) for values in
                       ([s['group'] for s in sources], [names[s['dataset']] for s in sources])]
            writer.writerow([dataset, names[dataset], group_of[dataset], proteins[dataset], len(sources),
                             round(100 * len(sources) / proteins[dataset], 2),
                             *('; '.join(f'{name} {n}' for name, n in counts) for counts in top)])
    print(f'{len(found)} of {sum(proteins.values())} proteins are foreign')


if __name__ == '__main__':
    main()
