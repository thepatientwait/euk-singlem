"""
Would reads of other genes be taken for a marker? Proteins are cut into read-sized pieces and searched against the
markers' members; a piece goes to its best hit in another dataset than its own, if that has >= MIN_BITS.

Pieces of the members show how many reads a marker should get (true). Wrong pieces come from
    paralog     clustered genes outside the marker, in species that have it
    outside     the same in species that lack it (also orthologs that OrthoFinder put elsewhere)
    prokaryote  one species per bacterial and archaeal genus
The proteins they come from are then added as decoys, and the *_left columns are what still goes to the marker.
Proteins left out as foreign are only counted (foreign): as decoys they would catch the reads of their true source.
"""
# imports
# -------
import collections
import csv
import itertools
import os
import subprocess
from pathlib import Path

from homology_lib import orthofinder_groups
from marker_lib import safe


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
ORTHOGROUPS     = snakemake.input['orthogroups']
MARKERS         = snakemake.input['markers']
PROTEOMES       = snakemake.input['proteomes']
FOREIGN         = snakemake.input['foreign']
ORTHODB         = snakemake.input['orthodb']
DATASETS        = snakemake.input['datasets']
DIAMOND         = snakemake.params['diamond']
PIECE           = snakemake.params['piece']
MIN_BITS        = snakemake.params['min_bits']
THREADS         = snakemake.threads
OUT             = snakemake.output['mis_hits']
DECOYS          = snakemake.output['decoys']

# constants
# ---------
WORK            = Path(f'{OUT}.work')
# awk: the proteins of the listed organisms, out of OrthoDB's sequence file
PICK_PROKARYOTES = '''NR == FNR {wanted[$1]; next}
    /^>/ {id = substr($1, 2); split(id, part, ":"); on = part[1] in wanted
          if (on) print ">prokaryote|" part[1] "|-|" id; next} on'''
WRONG           = ('paralog', 'outside', 'prokaryote', 'foreign')


# functions
# ---------

def read_fasta(path: str):
    """(name, sequence) of each protein."""
    name, parts = None, []
    with open(path) as handle:
        for line in handle:
            if line[0] == '>':
                if name:
                    yield name, ''.join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip().replace('*', ''))
    if name:
        yield name, ''.join(parts)


def diamond(query: str, database: Path, out: Path, *options):
    subprocess.run([DIAMOND, 'blastp', '-q', query, '-d', database, '-o', out, '-p', str(THREADS), '--sensitive',
                    '--quiet', *options], check=True)


def make_database(proteins: list, path: Path):
    """Database of (id, sequence); ids are '<kind>|<dataset>|<marker or ->|<protein>'."""
    with open(f'{path}.faa', 'w') as handle:
        handle.writelines(f'>{name}\n{sequence}\n' for name, sequence in proteins)
    subprocess.run([DIAMOND, 'makedb', '--in', f'{path}.faa', '-d', path, '-p', str(THREADS), '--quiet'], check=True)


def lookalikes(command: str, database: Path) -> list:
    """The whole proteins in a shell command's output that resemble a marker at all."""
    out = WORK / 'lookalikes.tsv'
    subprocess.run(f'set -o pipefail; {command} | {DIAMOND} blastp -d {database} -o {out} -p {THREADS} --sensitive '
                   '--quiet -k 1 --evalue 1e-3 --outfmt 6 qseqid full_qseq', shell=True, check=True, executable='/bin/bash')
    with open(out) as handle:
        return [tuple(line.rstrip('\n').split('\t')) for line in handle]


def assign(proteins: list, database: Path) -> dict:
    """{protein id: Counter of the ids' kind and marker its pieces go to}; None for pieces without a hit."""
    pieces, hits = WORK / 'pieces.faa', WORK / 'pieces.tsv'
    given = collections.defaultdict(collections.Counter)
    with open(pieces, 'w') as handle:
        for name, sequence in proteins:
            for start in range(0, max(len(sequence) - PIECE, 0) + 1, PIECE // 2):
                handle.write(f'>{name}|{start}\n{sequence[start:start + PIECE]}\n')
                given[name][None] += 1
    diamond(pieces, database, hits, '-k', '50', '--min-score', str(MIN_BITS), '--outfmt', '6', 'qseqid', 'sseqid',
            'bitscore')
    with open(hits) as handle:
        for piece, lines in itertools.groupby((line.split('\t') for line in handle), key=lambda line: line[0]):
            name    = piece.rsplit('|', 1)[0]
            dataset = name.split('|')[1]
            best    = max(((float(bits), target) for _, target, bits in lines if target.split('|')[1] != dataset),
                          default=None)
            if best:
                kind, _, marker, _ = best[1].split('|', 3)
                given[name][None]         -= 1
                given[name][kind, marker] += 1
    return given


def tally(given: dict) -> tuple:
    """Per marker: pieces of its members, those that reach it, and {wrong kind: {dataset: pieces that reach it}}."""
    total, right = collections.Counter(), collections.Counter()
    wrong = collections.defaultdict(lambda: {kind: collections.Counter() for kind in WRONG})
    for name, targets in given.items():
        kind, dataset, own, _ = name.split('|', 3)
        if kind == 'member':
            total[own] += sum(targets.values())
            right[own] += targets['member', own]
        for target, n in targets.items():
            if target and target[0] == 'member' and n and not (kind == 'member' and target[1] == own):
                label = 'paralog' if kind == 'member' else kind
                if label == 'clustered':
                    label = 'paralog' if dataset in HAS[target[1]] else 'outside'
                wrong[target[1]][label][dataset] += n
    return total, right, wrong


HAS             = collections.defaultdict(set)      # HAS[marker]: the species that have it


def main():
    WORK.mkdir(exist_ok=True)
    with open(MARKERS) as handle:
        markers = [row['group'] for row in csv.DictReader(handle, delimiter='\t')]
    wanted = set(markers)
    with open(ORTHOGROUPS) as handle:
        marker_of = {safe(gene): group for gene, group in orthofinder_groups(handle).items() if group in wanted}

    members, others = [], WORK / 'others.faa'
    with open(others, 'w') as handle:
        for path in PROTEOMES:
            dataset = Path(path).stem
            for name, sequence in read_fasta(path):
                marker = marker_of.get(safe(name))
                if marker:
                    HAS[marker].add(dataset)
                    members.append((f'member|{dataset}|{marker}|{name}', sequence))
                else:
                    handle.write(f'>clustered|{dataset}|-|{name}\n{sequence}\n')
        for path in FOREIGN:
            for name, sequence in read_fasta(path):
                handle.write(f'>foreign|{Path(path).stem}|-|{name}\n{sequence}\n')
    assert len(members) == len(marker_of), f'{len(marker_of) - len(members)} marker genes are in no proteome'
    make_database(members, WORK / 'members')

    prokaryotes = WORK / 'prokaryotes.txt'
    with open(DATASETS) as handle, open(prokaryotes, 'w') as out:
        ids = [row['dataset'] for row in csv.DictReader(handle, delimiter='\t')
               if row['group'] in ('Bacteria', 'Archaea')]
        out.writelines(f'{dataset}\n' for dataset in ids)
    similar  = lookalikes(f'cat {others}', WORK / 'members')
    similar += lookalikes(f"zcat {ORTHODB} | awk '{PICK_PROKARYOTES}' {prokaryotes} -", WORK / 'members')
    logger.info('%d markers with %d members; %d other proteins resemble one', len(markers), len(members), len(similar))

    queries = members + similar
    given   = assign(queries, WORK / 'members')
    before  = tally(given)
    decoys  = [(name, sequence) for name, sequence in similar if not name.startswith('foreign|')
               and any(target and n for target, n in given[name].items())]
    make_database(members + decoys, WORK / 'with_decoys')
    after   = tally(assign(queries, WORK / 'with_decoys'))
    with open(DECOYS, 'w') as handle:
        handle.writelines(f'>{name}\n{sequence}\n' for name, sequence in decoys)
    logger.info('%d decoys', len(decoys))

    with open(OUT, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        # true: share of the members' pieces that reach the marker. paralog, outside: wrong pieces per 100 true ones.
        # prokaryote: % of the genera with a wrong piece. foreign: species with a left-out protein that reaches it
        writer.writerow(['group', 'species', 'true', 'paralog', 'outside', 'prokaryote', 'foreign', 'true_left',
                         'paralog_left', 'outside_left', 'prokaryote_left'])
        for marker in markers:
            row = [marker, len(HAS[marker])]
            for total, right, wrong in (before, after):
                reached = max(right[marker], 1)
                hits    = wrong[marker]
                row    += [round(right[marker] / total[marker], 3),
                           round(100 * sum(hits['paralog'].values()) / reached, 2),
                           round(100 * sum(hits['outside'].values()) / reached, 2),
                           round(100 * len(hits['prokaryote']) / len(ids), 2)]
                if total is before[0]:
                    row.append(len(hits['foreign']))
            writer.writerow(row)
    subprocess.run(['rm', '-r', WORK], check=True)


if __name__ == '__main__':
    main()
