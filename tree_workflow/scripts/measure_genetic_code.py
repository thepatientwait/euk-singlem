"""
Measure which genetic code fits each external tree genome (Bin Chicken bins, unresolved metapackage genomes).

These genomes have no reliable taxid (the old tree placed a ciliate in Oomycota, EukCC covers 410 of the 640 bins), so the BUSCO
reference proteins are aligned with each code and a code must beat the standard one and the other candidate by MIN_MARGIN (chance
gains raise both candidates alike). Measured on 903 genomes (2026-11-25): nothing between 5.4 % and 8.3 %. Writes every genome's scores and, for the winners, a taxid whose NCBI code is the one measured:
run_busco.py reads that table first (config busco.genetic_code.taxid_tables).

Run from tree_workflow/: ../metapackage_workflow/.pixi/envs/default/bin/python scripts/measure_genetic_code.py <genomes.tsv> <out_prefix>
genomes.tsv: genome_acc and path, tab-separated, no header.
"""
# imports
# -------
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


# constants
# ---------
METAPACKAGE = Path('../metapackage_workflow').resolve()
MINIPROT    = METAPACKAGE / '.pixi/envs/busco/bin/miniprot'
PROTEINS    = METAPACKAGE / 'busco_downloads/lineages/eukaryota_odb12/ancestral_variants'
# a taxid whose NCBI code is the measured one: Ciliophora (6), Euplotes (10)
CODE_TAXID  = {6: 5878, 10: 5935}
# a code must beat every other code's summed alignment score by this share
MIN_MARGIN  = 0.07
# below this score (about 12 markers) the margin is noise, and the genome cannot reach the 20 markers the tree needs
MIN_SCORE   = 5000
# genomes measured at once (miniprot uses one thread each)
WORKERS     = 8


# functions
# ---------

def best_scores(
    paf:    str,
    ) ->    dict:
    """Best alignment score per marker (the query name without its variant suffix)."""

    best = {}
    for line in paf.splitlines():
        fields = line.split('\t')
        if len(fields) < 13 or fields[5] == '*':
            continue
        marker  = fields[0].split('_')[0]
        score   = next(int(f[5:]) for f in fields[12:] if f.startswith('AS:i:'))
        best[marker] = max(score, best.get(marker, 0))
    return best


def score_code(
    genome: str,
    code:   int,
    ) ->    int:
    """Summed best score of all markers when the genome is indexed with a genetic code."""

    with tempfile.TemporaryDirectory() as tmp:
        index = f'{tmp}/genome.mpi'
        subprocess.run([MINIPROT, '-t1', '-T', str(code), '-d', index, genome], check=True, stderr=subprocess.DEVNULL)
        paf = subprocess.run([MINIPROT, '-t1', '-u', '--outn=1', index, PROTEINS], check=True, stdout=subprocess.PIPE,
                             stderr=subprocess.DEVNULL, text=True).stdout
    return sum(best_scores(paf).values())


def winning_code(
    scores: dict,
    ) ->    int:
    """The candidate code that beats every other code by MIN_MARGIN, else the standard code."""

    best        = max(CODE_TAXID, key=scores.get)
    runner_up   = max(score for code, score in scores.items() if code != best)
    return best if scores[best] >= MIN_SCORE and scores[best] > runner_up * (1 + MIN_MARGIN) else 1


def measure(
    genome: tuple,
    ) ->    dict:
    """Scores of one genome with the standard code and every candidate, and the code that wins."""

    acc, path   = genome
    scores      = {code: score_code(path, code) for code in (1, *CODE_TAXID)}
    winner      = winning_code(scores)
    return {'genome_acc': acc, 'code': winner, **{f'score_{c}': s for c, s in scores.items()}}


def main():
    genomes_file, prefix = sys.argv[1:]
    genomes = [tuple(line.rstrip('\n').split('\t')) for line in open(genomes_file)]

    with ThreadPoolExecutor(WORKERS) as pool, open(f'{prefix}.scores.tsv', 'w') as scores_out:
        scores_out.write('genome_acc\tcode\t' + '\t'.join(f'score_{c}' for c in (1, *CODE_TAXID)) + '\n')
        rows = []
        for row in pool.map(measure, genomes):
            rows.append(row)
            scores_out.write('\t'.join(str(v) for v in row.values()) + '\n')
            scores_out.flush()

    with open(f'{prefix}.taxids.tsv', 'w') as taxids_out:
        taxids_out.write('genome_acc\tncbi_taxid\tcode\n')
        for row in rows:
            if row['code'] != 1:
                taxids_out.write(f"{row['genome_acc']}\t{CODE_TAXID[row['code']]}\t{row['code']}\n")


if __name__ == '__main__':
    main()
