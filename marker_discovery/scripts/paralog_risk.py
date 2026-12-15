"""
Paralog risk of the marker candidates (OrthoFinder groups chosen by homology_lib.marker_candidates), from
OrthoFinder's own DIAMOND all-vs-all (homology_lib.group_risk): a group is risky when a gene outside it hits a member
about as well as the member's orthologs do, so reads of that paralog could be counted, or placed, as the marker.
"""
# imports
# -------
import collections
import csv
import os
import re
import subprocess
import tempfile

from homology_lib import group_risk, marker_candidates, orthofinder_groups


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
ORTHOGROUPS     = snakemake.input['orthogroups']
SPECIES         = snakemake.input['species']
WORKING         = snakemake.params['working']
MARKERS         = snakemake.params['markers']
THREADS         = snakemake.threads
OUT             = snakemake.output['risk']


# functions
# ---------

def safe(name: str) -> str:
    """A gene name as OrthoFinder's tables write it (':' and other non-word characters become '_')."""
    return re.sub(r'[^\w.\-]', '_', name)


def main():
    # OrthoFinder's internal ids ('<species>_<gene>'), as '<species>:<gene>' so species_of reads them
    internal, name_of = {}, {}
    with open(f'{WORKING}/SequenceIDs.txt') as handle:
        for line in handle:
            iid, name = line.rstrip('\n').split(': ', 1)
            iid                 = iid.replace('_', ':', 1)
            # the tables carry only the header's first word (EukProt headers go on with a description)
            name                 = name.split()[0]
            internal[safe(name)] = iid
            name_of[iid]         = name
    with open(f'{WORKING}/SpeciesIDs.txt') as handle:
        # 'index: <id>.faa'
        species = {index: file.rsplit('.', 1)[0] for index, file in (line.split(': ') for line in handle if line.strip())}
    with open(SPECIES) as handle:
        kingdom = {row['id']: row['kingdom'] or 'other' for row in csv.DictReader(handle, delimiter='\t')}
    kingdom_of = {index: kingdom[organism] for index, organism in species.items()}
    with open(ORTHOGROUPS) as handle:
        named = orthofinder_groups(handle)
    missing = [name for name in named if safe(name) not in internal]
    assert not missing, f'{len(missing)} orthogroup genes not in SequenceIDs.txt, e.g. {missing[:3]}'
    group_of = {internal[safe(name)]: group for name, group in named.items()}
    chosen   = marker_candidates(group_of, kingdom_of, **MARKERS)
    members  = collections.defaultdict(list)
    for gene, group in group_of.items():
        if group in chosen:
            members[group].append(gene)
    logger.info('%d species, %d orthogroup genes, %d candidate groups (%d genes)',
                len(species), len(group_of), len(chosen), sum(map(len, members.values())))

    # hits touching a candidate gene, from every Blast<i>_<j>.txt.gz in parallel (awk keeps query, target, bits)
    hits = collections.defaultdict(dict)
    with tempfile.TemporaryDirectory() as tmp:
        with open(f'{tmp}/chosen.ids', 'w') as ids:
            ids.writelines(f"{gene.replace(':', '_', 1)}\n" for genes in members.values() for gene in genes)
        with open(f'{tmp}/filter.awk', 'w') as awk:
            awk.write('BEGIN {FS = OFS = "\\t"} NR == FNR {s[$1]; next} ($1 in s) || ($2 in s) {print $1, $2, $12}\n')
        # one output per file: parallel writers into one pipe interleave their lines
        subprocess.run(f'ls {WORKING} | grep -E "^Blast[0-9]+_[0-9]+\\.txt\\.gz$" | xargs -P {THREADS} -I@ '
                       f'sh -c "zcat {WORKING}/@ | awk -f {tmp}/filter.awk {tmp}/chosen.ids - > {tmp}/@.tsv"',
                       shell=True, check=True)
        for path in (entry.path for entry in os.scandir(tmp) if entry.name.endswith('.gz.tsv')):
            with open(path) as handle:
                for line in handle:
                    query, target, bits = line.rstrip('\n').split('\t')
                    query, target, bits = query.replace('_', ':', 1), target.replace('_', ':', 1), float(bits)
                    for gene, other in ((query, target), (target, query)):
                        if group_of.get(gene) in chosen and bits > hits[gene].get(other, 0.0):
                            hits[gene][other] = bits
    logger.info('%d hits of candidate genes', sum(map(len, hits.values())))

    columns = ['group', 'members', 'outsider_above_weakest', 'outsider_above_median', 'weakest_ortholog',
               'median_ortholog', 'closest_outsider', 'outsider', 'outsider_group', 'outsider_same_species']
    rows    = []
    for group, genes in members.items():
        risk = group_risk(genes, hits, group_of)
        rows.append(dict(risk, group=group, outsider=name_of.get(risk['outsider'], ''),
                         outsider_group=group_of.get(risk['outsider'], '')))
    rows.sort(key=lambda row: (-row['outsider_above_median'] / row['members'], -row['closest_outsider']))
    with open(OUT, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, columns, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    logger.info('%d of %d groups with a member whose closest outsider beats its median ortholog',
                sum(row['outsider_above_median'] > 0 for row in rows), len(rows))


if __name__ == '__main__':
    main()
