"""
Paralog risk of every usable OrthoFinder group (marker_lib.usable_groups), from OrthoFinder's own DIAMOND all-vs-all.

Per member, scores are shares of its self-hit bits. A member is at risk when a gene outside the group hits it better
than its median ortholog (members in other species; no hit = 0) does, so reads of that gene could be counted, or
placed, as the marker. Outside genes of the group's own species are paralogs (paralog_risk); those of species the group
lacks can also be orthologs that OrthoFinder put elsewhere (outside_risk).
"""
# imports
# -------
import collections
import csv
import multiprocessing
import os
import re
import subprocess

from homology_lib import orthofinder_groups
from marker_lib import usable_groups


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
ORTHOGROUPS     = snakemake.input['orthogroups']
WORKING         = snakemake.params['working']
USABLE          = snakemake.params['usable']
RIVAL_SHARE     = snakemake.params['rival_share']
THREADS         = snakemake.threads
OUT             = snakemake.output['risk']

# constants
# ---------
# filled by main before the workers fork
GROUP_OF        = []        # GROUP_OF[species][gene]: its group, or None
COPIES          = collections.defaultdict(collections.Counter)
USABLE_GROUPS   = set()


# functions
# ---------

def safe(name: str) -> str:
    """A gene name as OrthoFinder's tables write it (':' and other non-word characters become '_')."""
    return re.sub(r'[^\w.\-]', '_', name)


def read_groups():
    """Fill GROUP_OF, COPIES and USABLE_GROUPS, with OrthoFinder's internal ids ('<species>_<gene>')."""
    with open(ORTHOGROUPS) as handle:
        group = {safe(name): group for name, group in orthofinder_groups(handle).items()}
    found = 0
    with open(f'{WORKING}/SequenceIDs.txt') as handle:
        for line in handle:
            iid, name       = line.rstrip('\n').split(': ', 1)
            species, gene   = map(int, iid.split('_'))
            if species == len(GROUP_OF):
                GROUP_OF.append([])
            assert (species, gene) == (len(GROUP_OF) - 1, len(GROUP_OF[-1])), f'{iid} is out of order'
            # the tables carry only the header's first word (EukProt headers go on with a description)
            GROUP_OF[species].append(group.get(safe(name.split()[0])))
            if GROUP_OF[species][gene] is not None:
                COPIES[GROUP_OF[species][gene]][species] += 1
                found += 1
    assert found == len(group), f'{len(group) - found} orthogroup genes not in SequenceIDs.txt'
    USABLE_GROUPS.update(usable_groups(COPIES, **USABLE))


def species_risk(species: int) -> list:
    """(group, paralog beats median ortholog, other outsider does, groups of the outsiders that do) per member gene."""
    own, top, orthologs     = {}, {}, collections.defaultdict(list)
    paralog, other          = {}, {}
    for target_species in range(len(GROUP_OF)):
        hits    = {}        # best bits per pair: DIAMOND can report several HSPs
        process = subprocess.Popen(['zcat', f'{WORKING}/Blast{species}_{target_species}.txt.gz'],
                                   stdout=subprocess.PIPE, text=True)
        for line in process.stdout:
            fields  = line.split('\t')
            query   = int(fields[0].split('_')[1])
            group   = GROUP_OF[species][query]
            if group not in USABLE_GROUPS:
                continue
            target, bits    = int(fields[1].split('_')[1]), float(fields[11])
            target_group    = GROUP_OF[target_species][target]
            top[query]      = max(bits, top.get(query, 0.0))
            if target_group == group:
                if target_species != species:
                    hits[query, target] = max(bits, hits.get((query, target), 0.0))
                elif target == query:
                    own[query] = max(bits, own.get(query, 0.0))
            else:
                best = paralog if target_species in COPIES[group] else other
                if bits > best.get(query, (0.0, None))[0]:
                    best[query] = (bits, target_group)
        assert process.wait() == 0, f'Blast{species}_{target_species}.txt.gz'
        for (query, _), bits in hits.items():
            orthologs[query].append(bits)

    rows = []
    for query, group in enumerate(GROUP_OF[species]):
        if group not in USABLE_GROUPS:
            continue
        n_orthologs = sum(COPIES[group].values()) - COPIES[group][species]
        scores      = sorted(orthologs[query] + [0.0] * (n_orthologs - len(orthologs[query])))
        self_bits   = own.get(query) or top.get(query, 1.0)
        median      = scores[len(scores) // 2] / self_bits
        beats       = [best[query][1] if query in best and best[query][0] / self_bits > median else False
                       for best in (paralog, other)]
        rows.append((group, beats[0] is not False, beats[1] is not False, {g for g in beats if g}))
    return rows


def main():
    read_groups()
    logger.info('%d species, %d groups, %d usable', len(GROUP_OF), len(COPIES), len(USABLE_GROUPS))

    members, at_paralog, at_other = collections.Counter(), collections.Counter(), collections.Counter()
    rivals = collections.defaultdict(collections.Counter)
    with multiprocessing.get_context('fork').Pool(THREADS) as pool:
        for rows in pool.imap_unordered(species_risk, range(len(GROUP_OF))):
            for group, by_paralog, by_other, outsiders in rows:
                members[group]      += 1
                at_paralog[group]   += by_paralog
                at_other[group]     += by_other
                rivals[group].update(outsiders)

    with open(OUT, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['group', 'species', 'members', 'paralog_risk', 'outside_risk', 'rivals'])
        for group in sorted(USABLE_GROUPS):
            # rivals: groups that >= rival_share of the members would be confused with
            close = sorted(g for g, n in rivals[group].items() if n >= RIVAL_SHARE * members[group])
            writer.writerow([group, len(COPIES[group]), members[group], round(at_paralog[group] / members[group], 4),
                             round(at_other[group] / members[group], 4), ','.join(close)])
    logger.info('%d of %d usable groups with paralog_risk < 0.25',
                sum(at_paralog[g] < 0.25 * members[g] for g in USABLE_GROUPS), len(USABLE_GROUPS))


if __name__ == '__main__':
    main()
