"""
The marker set: usable OrthoFinder groups with a low paralog risk, picked greedily until every species has enough
markers (marker_lib.select_markers), and a side list of genes private to clades too small for markers. Taxonomy is not
used; the kingdom column is only for the summary in the log.
"""
# imports
# -------
import collections
import csv
import os
import statistics

from homology_lib import orthofinder_groups
from marker_lib import (clade_fill, private_groups, read_tree, safe, select_markers, species_weights, usable_groups,
                        with_foreign)


# logging init
# ------------
from log_config import configure_logger

logger = configure_logger(os.path.splitext(os.path.basename(__file__))[0])

# snakefile parameters
# --------------------
ORTHOGROUPS     = snakemake.input['orthogroups']
TREE            = snakemake.input['tree']
RISK            = snakemake.input['risk']
FOREIGN         = snakemake.input['foreign']
SPECIES         = snakemake.input['species']
USABLE          = snakemake.params['usable']
MIN_SPECIES     = snakemake.params['min_species']
MAX_RISK        = snakemake.params['max_risk']
MIN_FILL        = snakemake.params['min_clade_fill']
SCALE           = snakemake.params['weight_scale']
TARGET          = snakemake.params['target']
PENALTY         = snakemake.params['penalty']
MIN_NEED        = snakemake.params['min_need']
MARKERS         = snakemake.output['markers']
COVERAGE        = snakemake.output['coverage']
PRIVATE         = snakemake.output['private']


# functions
# ---------

def read_copies(wanted: set) -> tuple:
    """The species (columns), and {group: {species: copies}} of the wanted groups, of OrthoFinder's table."""
    copies = {}
    with open(ORTHOGROUPS) as handle:
        species = next(handle).rstrip('\n').split('\t')[1:]
        for line in handle:
            group, *cells = line.rstrip('\n').split('\t')
            if group in wanted:
                copies[group] = {s: len(cell.split(', ')) for s, cell in zip(species, cells) if cell.strip()}
    return species, copies


def read_foreign() -> dict:
    """{group: species that a foreign protein was left out of}: the group of the protein's closest clustered protein."""
    species_at = collections.defaultdict(set)
    with open(FOREIGN) as handle:
        for line in handle:
            query, member = line.split('\t')[:2]
            species_at[safe(member)].add(query.split('|')[0])
    foreign = collections.defaultdict(set)
    with open(ORTHOGROUPS) as handle:
        for gene, group in orthofinder_groups(handle).items():
            foreign[group] |= species_at.get(safe(gene), set())
    return foreign


def write_private(private: dict, risk: dict, distance: dict, info: dict):
    """The side list, deepest clades first. They show that a clade is there, not where it belongs."""
    depth = {clade: max(distance[a, b] for a in clade for b in clade if a != b) for clade in private.values()}
    with open(PRIVATE, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['group', 'species', 'ids', 'names', 'clade_depth', 'paralog_risk', 'outside_risk'])
        for group, clade in sorted(private.items(), key=lambda item: (-depth[item[1]], item[1], item[0])):
            writer.writerow([group, len(clade), ','.join(clade), ','.join(info[s]['name'] for s in clade),
                             round(depth[clade], 3), risk[group]['paralog_risk'], risk[group]['outside_risk']])


def main():
    with open(RISK) as handle:
        risk = {row['group']: row for row in csv.DictReader(handle, delimiter='\t')}
    with open(SPECIES) as handle:
        info = {row['id']: row for row in csv.DictReader(handle, delimiter='\t')}
    with open(TREE) as handle:
        distance, clades = read_tree(handle.read())
    low             = {group for group, row in risk.items() if float(row['paralog_risk']) < MAX_RISK}
    species, copies = read_copies(low)

    # a gene must also be single-copy with the foreign proteins counted: a real transfer is a second copy in the genome
    foreign = read_foreign()
    hidden  = set(copies) - usable_groups(with_foreign(copies, foreign), **USABLE)
    copies  = {group: per_species for group, per_species in copies.items() if group not in hidden}
    logger.info('%d low-risk groups left out: not single-copy with the foreign proteins counted', len(hidden))
    weight          = species_weights(species, distance, SCALE)

    # private also means that no species outside the clade has a closer gene than the clade's own (outside_risk): those
    # are pieces of split families
    private = private_groups({group: per_species for group, per_species in copies.items()
                              if float(risk[group]['outside_risk']) < MAX_RISK}, clades, MIN_SPECIES)
    write_private(private, risk, distance, info)
    logger.info('%d private genes in %d clades of < %d species', len(private), len(set(private.values())), MIN_SPECIES)
    copies  = {group: per_species for group, per_species in copies.items() if len(per_species) >= MIN_SPECIES}

    # a group is a marker only for the species that have one copy
    single  = {group: {s for s, n in per_species.items() if n == 1} for group, per_species in copies.items()}
    fill    = {group: clade_fill(present, clades) for group, present in single.items()}
    groups  = {group: sorted(present) for group, present in single.items() if fill[group] >= MIN_FILL}
    rivals  = {group: [g for g in risk[group]['rivals'].split(',') if g] for group in groups}
    logger.info('%d usable groups, %d with paralog risk < %s; %d of those in >= %d species, %d fill >= %s of a clade',
                len(risk), len(low), MAX_RISK, len(copies), MIN_SPECIES, len(groups), MIN_FILL)

    picked, n_markers = select_markers(groups, weight, rivals, TARGET, PENALTY, MIN_NEED)
    with open(MARKERS, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['rank', 'group', 'species', 'single_copy', 'short_species', 'gain', 'clade_fill',
                         'paralog_risk', 'outside_risk', 'foreign_copies'])
        for rank, (group, gain, need) in enumerate(picked, 1):
            writer.writerow([rank, group, len(copies[group]), len(single[group]), need, round(gain, 2),
                             round(fill[group], 3), risk[group]['paralog_risk'], risk[group]['outside_risk'],
                             len(foreign[group])])
    with open(COVERAGE, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['id', 'name', 'kingdom', 'data_type', 'weight', 'markers', 'candidates', 'nearest_distance'])
        available = collections.Counter(s for present in groups.values() for s in present)
        for s in sorted(species, key=lambda s: n_markers[s]):
            nearest = min(distance[s, other] for other in species if other != s)
            writer.writerow([s, info[s]['name'], info[s]['kingdom'], info[s]['data_type'], round(weight[s], 3),
                             n_markers[s], available[s], round(nearest, 3)])

    logger.info('%d markers; %d of %d species have >= %d', len(picked),
                sum(n >= TARGET for n in n_markers.values()), len(species), TARGET)
    by_kingdom = collections.defaultdict(list)
    for s in species:
        by_kingdom[info[s]['kingdom'] or 'other'].append(n_markers[s])
    for kingdom, counts in sorted(by_kingdom.items()):
        logger.info('%s: %d species, markers min %d, median %d, max %d',
                    kingdom, len(counts), min(counts), statistics.median(counts), max(counts))


if __name__ == '__main__':
    main()
