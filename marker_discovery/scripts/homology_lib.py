"""Families from Plover-style homology detection, and how they score against OrthoDB OGs (no snakemake object, so
tests can import it).

Genes are OrthoDB ids, '<organism>:<gene>'; a clustering is {gene: cluster}.
"""
# imports
# -------
import collections


# functions
# ---------

def species_of(
    gene:   str,
    ) ->    str:
    """The organism of an OrthoDB gene id."""

    return gene.split(':', 1)[0]


def read_clusters(
    path:   str,
    ) ->    dict:
    """{gene: cluster} from a two-column table (cluster, gene), as MMseqs2 writes it."""

    with open(path) as handle:
        return {gene: cluster for cluster, gene in (line.rstrip('\n').split('\t')[:2] for line in handle)}


def components(
    nodes,
    edges,
    ) ->    dict:
    """{node: component root} of an undirected graph (single linkage), by union-find."""

    parent = {node: node for node in nodes}

    def find(node):
        while parent[node] != node:
            parent[node] = parent[parent[node]]
            node         = parent[node]
        return node

    for a, b in edges:
        parent[find(a)] = find(b)
    return {node: find(node) for node in parent}


def attach(
    cluster_species:    dict,
    edges,
    min_core_species:   int,
    core_family:        dict = None,
    ) ->                dict:
    """{cluster: family}: each satellite cluster joins the family of the core it hits best; cores never merge.

    A core is a cluster in >= min_core_species species; core_family maps cores to families (default: each its own). A
    satellite with no edge to a core stays on its own, so paralogous cores (e.g. the three RNA polymerase large
    subunits) stay apart while a diverged lineage's copy rejoins its ortholog. It also stays on its own if it shares a
    species with that family (best-scoring satellites first): a second copy is a paralog or a stray, not the lineage's
    missing ortholog (2026-12-08: unchecked, it broke 17 of OrthoDB's universal single-copy OGs in the trial).
    """

    is_core = {cluster: len(species) >= min_core_species for cluster, species in cluster_species.items()}
    family  = {cluster: (core_family or {}).get(cluster, cluster) for cluster in cluster_species}
    best    = {}
    for a, b, score in edges:
        for satellite, core in ((a, b), (b, a)):
            if not is_core[satellite] and is_core[core] and score > best.get(satellite, (None, float('-inf')))[1]:
                best[satellite] = (core, score)
    species = collections.defaultdict(set)
    for cluster, target in family.items():
        if is_core[cluster]:
            species[target] |= cluster_species[cluster]
    for satellite, (core, _) in sorted(best.items(), key=lambda item: (-item[1][1], item[0])):
        target = family[core]
        if not species[target] & cluster_species[satellite]:
            family[satellite]   = target
            species[target]    |= cluster_species[satellite]
    return family


def merge_cores(
    cluster_species:    dict,
    edges:              list,
    min_core_species:   int,
    max_shared:         int,
    ) ->                dict:
    """{core cluster: family}: core families that are each other's best hit merge if they share <= max_shared species.

    Orthologs that the fine level split by lineage cover complementary species, old paralogs the same species, so only
    the former merge. Rounds repeat until no pair merges; a family's hit to another is its members' best, and a family
    that already spans most species overlaps every other one, so the merging cannot chain on.
    """

    family  = {cluster: cluster for cluster, species in cluster_species.items() if len(species) >= min_core_species}
    species = {cluster: set(cluster_species[cluster]) for cluster in family}
    members = {cluster: [cluster] for cluster in family}
    edges   = [(a, b, score) for a, b, score in edges if a in family and b in family]
    while True:
        best = {}
        for a, b, score in edges:
            fa, fb = family[a], family[b]
            if fa != fb:
                for one, other in ((fa, fb), (fb, fa)):
                    if score > best.get(one, (None, float('-inf')))[1]:
                        best[one] = (other, score)
        merges = [(one, other) for one, (other, _) in best.items()
                  if one < other and best[other][0] == one and len(species[one] & species[other]) <= max_shared]
        if not merges:
            return family
        for keep, gone in merges:
            for cluster in members[gone]:
                family[cluster] = keep
            members[keep]   += members.pop(gone)
            species[keep]   |= species.pop(gone)


def merge_and_attach(
    cluster_species:    dict,
    edges,
    min_core_species:   int,
    max_shared:         int,
    ) ->                dict:
    """{cluster: family}: cores merged (merge_cores), then each satellite joins its best core's family (attach)."""

    edges = list(edges)
    return attach(cluster_species, edges, min_core_species,
                  merge_cores(cluster_species, edges, min_core_species, max_shared))


def foldseek_pairs(
    lines,
    lengths:        dict,
    max_evalue:     float,
    min_bits:       float,
    min_coverage:   float,
    ) ->            dict:
    """{(a, b) sorted: (bits, coverage)} of Foldseek hits (convertalis default columns) between different
    representatives, with the alignment covering >= min_coverage of both (the smaller share is kept). A pair hit in
    both directions keeps its higher-scoring hit."""

    pairs = {}
    for line in lines:
        fields = line.rstrip('\n').split('\t')
        query, target, bits = fields[0], fields[1], float(fields[11])
        if query == target or float(fields[10]) >= max_evalue or bits <= min_bits:
            continue
        coverage = min((int(fields[7]) - int(fields[6]) + 1) / lengths[query],
                       (int(fields[9]) - int(fields[8]) + 1) / lengths[target])
        key = tuple(sorted((query, target)))
        if coverage >= min_coverage and bits > pairs.get(key, (float('-inf'),))[0]:
            pairs[key] = (bits, round(coverage, 4))
    return pairs


def pair_scores(
    clustering: dict,
    labels:     dict,
    ) ->        tuple:
    """(precision, recall) of gene pairs against the labels ({gene: OG}): pairs together in both / in the clustering,
    and / in the labels. Only labelled genes count."""

    joint       = collections.Counter((clustering[gene], og) for gene, og in labels.items() if gene in clustering)
    by_cluster  = collections.Counter()
    by_og       = collections.Counter()
    for (cluster, og), n in joint.items():
        by_cluster[cluster] += n
        by_og[og]           += n

    def pairs(counts):
        return sum(n * (n - 1) // 2 for n in counts)

    together = pairs(joint.values())
    return together / max(pairs(by_cluster.values()), 1), together / max(pairs(by_og.values()), 1)


def dominant(
    groups:     dict,
    within:     dict,
    min_share:  float,
    ) ->        dict:
    """{group: the `within` cluster holding >= min_share of its genes}, for groups ({gene: group}) that have one."""

    counts  = collections.defaultdict(collections.Counter)
    for gene, group in groups.items():
        if gene in within:
            counts[group][within[gene]] += 1
    result  = {}
    for group, by_cluster in counts.items():
        cluster, n = by_cluster.most_common(1)[0]
        if n >= min_share * sum(by_cluster.values()):
            result[group] = cluster
    return result


def universal_single_copy(
    clustering:     dict,
    n_species:      int,
    min_species:    float,
    min_single:     float,
    max_copies:     int,
    ) ->            set:
    """Clusters in >= min_species of the species, with one copy in >= min_single of the species they are in and no
    more than max_copies in any."""

    copies = collections.defaultdict(collections.Counter)
    for gene, cluster in clustering.items():
        copies[cluster][species_of(gene)] += 1
    return {cluster for cluster, per_species in copies.items()
            if len(per_species) >= min_species * n_species
            and sum(n == 1 for n in per_species.values()) >= min_single * len(per_species)
            and max(per_species.values()) <= max_copies}


def marker_candidates(
    clustering:     dict,
    kingdom_of:     dict,
    min_kingdom:    float,
    min_single:     float,
    max_copies:     int,
    max_over:       float,
    ) ->            set:
    """Clusters in >= min_kingdom of the species of every kingdom in kingdom_of ({species: kingdom}), with one copy in
    >= min_single of the species they are in and more than max_copies in <= max_over of them. Unlike
    universal_single_copy, neither a well-sampled kingdom nor the number of species decides the result."""

    sizes   = collections.Counter(kingdom_of.values())
    copies  = collections.defaultdict(collections.Counter)
    for gene, cluster in clustering.items():
        copies[cluster][species_of(gene)] += 1
    chosen  = set()
    for cluster, per_species in copies.items():
        present = collections.Counter(kingdom_of[species] for species in per_species)
        if (all(present[kingdom] >= min_kingdom * size for kingdom, size in sizes.items())
                and sum(n == 1 for n in per_species.values()) >= min_single * len(per_species)
                and sum(n > max_copies for n in per_species.values()) <= max_over * len(per_species)):
            chosen.add(cluster)
    return chosen


def orthofinder_groups(
    lines,
    ) ->    dict:
    """{gene: group} from an OrthoFinder table: Orthogroups.tsv (Orthogroup, species...) or a HOG table such as
    N0.tsv (HOG, OG, Gene Tree Parent Clade, species...); cells hold comma-separated genes."""

    header  = next(lines).rstrip('\n').split('\t')
    first   = header.index('Gene Tree Parent Clade') + 1 if 'Gene Tree Parent Clade' in header else 1
    groups  = {}
    for line in lines:
        fields = line.rstrip('\n').split('\t')
        for cell in fields[first:]:
            for gene in filter(None, cell.split(', ')):
                groups[gene] = fields[0]
    return groups


def group_risk(
    members:    list,
    hits:       dict,
    group_of:   dict,
    ) ->        dict:
    """Paralog risk of one group from all-vs-all hits ({gene: {other: bits}}, both directions, self hits included).

    Per member, scores are shares of its self-hit bits: its orthologs' (members in other species; no hit = 0) and its
    closest outsider's (any gene of another group). An outsider above a member's median ortholog means a read of that
    paralog can look more like the marker than the marker's own typical ortholog does."""

    rows = []
    for gene in members:
        own     = hits[gene].get(gene) or max(hits[gene].values(), default=1.0)
        orth    = sorted(hits[gene].get(o, 0.0) / own for o in members if species_of(o) != species_of(gene))
        out     = max(((bits / own, other) for other, bits in hits[gene].items() if group_of.get(other) != group_of[gene]),
                      default=(0.0, ''))
        rows.append((gene, orth[0], orth[len(orth) // 2], *out))
    gene, _, _, closest, outsider = max(rows, key=lambda row: row[3])
    return {'members':                  len(members),
            'outsider_above_weakest':   sum(row[3] > row[1] for row in rows),
            'outsider_above_median':    sum(row[3] > row[2] for row in rows),
            'weakest_ortholog':         round(min(row[1] for row in rows), 3),
            'median_ortholog':          round(sorted(row[2] for row in rows)[len(rows) // 2], 3),
            'closest_outsider':         round(closest, 3),
            'outsider':                 outsider,
            'outsider_same_species':    bool(outsider) and species_of(outsider) == species_of(gene)}
