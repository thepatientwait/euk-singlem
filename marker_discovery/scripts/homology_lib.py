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
    ) ->                dict:
    """{cluster: family}: each satellite cluster joins the core it hits best; cores never merge.

    A core is a cluster in >= min_core_species species. Edges are (a, b, score), undirected. A satellite with no edge
    to a core stays on its own, so paralogous cores (e.g. the three RNA polymerase large subunits) stay apart while a
    diverged lineage's copy rejoins its ortholog.
    """

    is_core = {cluster: len(species) >= min_core_species for cluster, species in cluster_species.items()}
    best    = {}
    for a, b, score in edges:
        for satellite, core in ((a, b), (b, a)):
            if not is_core[satellite] and is_core[core] and score > best.get(satellite, (None, float('-inf')))[1]:
                best[satellite] = (core, score)
    return {cluster: best[cluster][0] if cluster in best else cluster for cluster in cluster_species}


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

    edges       = list(edges)
    core_family = merge_cores(cluster_species, edges, min_core_species, max_shared)
    attached    = attach(cluster_species, edges, min_core_species)
    return {cluster: core_family.get(target, target) for cluster, target in attached.items()}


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
    ) ->            set:
    """Clusters in >= min_species of the species, with one copy in >= min_single of the species they are in."""

    copies = collections.defaultdict(collections.Counter)
    for gene, cluster in clustering.items():
        copies[cluster][species_of(gene)] += 1
    return {cluster for cluster, per_species in copies.items()
            if len(per_species) >= min_species * n_species
            and sum(n == 1 for n in per_species.values()) >= min_single * len(per_species)}
