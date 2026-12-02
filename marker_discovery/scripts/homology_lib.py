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
