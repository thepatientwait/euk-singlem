"""NCBI taxonomy helpers of the marker trial: the lineage walks and OrthoDB organism ids."""

# the ranks tried, lowest first, when a genome has no taxon at the wanted rank
RANKS = ('family', 'order', 'class', 'phylum')


def read_nodes(
    path:   str,
    ) ->    tuple:
    """Parent and rank of every NCBI taxid."""

    parents, ranks = {}, {}
    with open(path) as handle:
        for line in handle:
            fields = line.split('\t|\t')
            parents[fields[0]], ranks[fields[0]] = fields[1], fields[2]
    return parents, ranks


def lineage(
    taxid:      str,
    parents:    dict,
    ranks:      dict,
    ) ->        dict:
    """Rank -> taxid of every ancestor (and the taxon itself)."""

    found = {}
    while taxid in parents and taxid != '1':
        found.setdefault(ranks[taxid], taxid)
        taxid = parents[taxid]
    return found


def taxon_at_or_above(
    found:  dict,
    rank:   str,
    ) ->    str:
    """Taxid at a rank, or the nearest rank above it that the lineage has ('' when none does)."""

    for candidate in RANKS[RANKS.index(rank):]:
        if candidate in found:
            return found[candidate]
    return ''


def organism_taxid(
    gene:   str,
    ) ->    str:
    """NCBI taxid of an OrthoDB gene id ('9606_0:000123' -> '9606')."""

    return gene.split(':')[0].split('_')[0]
