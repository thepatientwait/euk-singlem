"""Taxonomy helpers and the species picker of the discovery workflow (no snakemake object, so tests can import it)."""
# imports
# -------
import collections
import csv
import gzip


# constants
# ---------
# ranks kept from a lineage: group_of() needs order/class/phylum, pick_group() spreads over family and genus, species
# dedups OrthoDB's _0/_1 organisms
KEPT_RANKS      = ('species', 'genus', 'family', 'order', 'class', 'phylum', 'kingdom')

# EukProt data types, best first: genomes give one protein per gene, transcriptomes add isoforms and fragments
EUKPROT_RANK    = {
    'genome':                       0,
    'single-cell genome':           1,
    'transcriptome':                2,
    'transcriptome,EST':            2,
    'single-cell transcriptome':    3,
    'EST':                          4,
    }


# functions
# ---------

def read_taxonomy(
    taxdump_dir:    str,
    ) ->            tuple:
    """(parent, rank, scientific name, taxids per name, merged ids) from an NCBI taxdump."""

    parent, rank = {}, {}
    with open(f'{taxdump_dir}/nodes.dmp') as handle:
        for line in handle:
            fields          = line.split('\t|\t')
            parent[fields[0]] = fields[1]
            rank[fields[0]]   = fields[2]

    name, by_name = {}, collections.defaultdict(list)
    with open(f'{taxdump_dir}/names.dmp') as handle:
        for line in handle:
            fields = line.split('\t|\t')
            if fields[3].startswith('scientific'):
                name[fields[0]] = fields[1]
                by_name[fields[1]].append(fields[0])

    merged = {}
    with open(f'{taxdump_dir}/merged.dmp') as handle:
        for line in handle:
            old, new = line.split('\t|\t')[:2]
            merged[old] = new.split('\t')[0]

    return parent, rank, name, by_name, merged


def lineage(
    taxid:      str,
    parent:     dict,
    rank:       dict,
    merged:     dict,
    ) ->        dict:
    """Taxids at the kept ranks, 'path' (root first) and 'euk' (under Eukaryota)."""

    node        = merged.get(taxid, taxid)
    ranks       = {}
    path        = []
    while node in parent and node != '1':
        path.append(node)
        if rank[node] in KEPT_RANKS:
            ranks.setdefault(rank[node], node)
        node = parent[node]

    ranks['path'] = path[::-1]
    ranks['euk']  = '2759' in path
    return ranks


def group_of(
    lin:        dict,
    ) ->        tuple:
    """(rank, taxid) a species is grouped by: order, else class, else phylum, else the node below Eukaryota."""

    for group_rank in ('order', 'class', 'phylum'):
        if group_rank in lin:
            return group_rank, lin[group_rank]

    path      = lin['path']
    below_euk = min(path.index('2759') + 1, len(path) - 1)
    return 'clade', path[below_euk]


def pick_group(
    members:    list,
    min_per:    int,
    max_per:    int,
    ) ->        list:
    """Pick min_per..max_per species of one group: an unused family first, then an unused genus, then the best remaining.

    Members are dicts with 'lin', 'taxid' and 'sort_key' (lower is better). One per species: OrthoDB has some
    species twice (_0 and _1 organisms). The number picked grows with the families in the group, between the limits.
    """

    best_per_species = {}
    for member in sorted(members, key=lambda m: m['sort_key']):
        best_per_species.setdefault(member['lin'].get('species', member['taxid']), member)
    candidates = sorted(best_per_species.values(), key=lambda m: m['sort_key'])

    family   = lambda m: m['lin'].get('family', m['lin'].get('genus', m['taxid']))
    genus    = lambda m: m['lin'].get('genus', m['taxid'])
    n_pick   = min(len(candidates), max(min_per, min(max_per, len({family(m) for m in candidates}))))

    chosen, families, genera = [], set(), set()
    while len(chosen) < n_pick:
        rest   = [m for m in candidates if m not in chosen]
        member = next((m for m in rest if family(m) not in families), None) \
                 or next((m for m in rest if genus(m) not in genera), rest[0])
        chosen.append(member)
        families.add(family(member))
        genera.add(genus(member))

    return chosen


def orthodb_levels_of(
    lin:            dict,
    levels:         set,
    ) ->            list:
    """OrthoDB levels (clades with OGs) a taxon falls under, root first: its NCBI ancestors that are levels."""

    return [taxid for taxid in lin['path'] if taxid in levels]


def choose_references(
    genes:          list,
    phylum_of,
    n_refs:         int,
    ) ->            list:
    """Up to n_refs genes of one OG, spread over phyla first, then over organisms.

    genes are OrthoDB gene ids ('<organism>:<id>'); phylum_of maps an organism id to its phylum (or None).
    Spreading keeps a reference near most query lineages, so a query's best hit is likely inside its own clade.
    """

    chosen, phyla, organisms = [], set(), set()
    for spread_by_phylum in (True, False):
        for gene in genes:
            if len(chosen) == n_refs:
                return chosen
            organism = gene.split(':')[0]
            phylum   = phylum_of(organism)
            if gene in chosen or organism in organisms or (spread_by_phylum and phylum in phyla):
                continue
            chosen.append(gene)
            phyla.add(phylum)
            organisms.add(organism)
    return chosen


def assign_gene(
    hits:           list,
    query_levels:   list,
    ) ->            dict:
    """{level: (og, bitscore)} for one query gene, from its DIAMOND hits [(bitscore, {level: og}), ...].

    At each of the query's own levels the OG is the one of the best-scoring hit that has an OG at that level, so
    a protist gene is put into its own clade's OG even when its overall best hit is a fungal paralog.
    """

    assigned = {}
    for bitscore, ogs in sorted(hits, key=lambda hit: -hit[0]):
        for level in query_levels:
            if level in ogs and level not in assigned:
                assigned[level] = (ogs[level], bitscore)
        if len(assigned) == len(query_levels):
            break
    return assigned


def orthodb_candidates(
    species_table:  str,
    stats_table:    str,
    taxonomy:       tuple,
    min_core:       float,
    ) ->            list:
    """Eukaryote OrthoDB organisms; those below min_core of the near-universal OGs rank after EukProt."""

    parent, rank, _, _, merged = taxonomy
    with open(stats_table) as handle:
        stats = {row['organism']: row for row in csv.DictReader(handle, delimiter='\t')}

    candidates = []
    with gzip.open(species_table, 'rt') as handle:
        for taxid, organism, name, assembly, *_ in csv.reader(handle, delimiter='\t'):
            lin = lineage(taxid, parent, rank, merged)
            if organism not in stats or not lin['euk']:
                continue
            core_share = float(stats[organism]['core_share'])
            candidates.append(dict(
                source      = 'orthodb_v12',
                id          = organism,
                taxid       = taxid,
                name        = name,
                data_type   = 'genome',
                assembly    = assembly,
                genes       = stats[organism]['genes'],
                core_share  = core_share,
                sort_key    = (0 if core_share >= min_core else 2, -core_share),
                lin         = lin,
                ))
    return candidates


def eukprot_candidates(
    eukprot_table:      str,
    taxonomy:           tuple,
    orthodb_species:    set,
    ) ->                list:
    """EukProt data sets mapped to NCBI by species name, else genus, else the clade they belong to (first word of the name,
    then EukProt's own taxogroups: unidentified lineages such as 'Picozoa sp.' have no species or genus), leaving out species
    OrthoDB has."""

    parent, rank, _, by_name, merged = taxonomy
    candidates = []
    with open(eukprot_table, encoding='latin-1') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            species = row['Name_to_Use'].replace('_', ' ')
            genus   = row['Genus_UniEuk'].strip('"')
            clades  = [row['Name_to_Use'].split('_')[0]] + [row[column].strip('"') for column in
                       ('Taxogroup2_UniEuk', 'Taxogroup1_UniEuk', 'Supergroup_UniEuk')]
            hits    = [taxid for taxid in by_name.get(species, []) + by_name.get(genus, [])
                       if lineage(taxid, parent, rank, merged)['euk']]
            # a clade is a coarser home than a genus: the first name that NCBI knows as a eukaryote
            for clade in ([] if hits else clades):
                hits = [taxid for taxid in by_name.get(clade, []) if lineage(taxid, parent, rank, merged)['euk']]
                if hits:
                    break
            if not hits:
                continue
            lin = lineage(hits[0], parent, rank, merged)
            if lin.get('species') in orthodb_species:
                continue
            candidates.append(dict(
                source      = 'eukprot_v3',
                id          = row['EukProt_ID'],
                taxid       = hits[0],
                name        = row['Name_to_Use'],
                data_type   = row['Data_Source_Type'],
                assembly    = '',
                genes       = '',
                core_share  = '',
                sort_key    = (1, EUKPROT_RANK.get(row['Data_Source_Type'], 5)),
                lin         = lin,
                ))
    return candidates
