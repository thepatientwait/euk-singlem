"""Choosing the marker set from OrthoFinder's groups without looking at taxonomy (no snakemake object, so tests can
import it).

Groups are {group: {species: copies}}; species are any hashable ids.
"""
# imports
# -------
import collections
import heapq
import math
import re


# functions
# ---------

def safe(
    name:   str,
    ) ->    str:
    """A gene name as OrthoFinder's tables write it (':' and other non-word characters become '_')."""

    return re.sub(r'[^\w.\-]', '_', name)


def usable_groups(
    copies:         dict,
    min_species:    int,
    min_single:     float,
    max_copies:     int,
    max_over:       float,
    ) ->            set:
    """Groups in >= min_species species, with one copy in >= min_single of them and more than max_copies in
    <= max_over of them."""

    return {group for group, per_species in copies.items()
            if len(per_species) >= min_species
            and sum(n == 1 for n in per_species.values()) >= min_single * len(per_species)
            and sum(n > max_copies for n in per_species.values()) <= max_over * len(per_species)}


def with_foreign(
    copies:     dict,
    foreign:    dict,
    ) ->        dict:
    """copies with one more copy for each species in foreign ({group: species that a foreign protein of the group was
    left out of}); one only, as transcriptomes hold a gene in many pieces."""

    return {group: per_species | {s: per_species.get(s, 0) + 1 for s in foreign.get(group, ())}
            for group, per_species in copies.items()}


def read_tree(
    newick: str,
    ) ->    tuple:
    """A rooted newick tree as ({(tip, tip): distance}, [clade as a set of tips, smallest first])."""

    distance, clades, stack = {}, [], []
    tips    = {}            # {tip: distance to the node last closed or read}
    closed  = False         # the last thing read was a ')', so a name is a node label
    for token in re.findall(r'[(),;]|:[^(),;]+|[^(),;:\s]+', newick):
        if token == '(':
            stack.append({})
            tips, closed = {}, False
        elif token in ',);':
            if stack:
                for a, x in stack[-1].items():
                    for b, y in tips.items():
                        distance[a, b] = distance[b, a] = x + y
                stack[-1].update(tips)
            tips, closed = {}, False
            if token == ')':
                tips, closed = stack.pop(), True
                clades.append(set(tips))
        elif token[0] == ':':
            tips = {tip: x + float(token[1:]) for tip, x in tips.items()}
        elif not closed:
            tips = {token: 0.0}
    return distance, sorted(clades, key=len)


def species_weights(
    species:    list,
    distance:   dict,
    scale:      float,
    ) ->        dict:
    """{species: weight}, mean 1: close relatives (tree distance well below scale) share the weight of one species, so a
    densely sampled clade does not count for more than a sparse one."""

    weight  = {a: 1 / (1 + sum(math.exp(-distance[a, b] / scale) for b in species if b != a)) for a in species}
    mean    = sum(weight.values()) / len(weight)
    return {a: w / mean for a, w in weight.items()}


def clade_fill(
    present:    set,
    clades:     list,
    ) ->        float:
    """Share of a group's clade that has the group; its clade is the smallest with >= 80% of its species (a stray
    species does not stretch it). Low = scattered over the tree: contamination, gene transfer or a split family."""

    clade = next(c for c in clades if len(c & present) >= 0.8 * len(present))
    return len(clade & present) / len(clade)


def private_groups(
    copies:         dict,
    clades:         list,
    min_species:    int,
    ) ->            dict:
    """{group: its clade, as a sorted tuple} of the groups in every species of a clade of < min_species and in no other
    species."""

    small   = {frozenset(clade) for clade in clades if 1 < len(clade) < min_species}
    return {group: tuple(sorted(per_species)) for group, per_species in copies.items()
            if frozenset(per_species) in small}


def select_markers(
    groups:     dict,
    weight:     dict,
    rivals:     dict,
    target:     int,
    penalty:    float,
    min_need:   int,
    ) ->        tuple:
    """Greedy cover: ([(group, gain, species still short)] in the order picked, {species: markers}).

    groups is {group: species it would be a marker for}. Each pick is the group with the highest gain: the weight of its
    species that have fewer than target markers, minus penalty times the weight of those that have enough. Broad
    groups therefore go first and smaller ones fill what is left. Groups with < min_need short species are left out,
    and so are rivals ({group: groups its members are confused with}) of a marker already picked."""

    n_markers   = dict.fromkeys(weight, 0)
    confused    = collections.defaultdict(set)
    for group, others in rivals.items():
        for other in others:
            confused[group].add(other)
            confused[other].add(group)

    def gain(group):
        short   = [s for s in groups[group] if n_markers[s] < target]
        full    = [s for s in groups[group] if n_markers[s] >= target]
        return sum(weight[s] for s in short) - penalty * sum(weight[s] for s in full), len(short)

    queue   = [(-gain(group)[0], group) for group in groups]
    heapq.heapify(queue)
    picked, taken = [], set()
    while queue:
        _, group    = heapq.heappop(queue)
        value, need = gain(group)
        # a gain only falls as species fill up, so a group that fails here cannot pass later
        if value <= 0 or need < min_need or confused[group] & taken:
            continue
        if queue and (-value, group) > queue[0]:
            heapq.heappush(queue, (-value, group))
            continue
        picked.append((group, value, need))
        taken.add(group)
        for species in groups[group]:
            n_markers[species] += 1
    return picked, n_markers
