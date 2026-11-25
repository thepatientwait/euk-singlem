#!/usr/bin/env python3
"""Assign taxonomy to every leaf of a RED-decorated tree.

Inputs (via snakemake):
  red_tree        phylorank RED-decorated newick (labels contain ``|RED=<value>``)
  red_cutoffs     JSON mapping rank -> median RED (phylorank ``.dict`` file)
  taxonomy        headerless TSV ``genome_id<TAB>taxonomy`` (database labels)

Outputs (TSV with header ``genome_id<TAB>taxonomy<TAB>novelty``; novelty = known / species / genus / ... / phylum):
  reference_taxonomy   leaves that had a database taxonomy
  target_taxonomy      leaves without one (new genomes), with placeholder names

Method
------
1. Leaves: parse database labels. A leaf with no rank below domain is a *target*.
2. Harmonise higher ranks: every name at rank R maps to a single parent chain
   (the majority among the reference leaves carrying that name; ties break
   alphabetically). Applied species -> class so the result is hierarchy-consistent.
3. Bottom-up: each node records, per rank, the single value shared by all
   reference leaves below it, or MIXED if they disagree. MIXED is sticky: it
   propagates to every ancestor and stops lower ranks from being assigned.
4. Top-down: nodes inherit from their parent, apply their own single-valued
   ranks (clearing lower inherited ranks when a rank changes), drop inherited
   ranks that are deeper than the node's RED allows, and mint placeholder names
   (``Parent_f3``, ``Genus sp_7``) for empty ranks at leaves and at internal
   nodes whose RED exceeds that rank's cutoff.

Known limitation / TODO
-----------------------
Polyphyletic database names are NOT split into ``Name_1``, ``Name_2`` ... any
more. The old splitting logic (exact-purity clades) fragmented clades because of
single mislabelled genomes and gave traversal-order-dependent suffixes. It was
removed pending a redesign; polyphyletic names are currently left as they are
(their node is MIXED, so targets inside them are named by RED placeholders).
"""

import json
import re
from collections import Counter, defaultdict

import dendropy
import polars as pl

from log_redirect import redirect_to_snakemake_log

# send this rule's stdout/stderr to its log: file
redirect_to_snakemake_log()

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
PREFIXES = {rank: f"{rank[0]}__" for rank in RANKS}
DEFAULT_DOMAIN = "Eukarya"

MIXED = object()  # sentinel: descendants disagree at this rank

_RED_RE = re.compile(r"\|RED_(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)")


# --------------------------------------------------------------------------
# Taxonomy string helpers
# --------------------------------------------------------------------------
def parse_tax(tax_str):
    """'d__X;p__Y;...' -> {'domain': 'X', 'phylum': 'Y', ...}; blank ranks omitted."""
    parsed = {}
    for chunk in (tax_str or "").split(";"):
        chunk = chunk.strip()
        for rank, prefix in PREFIXES.items():
            if chunk.startswith(prefix):
                value = chunk[len(prefix):].strip()
                if value:
                    parsed[rank] = value
                break
    return parsed


NOVELTY_RANKS = RANKS[1:]   # domain is never a placeholder


def novelty_of(assigned):
    """How new a leaf's lineage is: the highest rank such that it and every rank below it is a new (placeholder) taxon.

    ``known`` when the species itself has a database name; ``species`` when only the species is new; ... ``phylum`` when
    everything from phylum down is new. Replaces the old re-parsing of placeholder names from the lineage string.
    """
    novelty = "known"
    for rank in reversed(NOVELTY_RANKS):
        if isinstance(assigned.get(rank), Placeholder):
            novelty = rank
        else:
            break
    return novelty


def format_tax(tax):
    return ";".join(f"{PREFIXES[rank]}{tax.get(rank, '')}" for rank in RANKS)


def nearest_ancestor(tax, rank):
    """Closest populated rank above ``rank`` -> (rank, value); (None, 'unk') if none."""
    for i in range(RANKS.index(rank) - 1, -1, -1):
        value = tax.get(RANKS[i])
        if value:
            return RANKS[i], value
    return None, "unk"


# --------------------------------------------------------------------------
# Tree preparation
# --------------------------------------------------------------------------
def parse_node_label(node):
    """Return (name, red) for a node from its label / taxon label."""
    raw = node.label
    if raw is None and node.taxon is not None:
        raw = node.taxon.label
    raw = (raw or "").replace("'", "")
    red_match = _RED_RE.search(raw)
    red = float(red_match.group(1)) if red_match else None
    return raw.split("|RED_")[0], red


def read_red_tree(newick_text):
    # '=' inside labels is awkward for newick readers, so normalise it first.
    return dendropy.Tree.get(
        data=newick_text.replace("|RED=", "|RED_"),
        schema="newick",
        preserve_underscores=True,
    )


def report_negative_branches(tree):
    """Number and extent of negative branch lengths in the RED tree (printed to the log).

    PhyloRank rewrites branch lengths as differences between median RED values over several
    rootings, which can be negative where RED is not monotone along a path. The lengths are
    not divergences; assignment uses the RED value stored on each node, which is unaffected.
    Returns (count, most_negative).
    """
    negative = [e.length for e in tree.preorder_edge_iter() if e.length is not None and e.length < 0]
    if negative:
        print(f"NOTE: {len(negative)} branches have negative length in the PhyloRank RED tree "
              f"(most negative {min(negative):.4f}, total {sum(negative):.4f}). These are artefacts of "
              "PhyloRank's RED rescaling; branch lengths are ignored and node RED values are used (made monotone, see below).")
    else:
        print("No negative branch lengths in the RED tree.")
    return len(negative), (min(negative) if negative else 0.0)


def annotate_leaves(tree, known_tax):
    """Set genome_id / is_target / strict (rank -> value) / red on every leaf."""
    leaves = []
    seen = set()
    for leaf in tree.leaf_node_iter():
        genome_id, _ = parse_node_label(leaf)
        if genome_id in seen:
            raise ValueError(f"Duplicate leaf name in tree: {genome_id}")
        seen.add(genome_id)

        strict = parse_tax(known_tax.get(genome_id, ""))
        strict.pop("domain", None)  # domain is not informative here
        leaf.genome_id = genome_id
        leaf.is_target = not strict
        leaf.strict = strict
        leaf.red = 1.0
        leaves.append(leaf)
    return leaves


# --------------------------------------------------------------------------
# Step 2: hierarchy-consistent higher ranks
# --------------------------------------------------------------------------
def harmonise_higher_ranks(leaves):
    """Give every name at rank R one parent chain (majority among reference leaves).

    Goes species -> class so that after each pass all groups at that rank are
    internally consistent and stay so in later (higher-rank) passes. Blank higher
    ranks of grouped leaves are filled with the majority value.
    Returns {rank: number of leaf labels changed or filled}.
    """
    references = [leaf for leaf in leaves if not leaf.is_target]
    changes = Counter()

    for idx in range(len(RANKS) - 1, 1, -1):  # species .. class (phylum needs a parent: domain)
        rank = RANKS[idx]
        groups = defaultdict(list)
        for leaf in references:
            name = leaf.strict.get(rank)
            if name:
                groups[name].append(leaf)

        for name in sorted(groups):
            members = groups[name]
            for high_rank in RANKS[1:idx]:
                values = Counter(m.strict[high_rank] for m in members if m.strict.get(high_rank))
                if not values:
                    continue
                winner = min(values, key=lambda v: (-values[v], v))
                for member in members:
                    if member.strict.get(high_rank) != winner:
                        member.strict[high_rank] = winner
                        changes[high_rank] += 1
    return dict(changes)


# --------------------------------------------------------------------------
# Step 3: bottom-up strict state
# --------------------------------------------------------------------------
def annotate_internal_nodes(tree, mixed_purity=None, mixed_min_refs=20):
    """Set node.state (rank -> value | MIXED) and node.red for every node.

    A rank is absent from ``state`` when no reference leaf below has a value
    (no information, distinct from MIXED). MIXED is sticky and, as soon as it
    occurs, lower ranks are left unset.

    A node whose state is MIXED at some rank also gets ``node.mixed``: a dict with the
    rank, the majority name there (ties: alphabetical), its count, the number of
    reference leaves with a value at that rank and a summary of the other names.
    Per-rank name counts are merged up the tree (small into large), so this is cheap.
    """
    for node in tree.postorder_node_iter():
        node.mixed = None
        if node.is_leaf():
            node.state = dict(node.strict)
            node._counts = {rank: Counter([value]) for rank, value in node.strict.items()}
            node._size = 1
            continue

        _, node.red = parse_node_label(node)

        children = list(node.child_node_iter())
        biggest = max(children, key=lambda c: c._size)
        counts = biggest._counts
        for child in children:
            if child is biggest:
                continue
            for rank, counter in child._counts.items():
                counts.setdefault(rank, Counter()).update(counter)
        node._counts = counts
        node._size = sum(c._size for c in children)
        for child in children:
            del child._counts  # the largest child's counters now belong to this node

        state = {}
        for rank in RANKS:
            merged = None
            for child in children:
                value = child.state.get(rank)
                if value is None:
                    continue
                if merged is None:
                    merged = value
                elif merged != value:
                    merged = MIXED
                    break
            if merged is None:
                continue
            if merged is MIXED and mixed_purity is not None:
                counter = counts[rank]
                top_name, top_n = max(counter.items(), key=lambda kv: (kv[1], kv[0]))
                if sum(counter.values()) >= mixed_min_refs and top_n / sum(counter.values()) >= mixed_purity:
                    merged = top_name      # a handful of mislabelled references do not make a big clade ambiguous
            state[rank] = merged
            if merged is MIXED:
                counter = counts[rank]
                ordered = sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))
                node.mixed = {
                    "rank": rank,
                    "majority": ordered[0][0],
                    "majority_count": ordered[0][1],
                    "n_reference": sum(counter.values()),
                    "others": ";".join(f"{name}:{n}" for name, n in ordered[1:6])
                              + (f";+{len(ordered) - 6} more" if len(ordered) > 6 else ""),
                }
                break
        node.state = state


def enforce_monotone_red(tree):
    """Make RED non-decreasing from the root to the tips; returns the number of nodes raised.

    PhyloRank's RED is the median over several rootings, which need not rise from a parent to
    its child (that is also what produces negative branch lengths in the RED tree). A child
    that is less diverged than its parent is meaningless for rank assignment, so each node's
    RED is raised to at least its nearest ancestor's. Only the node RED values are used here,
    never PhyloRank's rewritten branch lengths.
    """
    changed = 0
    for node in tree.preorder_node_iter():
        if node.is_leaf() or node.red is None:
            continue
        ancestor = node.parent_node
        while ancestor is not None and getattr(ancestor, "red", None) is None:
            ancestor = ancestor.parent_node
        if ancestor is not None and node.red < ancestor.red:
            node.red = ancestor.red
            changed += 1
    return changed


# --------------------------------------------------------------------------
# Step 4: top-down assignment
# --------------------------------------------------------------------------
def apply_state(assigned, state):
    """Apply a node's single-valued ranks; a changed rank invalidates all lower ranks."""
    for idx, rank in enumerate(RANKS):
        value = state.get(rank)
        if value is MIXED:
            break
        if value is None:
            continue
        if assigned.get(rank) != value:
            assigned[rank] = value
            for lower in RANKS[idx + 1:]:
                assigned.pop(lower, None)


def truncate_by_red(assigned, red, red_cutoffs, phylum_floor=None):
    """Drop inherited ranks deeper than the node's RED supports.

    The deepest rank whose cutoff is below ``red`` is kept; ranks below it are removed.
    The phylum is the exception, because its cutoff (the median RED of phyla) is a poor boundary: established
    phyla span a wide RED range (see ``phylum_red_floor``).
      * ``red`` at or above the phylum cutoff: nothing special.
      * between the phylum floor and the phylum cutoff (or below the cutoff when there is no floor): the node is
        older than a typical phylum, so every rank below the phylum is removed, but the phylum label is kept (we
        do not claim a new phylum on the strength of the median cutoff alone).
      * below the phylum floor (given): the node is deeper than any established phylum, so the phylum goes too
        and a leaf below gets a new phylum.
    Before 2026-11-10 this case ("node older than the phylum cutoff") kept EVERY inherited label, down to the
    species, so a target beside a single reference at a deep node was called the same species as that reference.
    """
    if red is None:
        return
    if phylum_floor is not None and red < phylum_floor:
        keep = 0                                   # keep only the domain
    else:
        allowed = [i for i, rank in enumerate(RANKS)
                   if red_cutoffs.get(rank) is not None and red > red_cutoffs[rank]]
        keep = allowed[-1] if allowed else RANKS.index("phylum")
    for rank in RANKS[keep + 1:]:
        assigned.pop(rank, None)


class Placeholder:
    """A not-yet-numbered name for a new taxon (``Parent_f3`` / ``Genus sp_7``).

    Placeholders are created wherever a node needs a new taxon but are only
    numbered when a leaf that actually uses them is written out, so the numbers
    in the output have no gaps. ``parent`` is the nearest populated rank above
    (a str, or another Placeholder that is resolved first).
    """

    __slots__ = ("rank", "ancestor_rank", "parent", "name")

    def __init__(self, rank, ancestor_rank, parent):
        self.rank = rank
        self.ancestor_rank = ancestor_rank
        self.parent = parent
        self.name = None


def resolve_name(value, counters, used_names):
    """str -> itself; Placeholder -> its (lazily allocated) unique name."""
    if not isinstance(value, Placeholder):
        return value
    if value.name is None:
        prefix = resolve_name(value.parent, counters, used_names)
        key = (value.ancestor_rank, prefix, value.rank)
        while True:
            counters[key] += 1
            n = counters[key]
            if value.rank == "species":
                name = f"{prefix} sp_{n}"
            else:
                code = f"{value.rank[0]}{n}"
                name = f"{prefix}_{code}" if prefix != "unk" else code
            if name not in used_names[value.rank]:  # never reuse a database name
                used_names[value.rank].add(name)
                value.name = name
                break
    return value.name


def resolve_mixed(node, assigned, red_cutoffs, phylum_floor=None):
    """Name a MIXED node by the majority of its reference leaves when it is too shallow to be
    several taxa at the rank it is mixed at (RED above that rank's cutoff).

    Returns the report row, or None when nothing was applied. A changed rank invalidates the
    lower inherited ranks, as in apply_state.
    """
    info = node.mixed
    if info is None or node.red is None:
        return None
    rank = info["rank"]
    cutoff = red_cutoffs.get(rank)
    if rank == "phylum" and phylum_floor is not None:
        cutoff = phylum_floor                      # between the floor and the median cutoff a mixed node is still named, not new
    if cutoff is None or node.red <= cutoff:
        return None
    if assigned.get(rank) != info["majority"]:
        assigned[rank] = info["majority"]
        for lower in RANKS[RANKS.index(rank) + 1:]:
            assigned.pop(lower, None)
    return {"red": node.red, **info}


def assign_top_down(tree, red_cutoffs, used_names, phylum_floor=None):
    counters = defaultdict(int)
    reference, target = [], []
    mixed_nodes = []

    for node in tree.preorder_node_iter():
        parent = node.parent_node
        assigned = dict(parent.assigned) if parent is not None else {}
        apply_state(assigned, node.state)
        row = resolve_mixed(node, assigned, red_cutoffs, phylum_floor)
        if row is not None:
            mixed_nodes.append(row)
        if parent is None:
            assigned.setdefault("domain", DEFAULT_DOMAIN)
        truncate_by_red(assigned, node.red, red_cutoffs, phylum_floor)

        is_leaf = node.is_leaf()
        for rank in RANKS:
            if assigned.get(rank):
                continue
            cutoff = red_cutoffs.get(rank)
            if is_leaf or (node.red is not None and cutoff is not None and node.red > cutoff):
                ancestor_rank, parent = nearest_ancestor(assigned, rank)
                assigned[rank] = Placeholder(rank, ancestor_rank, parent)

        node.assigned = assigned
        if is_leaf:
            names = {rank: resolve_name(assigned[rank], counters, used_names) for rank in RANKS if rank in assigned}
            leaf_row = {"genome_id": node.genome_id, "taxonomy": format_tax(names), "novelty": novelty_of(assigned)}
            (target if node.is_target else reference).append(leaf_row)

    return reference, target, mixed_nodes


# --------------------------------------------------------------------------
# Orchestration / IO
# --------------------------------------------------------------------------
# --------------------------------------------------------------------------
# Unannotated ranks of the reference genomes ("database gaps")
# --------------------------------------------------------------------------
GAP_RANKS = ["phylum", "class", "order", "family", "genus"]
INFORMAL_RANKS = {"clade", "no_rank"}
# NCBI bucket names that are not real groups: never used to name a rank
_BUCKET_NAME = re.compile(r"unclassified|incertae sedis|environmental sample|uncultured|\bsp\.|mixed", re.IGNORECASE)


def _ref_counts(tree, rank):
    """Per node: number of reference leaves below, and how many of them carry ``rank``."""
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            is_ref = not node.is_target
            node._n_ref = int(is_ref)
            node._n_named = int(is_ref and bool(node.strict.get(rank)))
        else:
            children = list(node.child_node_iter())
            node._n_ref = sum(c._n_ref for c in children)
            node._n_named = sum(c._n_named for c in children)


def _gap_units(tree, rank, threshold):
    """Maximal clades whose references all lack ``rank`` and that are at least as young as ``threshold`` (RED).

    A clade older than the threshold may hold several taxa of that rank, so it is split further; a lone reference is its own unit.
    """
    units, stack = [], [tree.seed_node]
    while stack:
        node = stack.pop()
        if node._n_ref == 0:
            continue
        if node._n_named == 0 and (node.is_leaf() or (node.red is not None and node.red >= threshold)):
            units.append(node)
        elif not node.is_leaf():
            stack.extend(reversed(list(node.child_node_iter())))
    return units


def _common_prefix(lists):
    prefix = []
    for column in zip(*lists):
        if len(set(column)) != 1:
            break
        prefix.append(column[0])
    return prefix


def uniting_clade(members, rank, lineages, clade_index):
    """An existing NCBI clade name that unites ``members`` and can stand for a taxon of ``rank``.

    Candidates are the informal clades (``clade`` / ``no rank``) shared by every member that sit below the members' named higher
    ranks and above their named lower ranks. The highest candidate wins provided it is clean: no reference in the whole tree that
    belongs to it already has a name at ``rank`` (otherwise it would swallow an established taxon) and the name is not in use.
    Returns the name or None.
    """
    chains = [lineages.get(m.genome_id) for m in members]
    if not chains or any(not c for c in chains):
        return None
    prefix = _common_prefix([[name for name, _ in c] for c in chains])
    ranks_of = {name: r for name, r in chains[0]}
    idx = RANKS.index(rank)
    start = 0
    for higher in RANKS[1:idx]:                       # candidates must lie below the deepest named higher rank
        names = {m.strict.get(higher) for m in members}
        if len(names) == 1 and None not in names:
            name = next(iter(names))
            if name not in prefix:
                return None
            start = max(start, prefix.index(name) + 1)
    lower_names = {m.strict.get(r) for m in members for r in RANKS[idx + 1:]} - {None}
    stop = next((i for i, name in enumerate(prefix) if name in lower_names), len(prefix))   # ... and above the named lower ranks
    for name in prefix[start:stop]:
        if ranks_of.get(name) not in INFORMAL_RANKS or _BUCKET_NAME.search(name):
            continue
        if any(leaf.strict.get(rank) for leaf in clade_index.get(name, ())) or name in clade_index.get("__used__", {}).get(rank, ()):
            continue
        return name
    return None


def fill_reference_gaps(tree, leaves, red_cutoffs, phylum_floor=None, lineages=None, kingdom_info=None):
    """Give reference genomes with a blank rank a database-level name, so that targets near them are not called new there.

    The NCBI/JGI taxonomy leaves some ranks blank (e.g. Bigyra and Cryptophyceae have a class but no phylum). Those blanks used to become
    placeholders that counted as novelty. For each rank in GAP_RANKS, top to bottom, every maximal clade of references that all lack the
    rank (and is young enough to be one taxon of it) is named:
      1. by an existing NCBI clade that unites its members (``uniting_clade``), or
      2. if the clade has a single named lower-rank taxon, after it (``Bigyra_p``), or
      3. by a generic placeholder named after the nearest named higher taxon, else the clade's kingdom group, else Eukarya (``Fungi_p3``),
         numbered in the order of the clade's first genome so that names do not depend on the tree layout.
    Returns the list of gap rows (rank, name, source, n_refs, red, first_genome). Names are stored in ``leaf.strict`` like database names.
    Every name is given to exactly one clade, so a database taxon that is split over several clades by the tree (polyphyly) can end up with more
    than one gap name at the rank above; database names themselves are never touched.
    """
    lineages = lineages or {}
    rows = []
    used = {rank: set() for rank in RANKS}
    for leaf in leaves:
        for rank, value in leaf.strict.items():
            used[rank].add(value)
    refs = [leaf for leaf in leaves if not leaf.is_target]
    clade_index = defaultdict(list)
    for leaf in refs:
        for name, _ in lineages.get(leaf.genome_id, ()):
            clade_index[name].append(leaf)
    for rank in GAP_RANKS:
        _ref_counts(tree, rank)
        threshold = red_cutoffs.get(rank, 0.0)
        if rank == "phylum" and phylum_floor is not None:
            threshold = phylum_floor
        units = _gap_units(tree, rank, threshold)
        planned = []
        for unit in units:
            members = [l for l in unit.leaf_iter() if not l.is_target]
            if not any(m.strict.get(r) for m in members for r in RANKS[RANKS.index(rank) + 1:]):
                continue                                  # nothing named below the rank: not a database gap but an unlabelled lineage
            planned.append((min(m.genome_id for m in members), unit, members))
        counters = defaultdict(int)
        for first, unit, members in sorted(planned, key=lambda t: t[0]):
            clade_index["__used__"] = used
            name, source = uniting_clade(members, rank, lineages, clade_index), "ncbi_clade"
            if name is None:
                source = "subclade"
                for lower in RANKS[RANKS.index(rank) + 1:]:
                    values = {m.strict.get(lower) for m in members}
                    if len(values) == 1 and None not in values:
                        name = f"{next(iter(values))}_{rank[0]}"
                        break
            if name is None or name in used[rank]:
                source = "generic"
                parent = None
                for higher in reversed(RANKS[1:RANKS.index(rank)]):
                    values = {m.strict.get(higher) for m in members}
                    if len(values) == 1 and None not in values:
                        parent = next(iter(values))
                        break
                if parent is None:
                    kingdoms = {(kingdom_info or {}).get(m.genome_id, ("",))[0] for m in members}
                    parent = next(iter(kingdoms)) if len(kingdoms) == 1 and "" not in kingdoms else "Eukarya"
                parent = parent.replace(" ", "_")
                while True:
                    counters[(rank, parent)] += 1
                    name = f"{parent}_{rank[0]}{counters[(rank, parent)]}"
                    if name not in used[rank]:
                        break
            used[rank].add(name)
            for m in members:
                m.strict[rank] = name
            rows.append({"rank": rank, "name": name, "source": source, "n_refs": len(members), "red": unit.red if unit.red is not None else 1.0, "first_genome": first})
    return rows


# --------------------------------------------------------------------------
# Kingdom: annotation only
# --------------------------------------------------------------------------
def assign_kingdom(tree, leaves, kingdom_info, min_purity=0.95):
    """Kingdom-level group of every leaf. Not a taxonomic rank here: no RED cutoff, no placeholder, no novelty.

    References take the group from the taxonomy query (``kingdom_info``: genome -> (name, source)). A target (or a reference with none)
    takes the group of the references under its nearest ancestor that has any, if at least ``min_purity`` of them agree; otherwise it
    stays blank. Returns rows (genome_id, kingdom, source, purity, n_refs, attach_red).
    """
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            known = None if node.is_target else kingdom_info.get(node.genome_id)
            node._kc = Counter([known[0]]) if known and known[0] else Counter()
        else:
            counter = Counter()
            for child in node.child_node_iter():
                counter.update(child._kc)
            node._kc = counter
    rows = []
    for leaf in leaves:
        own = None if leaf.is_target else kingdom_info.get(leaf.genome_id)
        if own and own[0]:
            rows.append({"genome_id": leaf.genome_id, "kingdom": own[0], "source": f"database:{own[1]}", "purity": 1.0, "n_refs": 1, "attach_red": 1.0})
            continue
        node = leaf.parent_node
        while node is not None and not node._kc:
            node = node.parent_node
        if node is None:
            rows.append({"genome_id": leaf.genome_id, "kingdom": "", "source": "none", "purity": 0.0, "n_refs": 0, "attach_red": None})
            continue
        name, count = max(node._kc.items(), key=lambda kv: (kv[1], kv[0]))
        total = sum(node._kc.values())
        purity = count / total
        ok = purity >= min_purity
        rows.append({"genome_id": leaf.genome_id, "kingdom": name if ok else "", "source": "inferred" if ok else "ambiguous", "purity": purity, "n_refs": total, "attach_red": node.red})
    return rows


def check_reference_labels_kept(leaves, reference_rows, explicit=None):
    """Every reference genome keeps each database name it had (after harmonising higher ranks).

    ``explicit`` is genome -> the names it had before blank ranks were named (defaults to the leaves' current names). Only blank
    ranks may be filled (with a majority name, a database-gap name or a placeholder). If a named rank changed, a
    database name would have been merged into another or split, which this method must never do.
    Returns the number of blank ranks that were filled; raises ValueError on any changed name.
    """
    expected = explicit or {leaf.genome_id: leaf.strict for leaf in leaves if not leaf.is_target}
    changed, filled = [], 0
    for row in reference_rows:
        got = parse_tax(row["taxonomy"])
        for rank, name in expected[row["genome_id"]].items():
            if got.get(rank) != name:
                changed.append((row["genome_id"], rank, name, got.get(rank)))
        filled += sum(1 for rank in RANKS[1:] if rank not in expected[row["genome_id"]] and got.get(rank))
    if changed:
        raise ValueError(f"{len(changed)} reference database names were changed by the assignment "
                         f"(genome, rank, before, after), e.g. {changed[:5]}")
    return filled


def phylum_red_crowns(tree, leaves, min_refs=5, min_purity=0.95):
    """RED of the crown (last common ancestor) of every well-sampled, clean reference phylum: {phylum: (red, n_refs)}.

    Clean = at least ``min_purity`` of the reference leaves under the crown carry that phylum (polyphyletic or
    ambiguous labels are skipped). Needs annotate_internal_nodes and enforce_monotone_red to have run.
    """
    by_phylum = defaultdict(list)
    for leaf in leaves:
        if not leaf.is_target and leaf.strict.get("phylum"):
            by_phylum[leaf.strict["phylum"]].append(leaf)
    ref_phylum = {id(leaf): leaf.strict.get("phylum") for leaf in leaves if not leaf.is_target}
    crowns = {}
    for phylum, members in by_phylum.items():
        if len(members) < min_refs:
            continue
        common = None                                   # ancestors shared by every member, tip -> root; the first is the crown
        for leaf in members:
            chain = []
            node = leaf
            while node is not None:
                chain.append(node)
                node = node.parent_node
            common = chain if common is None else [n for n in common if n in set(chain)]
        crown = common[0]
        below = [l for l in crown.leaf_iter() if id(l) in ref_phylum]
        purity = sum(1 for l in below if ref_phylum[id(l)] == phylum) / len(below)
        if purity >= min_purity and crown.red is not None:
            crowns[phylum] = (crown.red, len(members))
    return crowns


def phylum_red_floor(crowns, quantile=0.0):
    """The RED below which a lineage is deeper than the established reference phyla of this tree.

    The median phylum cutoff is not a boundary: well-supported phyla have crown REDs from ~0.3 to ~0.8 in the
    20 Oct tree. The floor is a low quantile of those crown REDs (0 = the deepest established phylum), so a new
    phylum is only claimed for lineages that branch off deeper than anything already accepted as a phylum.
    Returns None when there are too few usable phyla.
    """
    values = sorted(red for red, _ in crowns.values())
    if len(values) < 5:
        return None
    pos = quantile * (len(values) - 1)
    lo, hi = int(pos), min(int(pos) + 1, len(values) - 1)
    return values[lo] + (values[hi] - values[lo]) * (pos - lo)


def assign_taxonomy(tree, known_tax, red_cutoffs, phylum_floor_quantile=None, lineages=None, kingdom_info=None, mixed_purity=None, fill_gaps=True):
    """Run the full method on a dendropy tree. Returns (reference_rows, target_rows, stats).

    phylum_floor_quantile: None keeps the median phylum cutoff as the only phylum rule (a node older than it keeps the
    phylum label but nothing below). A number in [0, 1] derives a phylum RED floor from the reference phyla of this tree
    (see phylum_red_floor) and calls a new phylum only below it.
    lineages: genome -> [(name, rank), ...] NCBI ancestors below Eukaryota; lets blank reference ranks be named by an existing clade.
    kingdom_info: genome -> (kingdom, source); when given, stats["kingdom_rows"] holds the kingdom of every leaf.
    mixed_purity: e.g. 0.99 lets a clade whose references agree at that share keep the majority label instead of becoming MIXED.
    fill_gaps: name blank reference ranks at database level (False reproduces the old behaviour, where they became placeholders that count as novelty).
    """
    leaves = annotate_leaves(tree, known_tax)
    changes = harmonise_higher_ranks(leaves)
    annotate_internal_nodes(tree, mixed_purity)
    red_raised = enforce_monotone_red(tree)
    crowns = phylum_red_crowns(tree, leaves)              # from the database's own phylum labels, before any gap is filled
    floor = None if phylum_floor_quantile is None else phylum_red_floor(crowns, phylum_floor_quantile)
    explicit = {leaf.genome_id: dict(leaf.strict) for leaf in leaves if not leaf.is_target}
    gaps = fill_reference_gaps(tree, leaves, red_cutoffs, floor, lineages, kingdom_info) if fill_gaps else []
    annotate_internal_nodes(tree, mixed_purity)
    enforce_monotone_red(tree)

    used_names = {rank: set() for rank in RANKS}
    for leaf in leaves:
        for rank, value in leaf.strict.items():
            used_names[rank].add(value)

    reference, target, mixed_nodes = assign_top_down(tree, red_cutoffs, used_names, floor)
    filled = check_reference_labels_kept(leaves, reference, explicit)
    kingdom_rows = assign_kingdom(tree, leaves, kingdom_info) if kingdom_info is not None else None
    stats = {
        "reference_blank_ranks_filled": filled,
        "gaps": gaps,
        "explicit": explicit,
        "kingdom_rows": kingdom_rows,
        "leaves": len(leaves),
        "reference": len(reference),
        "target": len(target),
        "harmonised_changes": changes,
        "red_raised_to_parent": red_raised,
        "phylum_floor": floor,
        "phylum_crowns": crowns,
        "mixed_nodes": mixed_nodes,
        "internal_nodes_without_red": sum(
            1 for n in tree.internal_nodes() if n.red is None
        ),
    }
    return reference, target, stats


def load_red_cutoffs(path):
    with open(path) as handle:
        cutoffs = json.load(handle)
    unknown = set(cutoffs) - set(RANKS)
    if unknown:
        raise ValueError(f"Unknown ranks in RED cutoffs {path}: {sorted(unknown)}")
    return {rank: float(value) for rank, value in cutoffs.items() if value is not None}


def load_known_taxonomy(path):
    frame = pl.read_csv(
        path,
        separator="\t",
        has_header=False,
        new_columns=["genome_id", "taxonomy"],
        schema_overrides={"genome_id": pl.Utf8, "taxonomy": pl.Utf8},
        quote_char=None,
    ).with_columns(pl.col("taxonomy").fill_null(""))
    known = {}
    for genome_id, taxonomy in zip(frame["genome_id"], frame["taxonomy"]):
        if genome_id in known:
            raise ValueError(f"Duplicate genome in taxonomy file {path}: {genome_id}")
        known[genome_id] = taxonomy
    return known


def load_lineage_info(path):
    """lineage_info.tsv (genome_id, kingdom, kingdom_source, ncbi_lineage) -> (kingdom_info, lineages).

    kingdom_info: genome -> (kingdom, source), only for genomes with a kingdom. lineages: genome -> [(name, rank), ...] from the
    ``name:rank|name:rank`` column. Blank columns (taxonomy mapping from before they existed) give empty dicts.
    """
    # quotes are parsed: polars writes an empty string as ""
    frame = pl.read_csv(path, separator="\t", infer_schema_length=0)
    kingdoms, lineages = {}, {}
    for genome, kingdom, source, lineage in zip(frame["genome_id"], frame["kingdom"].fill_null(""), frame["kingdom_source"].fill_null(""), frame["ncbi_lineage"].fill_null("")):
        if kingdom:
            kingdoms[genome] = (kingdom, source)
        if lineage:
            lineages[genome] = [tuple(item.rsplit(":", 1)) for item in lineage.split("|")]
    return kingdoms, lineages


def write_gaps(rows, path):
    columns = ["rank", "name", "source", "n_refs", "red", "first_genome"]
    schema = {"rank": pl.Utf8, "name": pl.Utf8, "source": pl.Utf8, "n_refs": pl.Int64, "red": pl.Float64, "first_genome": pl.Utf8}
    pl.DataFrame({c: [r[c] for r in rows] for c in columns}, schema=schema).write_csv(path, separator="\t")


def write_kingdom(rows, path):
    schema = {"genome_id": pl.Utf8, "kingdom": pl.Utf8, "source": pl.Utf8, "purity": pl.Float64, "n_refs": pl.Int64, "attach_red": pl.Float64}
    pl.DataFrame(rows, schema=schema).write_csv(path, separator="\t")


def write_mixed_nodes(rows, path):
    columns = ["rank", "majority", "majority_count", "n_reference", "others", "red"]
    frame = pl.DataFrame({c: [r[c] for r in rows] for c in columns},
                         schema={"rank": pl.Utf8, "majority": pl.Utf8, "majority_count": pl.Int64,
                                 "n_reference": pl.Int64, "others": pl.Utf8, "red": pl.Float64})
    frame.sort(["rank", "n_reference"], descending=[False, True]).write_csv(path, separator="\t")


def write_rows(rows, path):
    schema = {"genome_id": pl.Utf8, "taxonomy": pl.Utf8, "novelty": pl.Utf8}
    pl.DataFrame(rows, schema=schema).write_csv(path, separator="\t")


def main():
    red_cutoffs = load_red_cutoffs(str(snakemake.input.red_cutoffs))
    known_tax = load_known_taxonomy(str(snakemake.input.taxonomy))
    with open(str(snakemake.input.red_tree)) as handle:
        tree = read_red_tree(handle.read())
    report_negative_branches(tree)

    kingdom_info, lineages = load_lineage_info(str(snakemake.input.lineage_info))
    floor_quantile = snakemake.params.get("phylum_floor_quantile")
    mixed_purity = snakemake.params.get("mixed_purity")
    print(f"phylum_floor_quantile={floor_quantile}, mixed_purity={mixed_purity}; {len(kingdom_info)} genomes with a kingdom, {len(lineages)} with NCBI clade names.")
    reference, target, stats = assign_taxonomy(tree, known_tax, red_cutoffs, phylum_floor_quantile=floor_quantile,
                                               lineages=lineages, kingdom_info=kingdom_info, mixed_purity=mixed_purity)
    if stats["phylum_floor"] is not None:
        print(f"Phylum RED floor {stats['phylum_floor']:.3f} (from {len(stats['phylum_crowns'])} clean reference phyla; median cutoff {red_cutoffs.get('phylum')}).")

    tree_ids = {r["genome_id"] for r in reference} | {r["genome_id"] for r in target}
    missing_from_tree = len(set(known_tax) - tree_ids)
    if missing_from_tree:
        print(f"NOTE: {missing_from_tree} genomes in the taxonomy file are not in the tree.")
    if stats["harmonised_changes"]:
        print(f"Harmonised higher-rank labels (leaf labels changed, by rank): {stats['harmonised_changes']}")
    if stats["red_raised_to_parent"]:
        print(f"WARNING: RED raised to the parent's value on {stats['red_raised_to_parent']} nodes: the RED tree was not "
              "made monotone (monotone_red_tree.py in rule phylorank_red did not run on this tree).")
    if stats["internal_nodes_without_red"]:
        print(f"WARNING: {stats['internal_nodes_without_red']} internal nodes have no RED value.")

    print(f"Reference check passed: no database name changed ({stats['reference_blank_ranks_filled']} blank ranks filled).")
    mixed = stats["mixed_nodes"]
    write_mixed_nodes(mixed, str(snakemake.output.mixed_nodes))
    by_rank = Counter(r["rank"] for r in mixed)
    print(f"{len(mixed)} MIXED nodes were named by their majority label instead of a new placeholder "
          f"(by rank: {dict(by_rank)}); see {snakemake.output.mixed_nodes}.")

    gaps = stats["gaps"]
    write_gaps(gaps, str(snakemake.output.database_gaps))
    print(f"{len(gaps)} unannotated reference clades were named (by source: {dict(Counter(g['source'] for g in gaps))}; by rank: {dict(Counter(g['rank'] for g in gaps))}); "
          f"see {snakemake.output.database_gaps}.")
    write_kingdom(stats["kingdom_rows"], str(snakemake.output.kingdom))
    print(f"Kingdom-level group: {dict(Counter(r['source'].split(':')[0] for r in stats['kingdom_rows']))}.")

    write_rows(target, str(snakemake.output.target_taxonomy))
    print(f"Wrote {len(target)} target genomes.")
    write_rows(reference, str(snakemake.output.reference_taxonomy))
    print(f"Wrote {len(reference)} reference genomes.")


if __name__ == "__main__":
    main()
