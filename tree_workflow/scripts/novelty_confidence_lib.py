"""How much to trust a claim that a group of genomes is a new taxon.

A *claim* is a lineage of target genomes that assign_taxonomy_v5 called new at rank R (same placeholder name at R, novelty == R). Each
claim gets metrics from the tree, the reference taxonomy and optional per-genome tables, a transparent tier (high / moderate / low /
unsupported, with the checks that failed) and, if a model was fitted on leave-clade-out experiments, a calibrated probability that
the claim is true.

Metrics
-------
depth             share of established taxa of that rank (clean, >= 2 references) whose crown (last common ancestor of their references)
                  is shallower than where the lineage joins the references; 1 = the lineage joins deeper than every established taxon
support           the lower of the local support at the join node and at the lineage's own stem (FastTree, 0-1)
n_refs_join       references under the join node (how well sampled the neighbourhood is)
intruding_refs    references inside the lineage's own last common ancestor (> 0: the lineage is not a clade of its own)
occupancy         best marker occupancy among the lineage's genomes (optional)
coassemblies      independent co-assemblies in the lineage (optional)
stability         share of cutoff-perturbed re-runs in which the members are still called new at >= the claimed rank (optional)
rel_branch        median terminal branch of the lineage relative to the 95th percentile of reference tips (optional; > 1 = long-branch risk)

The join node is the nearest ancestor of the lineage's last common ancestor that has any reference below it. A claim is "true" when
the real novelty of its genomes is at least the claimed rank (over-calling is the error; under-calling is a weaker but true claim).
"""
import math
from bisect import bisect_right
from collections import Counter, defaultdict
from functools import reduce

import numpy as np

import assign_taxonomy_v5 as at

RANK_ORDER = {"known": 0, "species": 1, "genus": 2, "family": 3, "order": 4, "class": 5, "phylum": 6}
CLAIM_RANKS = ["species", "genus", "family", "order", "class", "phylum"]
CROWN_MIN_REFS = {"phylum": 5}          # others: 2

# a claim is HIGH when every assessable check passes, MODERATE when the looser set passes, otherwise LOW
# (on 40 leave-clade-out experiments the HIGH rule was right for 94% of claims, MODERATE for ~81%; see novelty_confidence.py)
THRESHOLDS = {
    "high": {"depth": 0.90, "support": 0.90, "n_refs_join": 3, "stability": 1.0, "occupancy": 0.50, "coassemblies": 2, "rel_branch": 1.0},
    "moderate": {"depth": 0.75, "support": 0.70, "n_refs_join": 3, "stability": 0.8, "occupancy": 0.30, "coassemblies": 1, "rel_branch": 1.5},
}
MIN_REFS_BY_RANK = {"species": 1, "genus": 2}          # a novel species is normally next to a single relative; higher ranks need a sampled neighbourhood
FEATURES = ["depth", "support", "log_refs", "occupancy", "rank_order", "rel_branch", "log_n", "band_pos"]


# --------------------------------------------------------------------------
# Tree indexing
# --------------------------------------------------------------------------
def index_tree(tree):
    """Add ``_depth`` (edges from the root) and ``_nref`` (reference leaves below) to every node."""
    for node in tree.preorder_node_iter():
        node._depth = 0 if node.parent_node is None else node.parent_node._depth + 1
    for node in tree.postorder_node_iter():
        if node.is_leaf():
            node._nref = 0 if getattr(node, "is_target", True) else 1
        else:
            node._nref = sum(child._nref for child in node.child_node_iter())


def lca(a, b):
    while a is not b:
        if a._depth > b._depth:
            a = a.parent_node
        elif b._depth > a._depth:
            b = b.parent_node
        else:
            a, b = a.parent_node, b.parent_node
    return a


def lca_all(nodes):
    return reduce(lca, nodes)


def support_of(node):
    """FastTree local support stored in the label of an internal node (before ``|RED_``), or None."""
    if node.is_leaf():
        return None
    name, _ = at.parse_node_label(node)
    try:
        return float(name)
    except ValueError:
        return None


# --------------------------------------------------------------------------
# Reference distributions
# --------------------------------------------------------------------------
def established_crowns(leaves, explicit, rank, min_purity=0.9):
    """Sorted RED of the crown of every clean established taxon of ``rank`` (database names only, not gap names)."""
    groups = defaultdict(list)
    for leaf in leaves:
        if not leaf.is_target:
            name = explicit.get(leaf.genome_id, {}).get(rank)
            if name:
                groups[name].append(leaf)
    crowns = []
    for members in groups.values():
        if len(members) < CROWN_MIN_REFS.get(rank, 2):
            continue
        crown = lca_all(members)
        if crown.red is not None and len(members) / max(crown._nref, 1) >= min_purity:
            crowns.append(crown.red)
    return sorted(crowns)


def depth_share(crowns, join_red, min_crowns=5):
    """Share of established crowns that are shallower (higher RED) than the join; None if too few taxa to say."""
    if join_red is None or len(crowns) < min_crowns:
        return None
    return (len(crowns) - bisect_right(crowns, join_red)) / len(crowns)


# --------------------------------------------------------------------------
# Claims
# --------------------------------------------------------------------------
def band_position(rank, join_red, cutoffs):
    """Where the join lies between the cutoff of the rank above (0) and the claimed rank's own cutoff (1): near 0 = barely new at this rank."""
    if join_red is None or not cutoffs or rank not in cutoffs:
        return None
    order = ["phylum", "class", "order", "family", "genus", "species"]
    i = order.index(rank)
    upper = cutoffs.get(order[i - 1], 0.0) if i > 0 else 0.0
    return (cutoffs[rank] - join_red) / max(cutoffs[rank] - upper, 1e-9)


def build_claims(tree, target_rows, explicit, occupancy=None, coassembly=None, branch=None, variants=None, cutoffs=None):
    """One dict per claim (rank, name, members, metrics). ``tree`` must already carry assign_taxonomy's annotations.
    cutoffs: the RED cutoffs used by the assignment (adds ``band_pos``).

    occupancy: genome -> share of alignment columns; coassembly: genome -> co-assembly id; branch: genome -> terminal branch length
    (reference tips give the scale); variants: {name: {genome: novelty}} from cutoff-perturbed re-runs.
    """
    index_tree(tree)
    leaves = {leaf.genome_id: leaf for leaf in tree.leaf_node_iter()}
    leaf_list = list(leaves.values())
    crowns = {rank: established_crowns(leaf_list, explicit, rank) for rank in CLAIM_RANKS}
    ref_branch95 = None
    if branch:
        ref_lengths = [branch[g] for g, leaf in leaves.items() if not leaf.is_target and g in branch]
        ref_branch95 = float(np.percentile(ref_lengths, 95)) if ref_lengths else None

    groups = defaultdict(list)
    for row in target_rows:
        novelty = row["novelty"]
        if novelty == "known" or novelty not in RANK_ORDER:
            continue
        name = at.parse_tax(row["taxonomy"]).get(novelty)
        groups[(novelty, name)].append(row["genome_id"])

    claims = []
    for (rank, name), members in sorted(groups.items(), key=lambda kv: (RANK_ORDER[kv[0][0]], str(kv[0][1]))):
        member_leaves = [leaves[g] for g in members if g in leaves]
        if not member_leaves:
            continue
        mrca = lca_all(member_leaves)
        intruding = mrca._nref
        join = mrca
        if intruding == 0:
            join = mrca.parent_node
            while join is not None and join._nref == 0:
                join = join.parent_node
        if join is None:                                   # no reference anywhere above: nothing to compare with
            join = tree.seed_node
        join_support, stem_support = support_of(join), (support_of(mrca) if mrca is not join else None)
        supports = [x for x in (join_support, stem_support) if x is not None]
        claim = {
            "rank": rank, "name": name, "n_genomes": len(members), "members": members,
            "join_red": join.red, "n_refs_join": join._nref, "intruding_refs": intruding,
            "support": min(supports) if supports else None,
            "depth": depth_share(crowns[rank], join.red), "n_crowns": len(crowns[rank]),
        }
        claim["log_refs"] = math.log1p(join._nref)
        claim["log_n"] = math.log1p(len(members))
        claim["rank_order"] = RANK_ORDER[rank]
        claim["band_pos"] = band_position(rank, join.red, cutoffs)
        if occupancy:
            values = [occupancy[g] for g in members if g in occupancy]
            claim["occupancy"] = max(values) if values else None
        if coassembly:
            claim["coassemblies"] = len({coassembly[g] for g in members if g in coassembly}) or None
        if branch and ref_branch95:
            lengths = [branch[g] for g in members if g in branch]
            claim["rel_branch"] = float(np.median(lengths)) / ref_branch95 if lengths else None
        if variants:
            hits = [RANK_ORDER.get(v.get(g, "known"), 0) >= RANK_ORDER[rank] for v in variants.values() for g in members]
            claim["stability"] = sum(hits) / len(hits) if hits else None
        claims.append(claim)
    return claims


# --------------------------------------------------------------------------
# Tiers
# --------------------------------------------------------------------------
_UPPER_IS_BAD = {"rel_branch"}


def _passes(name, value, limit):
    return value <= limit if name in _UPPER_IS_BAD else value >= limit


def assign_tier(claim, thresholds=THRESHOLDS):
    """(tier, failed_checks, not_assessed) for one claim."""
    if claim["intruding_refs"] > 0:
        return "unsupported", ["references inside the lineage"], []
    if claim["n_refs_join"] < 1:
        return "unsupported", ["no reference to compare with"], []
    missing = []
    results = {}
    for level in ("high", "moderate"):
        failed = []
        for check, limit in thresholds[level].items():
            if check == "n_refs_join":
                limit = MIN_REFS_BY_RANK.get(claim["rank"], limit)
            value = claim.get(check)
            if value is None:
                if check in ("depth", "support"):
                    failed.append(f"{check} unknown")           # the two core checks must be assessable
                else:
                    missing.append(check)
                continue
            if not _passes(check, value, limit):
                failed.append(f"{check} {value:.2f} {'>' if check in _UPPER_IS_BAD else '<'} {limit}")
        results[level] = failed
    missing = sorted(set(missing))
    if not results["high"]:
        return "high", [], missing
    if not results["moderate"]:
        return "moderate", results["high"], missing
    return "low", results["moderate"], missing


# --------------------------------------------------------------------------
# Calibration (logistic regression on leave-clade-out experiments)
# --------------------------------------------------------------------------
def design_matrix(claims, features=FEATURES):
    rows = []
    for c in claims:
        row = []
        for f in features:
            v = c.get(f)
            row.append(np.nan if v is None else float(v))
        rows.append(row)
    return np.array(rows, float)


def fit_logistic(X, y, l2=1.0, weights=None):
    """Standardised, L2-penalised logistic regression. Rows with a missing feature are dropped; optional per-row weights. Returns a model dict."""
    from scipy.optimize import minimize

    ok = ~np.isnan(X).any(axis=1)
    X, y = X[ok], np.asarray(y, float)[ok]
    sw = np.ones(len(y)) if weights is None else np.asarray(weights, float)[ok]
    mu, sd = X.mean(axis=0), X.std(axis=0)
    sd[sd == 0] = 1.0
    Z = np.c_[np.ones(len(X)), (X - mu) / sd]

    def loss(w):
        z = Z @ w
        return np.sum(sw * (np.logaddexp(0, z) - y * z)) + 0.5 * l2 * np.sum(w[1:] ** 2)

    def grad(w):
        p = 1 / (1 + np.exp(-(Z @ w)))
        g = Z.T @ (sw * (p - y))
        g[1:] += l2 * w[1:]
        return g

    w = minimize(loss, np.zeros(Z.shape[1]), jac=grad, method="L-BFGS-B").x
    return {"w": w, "mu": mu, "sd": sd, "n": int(len(X)), "positives": int(y.sum())}


def predict(model, X):
    """P(claim is true); NaN where a feature is missing."""
    X = np.asarray(X, float)
    ok = ~np.isnan(X).any(axis=1)
    out = np.full(len(X), np.nan)
    Z = np.c_[np.ones(ok.sum()), (X[ok] - model["mu"]) / model["sd"]]
    out[ok] = 1 / (1 + np.exp(-(Z @ model["w"])))
    return out


def auc(y, p):
    y, p = np.asarray(y, float), np.asarray(p, float)
    ok = ~np.isnan(p)
    y, p = y[ok], p[ok]
    pos, neg = p[y == 1], p[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    ranks = np.argsort(np.argsort(np.r_[pos, neg])) + 1.0
    return float((ranks[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def calibration_table(y, p, bins=(0, 0.5, 0.7, 0.9, 0.97, 1.0001)):
    y, p = np.asarray(y, float), np.asarray(p, float)
    rows = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        sel = (p >= lo) & (p < hi)
        rows.append({"p_low": lo, "p_high": min(hi, 1.0), "n": int(sel.sum()), "mean_predicted": float(p[sel].mean()) if sel.any() else None,
                     "observed_true": float(y[sel].mean()) if sel.any() else None})
    return rows
