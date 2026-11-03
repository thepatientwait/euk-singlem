#!/usr/bin/env python3
"""Choose marker genes greedily so that as many genomes as possible reach a target number of markers.

    select_markers.py PRESENCE.tsv --target 40 --max-markers 400 [--clades CLADES.tsv --alpha 0.5] --out order.tsv [--curve curve.tsv]

PRESENCE.tsv is long format, header ``genome_acc<TAB>marker`` (a row = the marker was found, completely, in the genome).
CLADES.tsv (optional) is ``genome_acc<TAB>clade``.

The question: out of thousands of candidate markers, which few hundred should be used so that **every genome carries about
``target`` of them**? This is multi-cover: a marker is worth the weighted number of genomes that carry it and still need
more markers. Picking the best marker, updating who still needs markers, and repeating is the standard greedy algorithm
(its result is within a logarithmic factor of the optimum). The gain of a marker can only fall as genomes fill up, so a
lazy priority queue re-evaluates only the markers near the top.

* A genome counts as *satisfied* once it carries ``min(target, markers available to it)``; genomes that no marker set can
  bring to ``target`` do not keep the loop running.
* ``--alpha`` weights genomes by ``clade size ** -alpha``: 0 treats every genome alike (big clades dominate the choice),
  1 gives every clade the same total weight (a rare clade is covered as well as a common one). Weights are normalised to
  mean 1.
* Because the output is an ordered list, "use N markers" is simply its first N rows; ``curve`` says what that buys
  (satisfied fraction, mean markers per genome, per clade).

``evaluate_order`` scores any given order the same way (for example BUSCO's 129 genes), so sets can be compared.
"""
import argparse
import csv
import gzip
import heapq
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


class Presence:
    """Genome x marker incidence kept as one sorted genome-index array per marker (memory ~ number of hits)."""

    def __init__(self, genomes, markers, columns):
        self.genomes = list(genomes)
        self.markers = list(markers)
        self.columns = columns           # list of int arrays, aligned with markers
        self.marker_index = {m: i for i, m in enumerate(self.markers)}
        self._available = None

    @classmethod
    def from_pairs(cls, pairs, genomes=None):
        """``pairs``: iterable of (genome, marker); duplicates are ignored. ``genomes`` fixes the genome universe
        (genomes without any marker stay in it, and can never be satisfied)."""
        by_marker = defaultdict(set)
        seen = []
        seen_set = set()
        for genome, marker in pairs:
            if genome not in seen_set:
                seen_set.add(genome)
                seen.append(genome)
            by_marker[marker].add(genome)
        universe = list(genomes) if genomes is not None else sorted(seen_set)
        index = {g: i for i, g in enumerate(universe)}
        markers = sorted(by_marker)
        columns = [np.array(sorted(index[g] for g in by_marker[m] if g in index), dtype=np.int32) for m in markers]
        return cls(universe, markers, columns)

    @classmethod
    def read(cls, path, genomes=None):
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt", newline="", encoding="utf-8") as handle:
            reader = csv.reader(handle, delimiter="\t")
            header = next(reader)
            if header[:2] != ["genome_acc", "marker"]:
                raise ValueError(f"{path}: expected header 'genome_acc<TAB>marker', got {header[:2]}")
            return cls.from_pairs(((r[0], r[1]) for r in reader if len(r) >= 2), genomes)

    @property
    def available(self):
        """Number of candidate markers each genome carries."""
        if self._available is None:
            counts = np.zeros(len(self.genomes), dtype=np.int64)
            for col in self.columns:
                counts[col] += 1
            self._available = counts
        return self._available


def read_clades(path, genomes):
    """Clade id per genome (index into the returned names); genomes without a clade get ``unassigned``."""
    clade_of = {}
    if path:
        with open(path, newline="", encoding="utf-8") as handle:
            for row in csv.reader(handle, delimiter="\t"):
                if len(row) >= 2 and row[0] != "genome_acc":
                    clade_of[row[0]] = row[1]
    names = sorted({clade_of.get(g, "unassigned") for g in genomes})
    index = {n: i for i, n in enumerate(names)}
    return np.array([index[clade_of.get(g, "unassigned")] for g in genomes], dtype=np.int32), names


def clade_weights(clade_ids, alpha):
    """Weight ``size ** -alpha`` per genome, normalised to mean 1."""
    sizes = np.bincount(clade_ids).astype(float)
    weights = sizes[clade_ids] ** (-float(alpha))
    return weights * (len(weights) / weights.sum()) if len(weights) else weights


class _State:
    """Counts of selected markers per genome and the running coverage numbers."""

    def __init__(self, presence, target, clade_ids, clade_names):
        self.presence = presence
        self.target = int(target)
        self.need = np.minimum(self.target, presence.available)       # markers each genome needs
        self.count = np.zeros(len(presence.genomes), dtype=np.int64)
        self.clade_ids, self.clade_names = clade_ids, clade_names
        self.clade_sizes = np.bincount(clade_ids, minlength=len(clade_names))
        self.reachable = int((self.need >= self.target).sum())
        self.satisfied = (self.count >= self.need) & (self.need > 0)   # no genome starts satisfied (need > 0 only if it carries markers)
        self.clade_satisfied = np.zeros(len(clade_names), dtype=np.int64)

    def hungry(self):
        return self.count < self.need

    def add(self, marker_idx):
        col = self.presence.columns[marker_idx]
        before = self.count[col] >= self.need[col]
        self.count[col] += 1
        newly = col[(self.count[col] >= self.need[col]) & ~before]
        newly = newly[self.need[newly] >= self.target]               # satisfied = reached the target itself
        if len(newly):
            np.add.at(self.clade_satisfied, self.clade_ids[newly], 1)
        return len(newly)

    def n_at_target(self):
        return int(self.clade_satisfied.sum())

    def mean_markers(self):
        return float(np.minimum(self.count, self.target).mean()) if len(self.count) else 0.0


def _curve_row(rank, marker, gain, newly, state):
    n = len(state.presence.genomes)
    row = {"rank": rank, "marker": marker, "gain": round(float(gain), 4), "newly_at_target": newly,
           "at_target": state.n_at_target(), "at_target_fraction": round(state.n_at_target() / n, 5) if n else 0.0,
           # of the genomes that carry >= target candidates at all (the others can never be satisfied by any selection)
           "at_target_of_reachable": round(state.n_at_target() / state.reachable, 5) if state.reachable else 0.0,
           "mean_markers_per_genome": round(state.mean_markers(), 3)}
    for i, name in enumerate(state.clade_names):
        size = state.clade_sizes[i]
        row[f"clade:{name}"] = round(state.clade_satisfied[i] / size, 4) if size else 0.0
    return row


def greedy_select(presence, target, max_markers=None, clade_ids=None, clade_names=None, alpha=0.0, forced=()):
    """Ordered greedy selection. Returns the curve rows (one per selected marker, in order).

    ``forced`` markers are taken first (in the given order), e.g. to keep a core set; the rest follow greedily.
    Stops when no marker adds weighted coverage, when every genome that can reach ``target`` has, or at ``max_markers``.
    """
    if clade_ids is None:
        clade_ids, clade_names = np.zeros(len(presence.genomes), dtype=np.int32), ["all"]
    weights = clade_weights(clade_ids, alpha)
    state = _State(presence, target, clade_ids, clade_names)
    limit = max_markers if max_markers is not None else len(presence.markers)
    rows, chosen = [], set()

    def gain_of(i):
        col = presence.columns[i]
        return float(weights[col][state.hungry()[col]].sum())

    for marker in forced:
        i = presence.marker_index.get(marker)
        if i is None or i in chosen or len(rows) >= limit:
            continue
        g = gain_of(i)
        newly = state.add(i)
        chosen.add(i)
        rows.append(_curve_row(len(rows) + 1, marker, g, newly, state))

    heap = [(-gain_of(i), presence.markers[i], i) for i in range(len(presence.markers)) if i not in chosen]
    heapq.heapify(heap)
    while heap and len(rows) < limit and state.n_at_target() < state.reachable:
        negative, name, i = heapq.heappop(heap)
        fresh = gain_of(i)
        if fresh <= 1e-12:
            continue                                   # nothing left to give; gains never grow again
        if heap and fresh < -heap[0][0] - 1e-12:
            heapq.heappush(heap, (-fresh, name, i))    # stale bound: re-rank
            continue
        newly = state.add(i)
        chosen.add(i)
        rows.append(_curve_row(len(rows) + 1, name, fresh, newly, state))
    return rows


def evaluate_order(order, presence, target, clade_ids=None, clade_names=None):
    """Curve rows for markers taken in the given ``order`` (unknown markers are skipped)."""
    if clade_ids is None:
        clade_ids, clade_names = np.zeros(len(presence.genomes), dtype=np.int32), ["all"]
    state = _State(presence, target, clade_ids, clade_names)
    rows = []
    for marker in order:
        i = presence.marker_index.get(marker)
        if i is None:
            continue
        hungry = state.hungry()[presence.columns[i]].sum()
        newly = state.add(i)
        rows.append(_curve_row(len(rows) + 1, marker, hungry, newly, state))
    return rows


def write_rows(rows, path):
    columns = list(rows[0]) if rows else ["rank", "marker"]
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("presence")
    parser.add_argument("--target", type=int, required=True, help="markers wanted per genome")
    parser.add_argument("--max-markers", type=int, default=None)
    parser.add_argument("--clades", default=None)
    parser.add_argument("--alpha", type=float, default=0.5)
    parser.add_argument("--forced", default=None, help="file with one marker per line to take first")
    parser.add_argument("--genomes", default=None, help="file with one genome per line: the full universe (default: genomes with a hit)")
    parser.add_argument("--out", required=True, help="ordered selection with the cumulative coverage (the 'curve')")
    args = parser.parse_args(argv)
    genomes = [l.strip() for l in open(args.genomes) if l.strip()] if args.genomes else None
    presence = Presence.read(args.presence, genomes)
    clade_ids, names = read_clades(args.clades, presence.genomes)
    forced = [l.strip() for l in open(args.forced) if l.strip()] if args.forced else []
    rows = greedy_select(presence, args.target, args.max_markers, clade_ids, names, args.alpha, forced)
    write_rows(rows, args.out)
    last = rows[-1] if rows else {}
    print(f"{len(presence.genomes):,} genomes, {len(presence.markers):,} candidate markers -> {len(rows)} selected; "
          f"{last.get('at_target_fraction', 0):.1%} of genomes carry >= {args.target} of them "
          f"(mean {last.get('mean_markers_per_genome', 0):.1f} per genome)")


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        sys.exit(str(err))
