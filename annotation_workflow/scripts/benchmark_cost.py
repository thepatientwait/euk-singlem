#!/usr/bin/env python3
"""Cost of the annotators per Mb of genome, and what it means for the DB annotation (tiers of PLAN_db_annotation_by_dec2.md).

    cost_models(rows)                 {tool: fit}        CPU seconds, wall seconds and peak memory against genome size, from the benchmark's runtime.tsv
    db_genomes(stats, taxonomy, skip) [(acc, mb, tier, microbial)]  the 39k genomes of the database: tier A = the download groups fungi (JGI), p10k, algae, tier B = the rest
    projection(models, genomes, ...)  CPU-hours of tier A and of tier B up to each size cap, wall hours of the largest job, memory
    max_genome_mb(...)                the largest cap whose tier B cost fits a budget, a wall limit and a memory limit

``rows`` are the rows of ``runtime.tsv`` (``collect_benchmark.py``): ``tool, genome_acc, genome_mb, seconds, cpu_seconds, max_rss_mb`` and ``n_refs``
(reference proteins given to a homology-based tool). The fits are ordinary least squares, ``cost = a + b x Mb``, kept non-negative; they are only valid
inside the measured size range (``max_mb_measured``), and the projection says when it extrapolates beyond it.

The cost of a homology-based tool also depends on the number of reference proteins (``n_refs``), which differs between refsets; the single fit mixes them
(``median_refs`` says at what size), and ``refs_scaling`` fits the extra cost per 1,000 reference proteins from the scaling runs of one genome.
"""
import csv
from statistics import median

CLADE_OF_REFSET = {"ascomycota": "fungi", "basidiomycota": "fungi", "fungi": "fungi", "chlorophyta": "algae", "rhodophyta": "algae",
                   "stramenopiles": "protists", "alveolata": "protists", "euglenozoa": "protists", "amoebozoa": "protists", "other": "protists"}


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def linear_fit(xs, ys):
    """``(a, b, r2)`` of ``y = a + b x`` by least squares; with one point (or no spread in x) ``a = 0`` and ``b = y / x``; both are kept >= 0."""
    pairs = [(x, y) for x, y in zip(xs, ys) if x is not None and y is not None]
    if not pairs:
        return 0.0, 0.0, 0.0
    n = len(pairs)
    mx, my = sum(x for x, _ in pairs) / n, sum(y for _, y in pairs) / n
    sxx = sum((x - mx) ** 2 for x, _ in pairs)
    if n < 2 or sxx == 0:
        return 0.0, (my / mx if mx else 0.0), 0.0
    b = sum((x - mx) * (y - my) for x, y in pairs) / sxx
    a = my - b * mx
    if b < 0:                                   # cost does not fall with size: the data are noise around a constant
        a, b = my, 0.0
    elif a < 0:                                 # refit through the origin
        a, b = 0.0, sum(x * y for x, y in pairs) / sum(x * x for x, _ in pairs)
    ss_tot = sum((y - my) ** 2 for _, y in pairs)
    ss_res = sum((y - (a + b * x)) ** 2 for x, y in pairs)
    return a, b, (1 - ss_res / ss_tot) if ss_tot else 1.0


def cost_models(rows):
    """``{tool: {...}}`` fits of CPU seconds, wall seconds and peak memory (MB) against genome Mb (rows without a measurement are skipped)."""
    out = {}
    for tool in sorted({r["tool"] for r in rows}):
        mine = [r for r in rows if r["tool"] == tool and number(r.get("genome_mb")) and number(r.get("cpu_seconds")) is not None]
        if not mine:
            continue
        mb = [number(r["genome_mb"]) for r in mine]
        cpu_a, cpu_b, cpu_r2 = linear_fit(mb, [number(r["cpu_seconds"]) for r in mine])
        wall_a, wall_b, _ = linear_fit(mb, [number(r.get("seconds")) for r in mine])
        rss_a, rss_b, _ = linear_fit(mb, [number(r.get("max_rss_mb")) for r in mine])
        refs = [number(r.get("n_refs")) for r in mine if number(r.get("n_refs"))]
        out[tool] = {"genomes": len(mine), "cpu_a": cpu_a, "cpu_b": cpu_b, "cpu_r2": cpu_r2, "wall_a": wall_a, "wall_b": wall_b, "rss_a": rss_a, "rss_b": rss_b,
                     "median_cpu_per_mb": median(number(r["cpu_seconds"]) / number(r["genome_mb"]) for r in mine),
                     "max_rss_mb": max((number(r.get("max_rss_mb")) or 0) for r in mine), "min_mb_measured": min(mb), "max_mb_measured": max(mb),
                     "median_refs": median(refs) if refs else None}
    return out


def refs_scaling(rows):
    """Extra CPU seconds per 1,000 reference proteins (and the intercept) from runs of ONE genome with different numbers of references: ``(a, k, r2)``.

    ``rows``: ``n_refs, cpu_seconds``. ``k`` is per 1,000 proteins.
    """
    a, b, r2 = linear_fit([number(r["n_refs"]) for r in rows], [number(r["cpu_seconds"]) for r in rows])
    return a, b * 1000, r2


def db_genomes(stats_rows, taxonomy_rows, skip_phyla, tier_a_groups=("fungi", "p10k", "algae")):
    """``[(acc, mb, tier, microbial)]`` of the database.

    Tier ``A`` = the download groups ``tier_a_groups`` (the plan's "fungi + P10K protists + algae": 6.7k genomes, 0.39 Tbp), ``B`` = every other genome
    (the NCBI group: animals, plants, and also ~13k fungi and protists). ``microbial`` says whether the genome's phylum is outside ``skip_phyla`` (not an animal
    or a land plant; a genome without a phylum counts as microbial), so tier B can be split into its microbial eukaryotes and the large animal / plant genomes.

    ``stats_rows``: ``genome_assembly_stats.tsv`` (``genome_acc, group, size_bp``); ``taxonomy_rows``: ``taxonomy_mapping.tsv`` (``acc, phylum``).
    """
    phylum = {r["acc"]: r.get("phylum", "") for r in taxonomy_rows}
    skip = set(skip_phyla)
    out = []
    for r in stats_rows:
        mb = number(r.get("size_bp"))
        if not mb:
            continue
        out.append((r["genome_acc"], mb / 1e6, "A" if r.get("group") in tier_a_groups else "B", phylum.get(r["genome_acc"], "") not in skip))
    return out


def predicted(model, mb, kind="cpu"):
    """Predicted cost of one genome of ``mb`` Mb: ``kind`` = ``cpu`` or ``wall`` seconds, or ``rss`` MB."""
    return model[f"{kind}_a"] + model[f"{kind}_b"] * mb


def projection(models, genomes, caps=(100, 250, 500, 1000, 2000, 5000), threads=None):
    """Per tool: CPU-hours of tier A, and of tier B genomes up to each cap; the wall hours and memory of the largest genome of each cap.

    Returns ``{tool: {"tier_a_cpu_h", "tier_a_genomes", "tier_a_mb", "extrapolated_a", "caps": {cap: {"genomes", "mb", "cpu_h", "wall_h_largest", "rss_gb_largest"}}}}``.
    """
    out = {}
    tier_a = [mb for _, mb, tier, _ in genomes if tier == "A"]
    tier_b = sorted(mb for _, mb, tier, _ in genomes if tier == "B")
    for tool, m in models.items():
        row = {"tier_a_genomes": len(tier_a), "tier_a_mb": sum(tier_a), "tier_a_cpu_h": sum(predicted(m, mb) for mb in tier_a) / 3600,
               "extrapolated_a": max(tier_a, default=0) > m["max_mb_measured"], "caps": {}}
        for cap in caps:
            inside = [mb for mb in tier_b if mb <= cap]
            largest = max(inside, default=0)
            row["caps"][cap] = {"genomes": len(inside), "mb": sum(inside), "cpu_h": sum(predicted(m, mb) for mb in inside) / 3600,
                                "wall_h_largest": predicted(m, largest, "wall") / 3600, "rss_gb_largest": predicted(m, largest, "rss") / 1024,
                                "extrapolated": cap > m["max_mb_measured"]}
        out[tool] = row
    return out


def max_genome_mb(projected, budget_cpu_h, wall_limit_h=38.4, memory_limit_gb=64.0, include_tier_a=True):
    """Largest cap whose tier B cost (plus tier A when ``include_tier_a``) is within ``budget_cpu_h``, and whose largest genome fits the wall (default 80 % of the 48 h
    queue cap) and memory limits. Returns ``(cap or 0, reason)``; 0 = not even the smallest cap fits (tier A alone may exceed the budget)."""
    base = projected["tier_a_cpu_h"] if include_tier_a else 0.0
    best, why = 0, f"tier A alone needs {base:,.0f} CPU-h" if base > budget_cpu_h else "no cap fits"
    for cap in sorted(projected["caps"]):
        c = projected["caps"][cap]
        if base + c["cpu_h"] > budget_cpu_h:
            return best, f"cap {cap} Mb would need {base + c['cpu_h']:,.0f} CPU-h (budget {budget_cpu_h:,.0f})" if best else why
        if c["wall_h_largest"] > wall_limit_h:
            return best, f"a {cap} Mb genome would need {c['wall_h_largest']:.0f} h on one job (limit {wall_limit_h:.0f} h)"
        if c["rss_gb_largest"] > memory_limit_gb:
            return best, f"a {cap} Mb genome would need {c['rss_gb_largest']:.0f} GB (limit {memory_limit_gb:.0f} GB)"
        best, why = cap, f"all caps up to {cap} Mb fit"
    return best, why


def read_tsv(path, delimiter="\t"):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def recommend(rows, min_genomes=8, tolerance_pp=3.0, precision_ratio=0.8):
    """The tool to use for each clade group, and for tier A as a whole. ``rows``: dicts ``group, tool, genomes, busco_complete (%), intron_precision (0-1), cpu_per_mb``.

    Per group (fungi / protists / algae ...), among the tools with at least ``min_genomes`` genomes:
    1. the best BUSCO completeness of the predicted proteome sets the bar; every tool within ``tolerance_pp`` percentage points of it is equivalent;
    2. a tool whose genome-wide RNA-seq intron precision is below ``precision_ratio`` x the best equivalent tool's is dropped (phantom introns make the intron-aware
       windows avoid real sequence);
    3. of the rest the cheapest (CPU seconds per Mb) is recommended.
    Tier A overall: the cheapest tool that is acceptable (survives 1 and 2) in every group with enough data; ``None`` when no single tool is, then the groups need
    different tools (their costs add up). Returns ``{"groups": {group: {"tool", "why", "acceptable": [tools]}}, "tier_a": tool or None, "why": text}``.
    """
    groups = {}
    for g in sorted({r["group"] for r in rows}):
        mine = [r for r in rows if r["group"] == g and (r.get("genomes") or 0) >= min_genomes and r.get("busco_complete") is not None]
        if not mine:
            groups[g] = {"tool": None, "why": f"fewer than {min_genomes} genomes per tool", "acceptable": []}
            continue
        best = max(r["busco_complete"] for r in mine)
        equivalent = [r for r in mine if r["busco_complete"] >= best - tolerance_pp]
        top_precision = max((r["intron_precision"] for r in equivalent if r.get("intron_precision") is not None), default=None)
        acceptable = [r for r in equivalent if top_precision is None or r.get("intron_precision") is None or r["intron_precision"] >= precision_ratio * top_precision]
        choice = min(acceptable, key=lambda r: (r["cpu_per_mb"], r["tool"]))
        dropped = sorted(set(r["tool"] for r in equivalent) - set(r["tool"] for r in acceptable))
        why = (f"BUSCO complete {choice['busco_complete']:.1f} % (best {best:.1f} %), {choice['cpu_per_mb']:.2f} CPU-s per Mb" +
               (f"; dropped for low intron precision: {', '.join(dropped)}" if dropped else ""))
        groups[g] = {"tool": choice["tool"], "why": why, "acceptable": sorted(r["tool"] for r in acceptable)}
    judged = {g: v for g, v in groups.items() if v["tool"]}
    if not judged:
        return {"groups": groups, "tier_a": None, "why": "no clade group has enough genomes yet"}
    common = set.intersection(*(set(v["acceptable"]) for v in judged.values()))
    cost = {r["tool"]: r["cpu_per_mb"] for r in rows}
    if common:
        tool = min(common, key=lambda t: (cost.get(t, float("inf")), t))
        return {"groups": groups, "tier_a": tool, "why": f"`{tool}` is acceptable in all {len(judged)} clade groups with enough genomes and the cheapest of {len(common)} such tool(s)"}
    return {"groups": groups, "tier_a": None, "why": "no single tool is acceptable in every clade group: use the per-group choices"}
