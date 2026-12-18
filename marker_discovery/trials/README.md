# Trials to formalise as benchmarks

Tests run while building the marker workflow (2026-12-07 to 12-18, deigo). Each row should become a benchmark at the
end. The scripts in this folder are working copies taken from scratch folders: they have hard-coded paths and
were run by hand. Data is on deigo `/flash/SzollosiU/joshua-mitchell/tmp/` unless noted (not backed up: copy what a
benchmark needs).

## Clustering route

| # | Test | Question | Result | Scripts, data |
|---|---|---|---|---|
| 1 | Homology trial | MMseqs2/Plover-style clustering or OrthoFinder? Scored by OrthoDB's universal single-copy (USC) OGs recovered | OrthoFinder 130 of 208 USC OGs, best deep Plover-style 93, fine 73 (HISTORY 35-37) | `rules/homology.smk`, target `homology_trial` |
| 2 | Core-and-assign | Can OrthoFinder assign species to a core run, to save CPU? | No saving at 15 species; agreement 0.62-0.80 precision (HISTORY 38) | HISTORY 38 |
| 3 | Scaling runs n50, n150 | Memory and time of the search and OrthoFinder as species grow | n150: OrthoFinder 6.3 h, 217 GB; search 645 CPU-h; needs a raised open-file limit (HISTORY 40) | `species_scaling/n50.tsv`, `n150.tsv`, `outputs_n50`, `outputs_n150` |

## Marker choice (on n150)

| # | Test | Question | Result | Scripts, data |
|---|---|---|---|---|
| 4 | Selection rules | Taxonomy-blind greedy cover vs per-kingdom rules; markers per species by kingdom | 196 markers; medians animals 120, fungi 104, plants 113, protists 85 | `usc_rule/greedy.py`, `select_test/` |
| 5 | Split families | Do n50 candidates survive at n150, or split? | 166 split into 808 pieces, mostly mixed or tiny; 70 good one-group pieces | `usc_rule/pieces.py`, `fate.py`, `split.py` |
| 6 | Species cutoff | Allow genes in all n of a 2-3 species clade; scale the cutoff by clade size | n of n: 320 markers but no branching signal and many contaminant pairs; stricter clade fill lowers protists (85 -> 75 at 80%) | `cutoffs/need.py` |
| 7 | Private genes | How many genes are private to 2-3 species clades? | 2,327 in 49 clades (n150, before cleaning) | `foreign_recount/run_n150.py`, `select_test/private150/` |

## Species set

| # | Test | Question | Result | Scripts, data |
|---|---|---|---|---|
| 8 | Evenness | Can the species set be even across major groups? | 1,501 list is 60% animals and fungi; even spread feasible to ~300 species | `species_pick/even.py` |
| 9 | Our genomes | How many clades would our genomes add? | Lineages with >= 4 species 31 -> 34 of 69; subgroups 50 -> 61 of 179 (upper limits) | `our_genomes/ours.py`, `inputs/our_genomes_priority.tsv` |
| 10 | Within-clade choice | Best species per clade after cleaning (broad markers left, foreign %, extra copies) | 877 candidates screened; current list is near the best (median 104 broad markers either way) | `screen/` (`tmp/screen/`, 7 h on 64 cores) |

## Foreign proteins

| # | Test | Question | Result | Scripts, data |
|---|---|---|---|---|
| 11 | Contamination screen | Share of each proteome that belongs to another group | 2.2% of 3.9M in 212 species; *Alexandrium* 67%, *Sorites* 35% (dropped) | `contamination/check.sh` (in the workflow), `contamination_trees/score.py`, `after.py` |
| 12 | Gene-tree placement | Do flagged copies sit with their claimed source? Calibrated against genuine genes next to their own group (52%) | >= 85% identity, no own-group hit: 38-53% next to the source; 50-60%: 10% | `contamination_trees/trees.py`, `near.py` (126 broad-marker trees) |
| 13 | Coverage per cutoff | Broad markers left per species at each identity cutoff | 70%: 2.8% of proteins removed, one species loses >= 10 markers; 50%: 41 species do | `contamination_trees/near.py` |
| 14 | Reproduction | Does the saved check reproduce the first one? | Yes: no differences outside the new species | `contamination/check.sh` vs `tmp/contam/` |
| 15 | Hidden second copies | Does removing proteins make families look single-copy, and does counting them again catch it? | n150: 19 of 1,069 broad families single-copy only because of removal; 14 caught; 12 good ones lost | `foreign_recount/` |

## Profiling

| # | Test | Question | Result | Scripts, data |
|---|---|---|---|---|
| 16 | Mis-hits | Do 50-residue pieces of paralogs, look-alikes in other species and prokaryotes reach a marker? Before and after decoys | Wrong pieces per 100 right: paralogs 46 -> 1.7, others 12 -> 1.9; prokaryote genera hit 2.4% -> 0%; right pieces 76% -> 72%. <= 10 wrong per 100 with decoys: 146 of 191 (broad 113 of 127) | `scripts/mis_hits.py` (rule `mis_hits`), `mis_hits/mis.py` |
| 17 | Paralog score vs mis-hits | Does whole-protein paralog risk predict read-level mis-hits? | Weakly (rank correlation 0.2-0.38): filtering on it removes good and bad markers alike | inline in the session, on 16's output |

## Still to do

- Gene trees of the chosen markers (alignment-based): hidden paralogs, leftover contamination, agreement with the
  species tree.
- Mis-hits with SingleM's own windows and thresholds, not whole-protein pieces.
- Mis-hits as a selection criterion before the greedy cover, not a report after it.
- Benchmarks for the genome database step: one copy per species and marker, our genomes checked for foreign proteins.
