# Plan: BUSCO gene-predictor head-to-head (subworkflow of the annotation workflow)

Written 2026-11-10 (planning session; nothing implemented). Branch `annotation`. Owner of the decision: the user. Status claims below come from the
notes and logs of 2026-11-10; verify before relying on them.

## 1. Why this exists

The full tree (for `bin-chicken-euks`, figures to publish ASAP) needs BUSCO on ~29k more genomes (phase 2: 9,830 of ~39.6k genomes have results, all with
BUSCO's default **miniprot**). The user finds miniprot not sensitive enough and does not want to rerun all BUSCO later with a better predictor. So the predictor
must be chosen BEFORE phase 2, with data from across the tree.

Scope of the tree (user, 2026-11-10): it exists only to assess the **novelty of the novel (Bin Chicken) genomes**. Introns, the species guard and the metapackage
windows are not part of this question. What the tree needs from BUSCO: enough **correct single-copy** markers per genome (tree config `min_complete_markers: 20`,
metapackage QC 40; `aggregation.min_sequences_per_gene: 20`), with few wrong paralogs, comparable across clades. The annotator benchmark (TODO B/V) answers a
different question (intron-accurate gene models for the metapackage and the collaboration); do NOT wait for it and do NOT extend it here.

Question to answer: **Which BUSCO predictor (miniprot / MetaEuk / Augustus) gives the best usable markers per genome across the tree at an affordable cost, and is
the difference big enough to justify rerunning the 9,830 existing results?**

## 2. Design

### 2.1 Genome panel (checkpoint rule, deterministic, seeded)
- **Reference stratum: one genome per family.** Pool: `metapackage_workflow/outputs/metadata/taxonomy/taxonomy_mapping.tsv` with `tax_status == complete` and a family
  (37,031 genomes, **3,122 families** on 2026-11-10), joined to `outputs/metadata/reports/genome_assembly_stats.tsv` (size, contig N50, group).
  Eligibility as in `benchmark_panel:` (`min_genome_mb` 5, `min_contig_n50` 20000; no upper size cap in the selection). Pick uniformly at random (`seed`) among a
  family's eligible genomes; do not prefer already-processed or best-quality genomes (it would bias the test). Phyla by number of families: Chordata 776,
  Arthropoda 671, Streptophyta 377, Ascomycota 299, Basidiomycota 195, Mollusca 167, Cnidaria 104, Nematoda 53 ... so the panel is metazoa/plant heavy: every
  analysis is reported per major group (reuse the bin-chicken-euks / `genome_database` notebook's phylum -> major-group table) and unweighted AND with groups weighted equally.
  Size profile of the pool: families with a genome <= 150 Mb: 948, <= 500 Mb: 1,676, <= 1 Gb: 2,285.
- **Bin Chicken stratum:** the ~640 cluster representatives of `tree_workflow/output/external/metadata/external_genomes.tsv` (MAGs, small; plus the 263 unresolved
  P10K genomes are optional). Default all of them (cheap, and they are what the tree is about); `busco_compare.external_n` limits it. They have no reliable family, so they are a separate stratum.
- `--config test_subset=true`: 12 families spread over the major groups + 6 Bin Chicken genomes (include one small, one ~100 Mb, one >500 Mb genome for cost).

### 2.2 Arms (same BUSCO version, lineage and options except the predictor)
- Predictors: `miniprot` (BUSCO 6 default), `metaeuk`, `augustus` (BUSCO's own switches; verify the exact flags with `busco --help` in the env).
- Version: pin ONE BUSCO. Existing results mix 6.0.0 (5,286 genomes) and 6.1.0 (3,645); the metapackage busco env has 6.1.0 with miniprot 0.18, MetaEuk, Augustus 3.5.0,
  hmmer, sepp, bbmap, blast, prodigal. Pin 6.1.0, `eukaryota_odb12`, `-m genome`, offline lineage (the metapackage's `BUSCO_DOWNLOAD_PATH`). Rerun miniprot for the panel instead of
  reusing old results (cheapest arm, avoids version confounding); `reuse_existing_miniprot: false` by default.
- **Ceiling (subset):** BUSCO `-m proteins` on the PUBLISHED proteome of panel genomes that have one (P10K / RefSeq lists of `benchmark_genomes.py`; reuse `bm_reference` downloads, needs network, user-run).
  It is not truth (the annotation is partly pipeline output) but tells how many markers are findable at all.
- Augustus needs a species model: check in stage 0 how BUSCO 6.1 handles `eukaryota_odb12` (dataset.cfg species, `--augustus_species`, self-training `--long`); the benchmark config
  has a refset -> species map (`benchmark.augustus_species`). If BUSCO-Augustus cannot run without training, record that cost and the choice made.

### 2.3 Metrics (all per genome, then per major group)
- BUSCO status counts (Complete single / Duplicated / Fragmented / Missing) from `full_table.tsv`; the 129 metapackage markers separately.
- **Pass rate** at the tree threshold (>= 20 complete markers) and the metapackage threshold (>= 40).
- **Per-marker occupancy** across panel genomes and clades per predictor (which genes does each predictor recover where).
- **Agreement between predictors** on the same genome and marker: same locus (coordinate overlap from the full_table) and protein identity; where they disagree, which one agrees with the
  ceiling (published proteome) when there is one. Duplicated-call inflation per predictor (wrong paralog risk).
- Gain over miniprot in complete markers: absolute, and the share of genomes crossing a threshold.
- **Cost**: wall, CPU time and peak memory per job (record in the runner with `resource.getrusage(RUSAGE_CHILDREN)` and wall clock, plus the cluster `qsub_logs` via `tools/resource_history.py`), as a function of genome size; projected CPU-h and queue days for the ~29k-genome phase 2.
- For Bin Chicken genomes: same metrics, and the three predictors' markers side by side (they are the genomes the figures depend on).

### 2.4 Decision rule (PROPOSED; the user confirms or edits it BEFORE the full run, so it is not tuned on the results)
One predictor for all genomes (mixing predictors across clades would bias the concatenated alignment).
1. **Keep miniprot** (no rerun) if, in every major group with >= 20 panel genomes, the median complete-marker gain of the best other predictor is <= 3 markers and the pass-rate gain at >= 20 is <= 1 percentage point, and the Bin Chicken stratum shows no such gain either.
2. Otherwise choose the predictor with the highest median complete-marker count whose projected phase 2 cost fits the budget (hundreds to a few thousand CPU-h are available; the queue cap is 48 h per job); if the best one is too expensive, say so and give the numbers rather than silently choosing the cheaper one.
3. A predictor that raises the Duplicated share by more than 2 percentage points without raising Complete is not chosen.
4. Optional tie-break (only if results are close): build the small `family5` tree with two predictors and compare the Bin Chicken novelty calls.

### 2.5 Cost control (staged)
Augustus is the unknown: the annotation workflow's genome-wide Augustus measured 1.2-1.7 min per Mb on one CPU (12 genomes, 13-96 Mb), but BUSCO's Augustus mode is different and unmeasured. So:
stage 1 is a pilot that measures each predictor on a small, a ~100 Mb and a >500 Mb genome; the agent then projects the full panel cost and writes `busco_compare.arms.<tool>.max_genome_mb` (default: no limit for miniprot and
MetaEuk; for Augustus set from the projection, falling back to a stratified subset such as every family with a genome <= 500 Mb, 1,676 families). The notebook states honestly which families each arm covers.

## 3. Implementation (agent)

Follow `euk-singlem/AGENTS.md`, `annotation_workflow/` conventions (one `rules/*.smk` per topic included by `snakefile`, scripts in `scripts/` with `unittest` tests in `tests/`, notebook template built by `notebooks/build_*.py`
and executed by a rule into `notebooks/rendered/`, `--config` switch like `run_benchmark`).

- `config/config.yaml`: new block `busco_compare:` (seed, `external_n`, `arms` with flags / threads / memory / time model / `max_genome_mb`, thresholds of 2.4, `reuse_existing_miniprot`, paths, test-subset sizes). Switch `--config run_busco_compare=true`.
- `pixi.toml`: feature/env `busco` (busco 6.1.0 with miniprot, metaeuk, augustus, hmmer, sepp, bbmap, blast, prodigal); the user runs `pixi install --all` (no network in the sandbox). Add to `ENVS_USED`.
- `rules/busco_compare.smk`: `checkpoint bc_panel` (selection), `bc_run` (genome x predictor; scratch dir, `busco_run.condense_run`, records time/memory), `bc_proteome` (ceiling), `bc_collect` (long table of all full_tables + cost table), `bc_compare` (metrics tables), `busco_predictor_notebook`.
  Gotchas: a rule whose params/resources read a checkpoint table must also list it as an input; put targets BEFORE `--config`; `--config key=false` arrives as the string "false" (use `_flag`); do not edit the snakefile during a run.
- `scripts/busco_panel.py`, `scripts/busco_compare.py` (+ a runner reusing `metapackage_workflow/scripts/run_busco.py` / `busco_run.py` logic and `busco_table.py` parsing; do not copy code, import or share).
- `notebooks/build_busco_predictor.py` -> `notebooks/busco_predictor.ipynb`; executed copy and the exported tables (CSV) and figures (PNG + SVG) in `notebooks/rendered/busco_predictor/` so the result stays readable without rerunning.
  Required content: question and design; the panel (map of families by major group, size distribution, what each arm covers); headline table (per major group: median complete / duplicated / fragmented, pass rates, per predictor); gain over miniprot with intervals (bootstrap over genomes);
  per-marker occupancy heatmap; agreement and ceiling comparison; cost vs genome size with the phase 2 projection; Bin Chicken section; **Key findings generated from the numbers** and the decision-rule verdict; limitations. Follow the style of `annotator_benchmark.ipynb` (`notebook_narrative`).
- Tests (`unittest`, synthetic data, no BUSCO needed): deterministic panel selection (one per family, eligibility, seed, test subset), full_table parsing for all three predictors, metrics, the decision-rule function, notebook build/execute on synthetic tables.
- Docs in the same commits: `RUNBOOK.md` new step 3h (commands, expectations, what to paste back), `ARCHITECTURE.md` (annotation section), `TODO.md` (P1 points here; B/V items stay parked), `MEMORY.md` (decision once taken), `HISTORY.md`.

## 4. Stages and who does what

| Stage | Who | What | Gate |
|---|---|---|---|
| 0 | agent (sandbox) | Read the notes; verify the BUSCO env, offline lineage, the three flags, Augustus requirements on ONE tiny genome (small trial in `/tmp/pbs.*/opencode`, `setsid nohup` for anything > 2 min); write config, rules, scripts, tests, notebook builder; dry run the DAG with `-n --config test_subset=true`. | Tests pass, dry run plans panel x 3 arms. Commit. |
| 1 | user | `pixi install --all`; pilot: `serpent outputs/annotation/busco_compare/summary.tsv --config test_subset=true run_busco_compare=true` (exact command in RUNBOOK 3h). | Jobs finish; agent reads the logs. |
| 1b | agent | Read pilot logs/costs; project the full panel and phase 2 cost per predictor; set Augustus limits; present the decision rule for confirmation. | User confirms rule, budget and coverage. |
| 2 | user | Full panel run (`--keep-going`), then the ceiling proteomes (network). ~3,100 + 640 genomes x 3 arms. | Check `check_run`-style report (agent to add a short one). |
| 3 | agent | Execute notebook; write the verdict into MEMORY/TODO/HISTORY; update the PROJECTS dashboard if present. | User decides: keep miniprot or switch (then edit `busco_run`/`run_busco.py` flags, phase 2 proceeds). |
| 4 (optional) | both | `family5` two-predictor tree, Bin Chicken novelty comparison. | Only if close. |

## 5. Known facts and traps
- The sandbox has no network and 8 CPUs / 32 GB; the user starts real Snakemake runs; heavy work goes to the queue (`mqsub`/`serpent`). The cluster job re-parses the workflow per rule.
- Existing BUSCO results are condensed (full_table + summaries + proteins.faa.gz, models.gff.gz, cds.fna.gz); a result with no hit gets an empty `proteins.faa.gz` and 90 such genomes exist (tiny assemblies).
- BUSCO transcriptome mode has different full_table columns; this plan is genome mode only.
- Trial numbers (single genome, *Theileria*, 33 markers): miniprot 12, MetaEuk 14, `-k 5 -M 0` 20, Augustus 30. One genome: not evidence for the panel.
- Stale outputs and mixed BUSCO versions are the usual source of confusing results; write the panel to its own output folder `outputs/annotation/busco_compare/` and record versions in the tables.
- The pilot's job sizes must not be guessed: read them from the logs (`tools/resource_history.py` in `env_predictors/tools/` works on `~/qsub_logs`).

## 6. Open decisions (defaults above; the user may change them)
1. Bin Chicken stratum size (default: all ~640 representatives).
2. Decision-rule thresholds (section 2.4) and the compute budget.
3. Augustus coverage if too expensive (default: genomes <= 500 Mb).
4. Whether the 263 unresolved P10K genomes join the Bin Chicken stratum.

## 7. Done =
The notebook (executed, with tables and figures saved next to it) and a one-paragraph verdict in `MEMORY.md`; phase 2 either started with the chosen predictor or confirmed with miniprot; all code, tests and docs committed on `annotation`.

## 8. Stage 0 results (2026-11-10, agent; sandbox trial on one 9 Mb genome, *Theileria orientalis* GCA_003072535.3, 7 contigs)

Built: `config` block `busco_compare:`, `rules/busco_compare.smk`, `scripts/busco_panel.py`, `busco_compare_run.py`, `busco_compare.py`, `notebooks/build_busco_predictor.py`, tests (`tests/test_busco_*.py`, 58, synthetic + a fake `busco`). Dry run of the pilot DAG: 18 genomes x 3 arms = 54 `bc_run`.

**Verified**
- Env `metapackage_workflow/.pixi/envs/busco`: BUSCO 6.1.0, miniprot 0.18, MetaEuk 7.bba0d80, Augustus 3.5.0, hmmer 3.4, sepp, bbmap, blast 2.17, prodigal. `annotation_workflow/pixi.toml` now has the env `busco` with the same versions (needs `pixi install --all`; not solvable here, no network).
- Offline lineage: `metapackage_workflow/busco_downloads/lineages/eukaryota_odb12` (129 markers, species `fly`); `--offline --download_path` works.
- Flags (`busco --help`): `--miniprot`, `--metaeuk`, `--augustus`, `--augustus_species NAME`, `--long`, `--limit N`. Genome mode full tables have the same columns for all three (`Gene Start/End/Strand` present); Missing rows have two fields.
- **Augustus mode** starts from a species model (`fly` unless `--augustus_species`), retrains (`BUSCO_<name>`, etraining) on its own first-pass hits and predicts again. It needs a WRITABLE `AUGUSTUS_CONFIG_PATH` (it adds the retrained model to `species/`), so the runner gives every job a private config folder of symbolic links; the environment is never touched and parallel jobs cannot collide. Its per-hit protein headers carry no BUSCO id (nor do those of `-m proteins`); the runner puts the id back before condensing (otherwise `busco_run.BuscoRun` cannot read the condensed file: **P2 must handle this if Augustus is chosen**). No `models.gff` for Augustus.
- Trial result (BUSCO 6.1.0 itself, 129 markers, Complete / Fragmented / Missing, wall at 2-3 threads, CPU-s): miniprot 72 / 16 / 41 (16 of the 72 contain internal stop codons), 200 s wall, 536 CPU-s, 0.4 GB; MetaEuk 58 / 22 / 49, 127 s, 340 CPU-s, 1.5 GB; Augustus with `fly` 11 / 16 / 102; Augustus with `Cryptosporidium_hominis` 28 / 26 / 75, 154 s, 400 CPU-s, 0.7 GB; Augustus `--long` with Cryptosporidium_hominis: still optimising after 21 min on 9 Mb (not usable at scale). Agreement on this genome: same locus for 55 of 56 markers found by both miniprot and MetaEuk (protein similarity 0.97), miniprot and Augustus 26 of 27.

**Wrong or different from the plan**
- **3,122 families -> 2,728** with the plan's own eligibility (size >= 5 Mb, contig N50 >= 20 kb): 337 families have only fragmented assemblies (N50 filter; 3,072 families without it), 44 have no genome in the download manifest, 6 only tiny ones. `busco_compare.min_contig_n50: 0` restores them (open question for the user).
- **"The 129 metapackage markers separately"** is redundant: the lineage has exactly the 129 markers the metapackage uses.
- **The premise "miniprot is weak" is not supported by BUSCO's own miniprot on this genome**: the 12-of-33 trial numbers in MEMORY came from the annotation workflow's `orthodb_place` (33 reference OGs, its own settings), not from BUSCO. One genome only.
- **Augustus depends on its starting species**: `fly` 11 vs Cryptosporidium 28 Complete. The Augustus arm therefore uses a closest-model map per clade (`busco_compare.augustus_species`: phylum, else major group, else `default`). The Bin Chicken genomes have no taxonomy and get the default model, a handicap for a predictor that is to be used on novel genomes (stated in the notebook). A fourth arm `augustus_fly` (BUSCO's out-of-the-box Augustus) can be added in the config.
- **Size and compute**: the reference panel's genomes have median 599 Mb, p90 2.6 Gb, max 94 Gb, 2.9 Tb in total; the genomes still to run in phase 2 (29,426) have median 374 Mb, p90 1.6 Gb, 20.7 Tb in total, 6,000 above 1 Gb. Measured miniprot cost in the existing 3,765 successful jobs (2 CPUs): ~1.5k CPU-h in total, median wall 7 min (< 20 Mb), 12 (20-50), 14 (50-100), 19 (100-600), 46 (> 600 Mb, max 80), memory 0.6 GB to 6 GB median, max 23 GB. That extrapolates to **several 10k CPU-h for phase 2 even with miniprot**, more than the "hundreds to a few thousand CPU-h" in the plan; Augustus on the whole panel would be tens of thousands of CPU-h at the 1.2-1.7 CPU-min/Mb of the genome-wide run. The pilot's largest genome is 900 Mb, so the projection for the multi-Gb genomes stays an extrapolation (the notebook prints the extrapolated share). `budget_cpu_hours` is left unset until the pilot has been read.
- "Major groups": the genome-database notebook has four (Metazoa, Fungi, Viridiplantae, Other eukaryotes). The panel table also has `clade` (phylum with >= 20 families, else `other <group>`); the decision rule uses `decision.group_by: major_group` as in the plan, the notebook shows both. "Other eukaryotes" has only 87 families.
- Protein identity between predictors is a 4-mer containment score (about identity^4; 0.5 ~ 84 % identity), not an alignment.
- Memory is the sum of resident sets of the process tree sampled every 5 s (an upper bound), next to `ru_maxrss` of the largest process; the cluster's own numbers come from `resource_history.py`.
- Design additions: the test subset is a spread-out part of the SAME panel (three phyla per major group at size quantiles 0.15 / 0.5 / 0.9 up to 900 Mb, plus 6 Bin Chicken genomes by size), so a later full run reuses the pilot's runs; the ceiling lists RefSeq groups beyond fungi/protozoa/plant (invertebrate, vertebrate_other, vertebrate_mammalian) because the panel is mostly animals; `scripts/busco_compare.py report` is the short run check; the last attempt of a failing job records the failure instead of stopping the collection.

**Not verifiable in the sandbox**: `pixi install --all` for the new env; Snakemake's `--use-conda` activation of `.pixi/envs/busco` on the compute nodes; the cost of any predictor on genomes above ~10 Mb; the ceiling downloads and the RefSeq/P10K proteome lists (network); PBS memory accounting.

## 9. Decisions and changes after the pilot (2026-11-11, user)

Pilot read (18 genomes, 53 of 54 runs; the failed Augustus run was a wrong-case model name): fits CPU-s = a + b x Mb: miniprot 922 + 4.4, MetaEuk 333 + 37, Augustus 213 + 3.5. BUSCO's Augustus is ~25x cheaper per Mb than the genome-wide Augustus
the plan assumed (it predicts only at BLAST candidate regions); MetaEuk is the expensive predictor. Marker counts on 11 reference + 6 Bin Chicken genomes are not a result.
User answers: (1) scope is micro-eukaryotes, protists and fungi: no animals and land plants (`skip_phyla`; green algae stay) - panel 719 families / 51 Gb instead of 3,072 / 3.1 Tb, full-panel cost ~1.5k instead of ~38k CPU-h;
(2) no fixed compute budget (`budget_cpu_hours: null`, the cost is shown beside the markers); (3) decision-rule thresholds as in section 2.4, groups = major groups (Fungi, Other eukaryotes, green algae in "Viridiplantae"; Metazoa is empty and drops out);
(4) all 640 Bin Chicken genomes plus the 263 unresolved P10K genomes (903); (5) fragmented-only families included (`min_contig_n50: 0`). No arm size limits (largest panel genome 2.3 Gb: MetaEuk ~23 CPU-h).
Consequence to keep in view: the phase-2 genomes still include animals and land plants, which this test does not measure; a predictor chosen on protists and fungi is applied to them too. The notebook projects phase-2 cost for the in-scope
genomes (decision) and, separately, for all genomes (extrapolation). "Other eukaryotes" is only 114 families here; per-clade tables show the small groups.
