# RUNBOOK: what to run, in order

Everything here is run by you from your login shell (the assistant's sandbox only does dry runs, unit tests and
small trials). Each step says what to expect and what to paste back if something looks wrong.
`serpent` is the user's alias for `snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua` (the profile sets `use-conda` and the `snakemake_mqsub` submitter; it does NOT add `--keep-going`, so add it for multi-job runs); run it from inside the workflow directory.

## Layout since the workflow split (branch `refactor-annotation`): move the genome data once

Download, BUSCO, QC, marker CDS and derep are annotation-main's (`annotation_workflow/subworkflows/`), with `annotation_workflow/` as the data root;
the benchmarks are their own entry points (`annotation_workflow/benchmarks/*.smk`); the metapackage and the tree read annotation-main's outputs by path.
The external sets' BUSCO / QC / galah / taxonomy / aggregation rules are annotation-main's too (`annotation_workflow/rules/external_sets.smk`, config
`annotation_workflow/config/external_sets.yaml`, data in `annotation_workflow/outputs/external_sets/`); the tree includes them, so one tree command still
runs a set end to end, and stage 1b runs them alone with `serpent -s subworkflows/genomes.smk external_sets --rerun-triggers mtime --keep-going`.
After the merge, with no metapackage / annotation / tree job running or queued, move the data once (instant `mv`, mtimes kept; absolute paths in the
annotation and external-set tables and the relative BUSCO rows of the external QC manifests rewritten; the first command only prints):
```bash
bash annotation_workflow/scripts/move_genome_data.sh            # from the repo root: prints every mv / rewrite
bash annotation_workflow/scripts/move_genome_data.sh --apply
```
Then the dry runs of step 1 A should say "Nothing to be done" and the metapackage / tree dry runs plan what they planned before.

## 0. Free disk space first (BUSCO results are ~340 MB each)

```bash
cd annotation_workflow
../metapackage_workflow/.pixi/envs/default/bin/python ../metapackage_workflow/scripts/condense_busco_runs.py outputs/busco                       # report only
../metapackage_workflow/.pixi/envs/default/bin/python ../metapackage_workflow/scripts/condense_busco_runs.py outputs/busco --apply --threads 8   # do it
../metapackage_workflow/.pixi/envs/default/bin/python ../metapackage_workflow/scripts/condense_busco_runs.py outputs/external_sets/external/busco --apply --threads 8
xargs -a outputs/external_sets/bc-euks/metadata/stale_busco_dirs.txt rm -rf   # the 108 stale external BUSCO dirs (absolute paths; the move rewrote them)
```
Expect: `{'condensed_now': ~9000}; freed ~3000 GB`-sized numbers; nothing downstream reruns.

## 1. Phase 2 (BUSCO etc.), scoped 2026-11-17: no animals / land plants except one genome per family

Predictor: BUSCO's default miniprot (decided 2026-11-17 from the head-to-head, `annotation_workflow/PLAN_busco_predictor.md`; the 9,830 existing results stay).
`busco.selection_file` (`annotation_workflow/config/genomes.yaml`) lists the genomes phase 2 works on; `scripts/select_phase2_genomes.py` writes it (in scope = phylum not in the annotation
config's `skip_phyla`; of skipped phyla one genome per family: an already-done one, else the smallest assembly with N50 >= 20 kb, families with only genomes > 3 Gb get none; `--rank class` = 104 instead of 2,315 representatives).
`run_busco` takes the genome as `ancient()` because the genome files are newer than the old results (otherwise all 9.8k finished genomes would rerun).
```bash
cd annotation_workflow
python ../metapackage_workflow/scripts/select_phase2_genomes.py --out outputs/metadata/manifests/phase2_selection.txt     # ~10 s; 23,087 genomes, 9,805 done, 13,282 to run (~5.6k CPU-h estimated)
grep -c /tsa/ outputs/metadata/manifests/genomes_to_process.paths                                  # expect 377
# A. BUSCO + QC only. --forcerun is needed: the old QC manifest (2026-10-20) exists, and Snakemake does not regenerate missing upstream files for an up-to-date target
#    ("Nothing to be done"). Target FIRST: --forcerun / --configfile swallow every word after them.
serpent -s subworkflows/genomes.smk outputs/metadata/qc/busco_quality_control_results.tsv --rerun-triggers mtime --keep-going --forcerun busco_results_quality_control
# B. then the dereplicated species set (marker CDS + galah/skani; the config file switches derep.preserve_all_species on for this run only)
serpent -s subworkflows/genomes.smk outputs/metadata/qc/dereplicated_genome_representatives.txt --configfile config/derep_all_species.yaml --rerun-triggers mtime --keep-going --forcerun dereplicate_genomes
```
Dry run 2026-11-17 of the whole file with this config: 13,282 `run_busco` (+ 8,928 `extract_transcripts` of the full DAG). `config/derep_all_species.yaml` sets `derep.preserve_all_species: true` (every species keeps a representative = the reference species set) for run B only; the shared default stays false (the tree's derep variants read it).

## 2. Annotation workflow, test subset (a few genomes per group, ~10-20 min plus ~5 GB of downloads)

```bash
cd annotation_workflow
pixi install --all                                              # once: miniprot, diamond, notebook tools
serpent --config test_subset=true
pixi run python scripts/check_run.py --test-subset              # prints a report; paste it back if it says "PROBLEM"
```
The test subset downloads `OG2genes` (4.6 GB) and the first 300 MB of the 35 GB sequence file; it uses 4 genomes per
group (`test_genomes_per_group`) and 60 candidate OGs per clade (`test_per_clade`). Outputs: `outputs/annotation/test_subset/`.

## 3. Annotation workflow, everything

```bash
cd annotation_workflow
serpent                                                              # ~40 GB download; placement is one job per genome (21k genomes)
pixi run python scripts/check_run.py
```
Needs phase 2 (step 1) done first: it compares against the BUSCO results. **Cost** (measured with miniprot on a 33 Mb fungus, 4 threads):
~100 CPU-s per genome plus ~0.09 CPU-s per reference protein, and ~5 GB for 33 Mb (memory grows with genome size: the rule sets
3 GB + 150 MB per Mb). With ~8,000 references per refset that is ~13 CPU-min per 33 Mb genome, so the 21k-genome run is on the order of
5,000 CPU-hours: check `per_clade`, `refs_per_clade` and `refsets` in `config/config.yaml` (they set the number of references) before
submitting, e.g. run `check_run.py` on the test subset first and look at the placement times in `logs/orthodb_place/`.

## 3b. Annotator benchmark (which tool recovers the most markers; small)

```bash
cd annotation_workflow
serpent -s benchmarks/annotator.smk --config test_subset=true      # one benchmark genome per refset, ~20 min; needs the test subset's refsets
pixi run python scripts/check_run.py --test-subset
serpent -s benchmarks/annotator.smk                       # 3 genomes per refset (config benchmark.*); 4 tools each, hours; or put on the queue
```
Results: `outputs/annotation/benchmark/{summary,per_og,per_model,runtime}.tsv` (`per_model` = where each predicted gene sits in the published
annotation; `truth.tsv` per genome has the evidence tier of each marker OG: look at `weak_reason` to see why an OG was not strong; `benchmark.truth_tier: any` scores all) and the notebook `notebooks/rendered/annotator_benchmark.ipynb`
(key findings at the top: best tool by recall, what a second tool adds, intron recovery, cost). The published annotations are
downloaded from CNCB (the P10K links); if the cluster cannot reach them, `outputs/annotation/benchmark/reference/<acc>.{gff,faa}.gz`
can be put there by hand and Snakemake will use them. The genome's own species and genus are removed from the references first.

## 3a. Benchmark v2 genome panels (small, any time)

```bash
cd annotation_workflow
serpent -s benchmarks/annotator.smk benchmark_panel                      # panel A (60 truth-rich families) + panel B (250 random): outputs/benchmark_panel/panel.tsv
python scripts/benchmark_panel.py provenance outputs/benchmark_panel/panel.tsv outputs/benchmark_panel/panel_provenance.tsv --only-panel A   # needs NCBI
```
Uses the truth-source scan in `outputs/benchmark_panel/scan/` (rerun `scripts/scan_truth_sources.py` to refresh it). Settings: `benchmark_panel:` in the config.

## 3d. RNA-seq intron truth of a panel genome (first test; needs `pixi install --all` once for the `rnaseq` env)

```bash
cd annotation_workflow
pixi install --all
serpent -s benchmarks/annotator.smk outputs/benchmark_panel/truth/GCF_001720195.1/judge_truth.tsv      # Cryptococcus depauperatus, 16 Mb: plan, HISAT2 index, align the judge runs, truth
cut -f1-3 outputs/benchmark_panel/truth/GCF_001720195.1/runs.tsv | head     # which runs went to evidence / judge (never the same study or sample)
awk -F'\t' 'NR>1{n++; c+=($NF=="yes")} END{print n, "junctions,", c/n, "canonical"}' outputs/benchmark_panel/truth/GCF_001720195.1/judge_truth.tsv
```
Expect ~10-30k junctions and mostly canonical (GT-AG) motifs for a fungus. Each run is 5-15 Gbp of FASTQ (downloaded to a temporary folder and deleted after alignment).
`evidence_truth.tsv` (the other set) is what tools with RNA-seq evidence (arm E2) may use. Settings: `rnaseq_truth:` in the config.

## 3e. Marker discovery from predicted genes (data-driven candidate OGs)

```bash
cd annotation_workflow
serpent -s benchmarks/discovery.smk outputs/annotation/test_subset/discovery/candidates.tsv --config test_subset=true   # 200 families, 365 genomes (discovery.test_families): Augustus ~400-650 CPU-h, DIAMOND, candidates
cat outputs/annotation/test_subset/discovery/candidates_summary.txt                       # genomes, families, multi-genus families, candidates and conservation per clade
serpent -s benchmarks/discovery.smk outputs/annotation/discovery/candidates.tsv                                       # all 643 families / 1,083 genomes (~600 CPU-h of Augustus, DIAMOND not measured yet)
```
Then set `markers.candidate_source: discovery` in `config/config.yaml` (the rule `og_candidates_from_discovery` takes over from `og_candidates`) and run steps 2-3 as usual. Needs the
OrthoDB sequences and DIAMOND index of step 2 (`orthodb_diamond_index`). Look first at the share of proteins that got an OG (`assign_stats.tsv` of a genome) and at the median conservation.

## 3f. Discovery with the FULL OrthoDB database, 100 families (and the compute it costs)

```bash
cd annotation_workflow
serpent -s benchmarks/discovery.smk -n outputs/annotation/discovery/candidates.tsv          # dry run first: expect ONE fetch_orthodb_file (the 35 GB og_aa_fasta), orthodb_fasta, orthodb_diamond_index, 178 x (disc_augustus, disc_proteins, disc_diamond, disc_assign)
serpent -s benchmarks/discovery.smk outputs/annotation/discovery/candidates.tsv --keep-going
cat outputs/annotation/discovery/candidates_summary.txt
```
`discovery.max_families: 100` (178 genomes, 7.8 Gbp, 47 families with several genera). The chain: download the 35 GB sequence file -> `orthodb_fasta` (joins it with the eukaryote OG table into `>gene|og`; 24 GB, hours) ->
`orthodb_diamond_index` (32 GB) -> per genome Augustus (<= 7 h, 1 CPU) -> proteins -> DIAMOND (8 threads, 32 GB) -> OG per protein -> candidates. If the dry run shows `fetch_orthodb_file` for `OG2genes`
too, the recorded script path differs from your shell's (the sandbox and your shell spell the project path differently); that file is already on disk, so touch it (`touch outputs/orthodb/raw/odb13v0_OG2genes.tab.gz`) and rerun the dry run.

Compute report after the run (requested vs used per rule, from the cluster logs):
```bash
python3 ~/phd/env_predictors/tools/resource_history.py collect /tmp/disc_jobs.tsv --since 2026-11-09 --workflow annotation_workflow
python3 ~/phd/env_predictors/tools/resource_history.py summary /tmp/disc_jobs.tsv --by rule
ls -la outputs/orthodb/raw/odb13v0_og_aa_fasta.gz outputs/orthodb/index/orthodb_2759.dmnd
.pixi/envs/diamond/bin/diamond dbinfo -d outputs/orthodb/index/orthodb_2759.dmnd | grep -E "Sequences|Letters"
```
Paste the summary back: the DIAMOND memory / time against the full database are guesses (32 GB; 60 min + 1.2 min per Mb) until measured.

## 3g. RNA-seq truth for the annotator benchmark genomes, then the benchmark scored against it

```bash
cd annotation_workflow
pixi install --all                                                      # once: env `rnaseq` (hisat2)
serpent -s benchmarks/annotator.smk outputs/benchmark_panel/truth/truth_reports.tsv --config test_subset=true --resources ena_conn=8    # the 9 test-subset benchmark genomes: plan the runs, align the EVIDENCE and JUDGE sets, truth, quality report
column -t outputs/benchmark_panel/truth/truth_reports.tsv | cut -c1-200                # junctions, canonical share, evidence/judge reproducibility, agreement with the published annotation
serpent -s benchmarks/annotator.smk --config test_subset=true benchmark_rnaseq_truth=true        # every tool scored against the RNA-seq junctions (gw_* columns, notebook section 2c)
```
Per genome the alignment budget is `rnaseq_truth.max_gbp_set` Gbp for each of the evidence and judge sets (20 + 20 Gbp in a full run; the test subset uses `test_max_gbp_set` = 6 Gbp and 2 runs per set). `ena_conn` limits simultaneous ENA downloads. Look first at `truth_reports.tsv`: `evidence_confirmed` / `judge_found_10plus`
tell how reproducible the truth is (they cap what any tool can agree on), `canonical_share` should be > 0.9 for most genomes, and `published_introns_supported` shows how well the published annotation agrees with the RNA-seq.

## 3h. BUSCO predictor head-to-head (decides the predictor of phase 2; do this BEFORE step 1's `run_busco` jobs)

BUSCO 6.1.0 `--miniprot` / `--metaeuk` / `--augustus` on one random genome per family plus the Bin Chicken genomes, scored by complete single-copy markers, pass rates, per-marker occupancy, agreement between predictors,
cost, and (network) BUSCO on the published proteome. Plan and stage 0 results: `annotation_workflow/PLAN_busco_predictor.md` (sections 2, 8, 9). Code: `rules/busco_compare.smk`, config block `busco_compare:`. Targets go BEFORE `--config`.

**Scope (user, 2026-11-11):** micro-eukaryotes, protists and fungi; animals and land plants (the config's `skip_phyla`) are NOT in the panel (green algae stay); families whose assemblies are all fragmented are IN
(`min_contig_n50: 0`); the 263 unresolved P10K genomes join the Bin Chicken stratum (903 genomes); decision-rule thresholds as in the plan; no fixed compute budget; no arm size limits needed.
Panel: 719 families (Fungi 560, Other eukaryotes 114, green algae 45; 51 Gb, median 37 Mb, max 2.3 Gb) + 903 Bin Chicken genomes (15 Gb) = 1,622 genomes x 3 arms.

**Stage 1 (pilot): done 2026-11-10** (18 genomes x 3 arms, 56 steps, 2 h 17 min; log `2026-11-10T160153`). One Augustus run failed (wrong-case model name, fixed; that Cnidaria genome is no longer in the panel).
Measured cost (CPU-s = a + b x Mb): miniprot 922 + 4.4, MetaEuk 333 + 37, Augustus 213 + 3.5; the resource requests in the config are now set from the pilot (about 3x the fits).

**Stage 2: the full panel (4,866 BUSCO jobs, 4,830 after reusing the 36 pilot runs that are in it; projected ~1,500 CPU-h: miniprot ~500, MetaEuk ~800, Augustus ~160; a few hours to a day of wall time depending on the queue).**
```bash
cd annotation_workflow
serpent -s benchmarks/busco_predictor.smk -n outputs/annotation/busco_compare/summary.tsv          # only bc_panel + bc_collect: the panel is a checkpoint
serpent -s benchmarks/busco_predictor.smk outputs/annotation/busco_compare/summary.tsv --config busco_retries=1 --keep-going --rerun-triggers mtime
python scripts/busco_compare.py report --panel outputs/annotation/busco_compare/panel.tsv --runs outputs/annotation/busco_compare/runs --predictors miniprot metaeuk augustus
head -n 30 outputs/annotation/busco_compare/panel_summary.txt                                    # expect 719 reference + 903 Bin Chicken genomes
```
`bc_panel` runs locally (~10 s) and rewrites the panel because the settings changed since the pilot; the 36 genomes it shares with the pilot keep their results (`runs/` is shared). `--rerun-triggers mtime` stops
changed code from rerunning the pilot's jobs. `report` exits non-zero and lists failed or missing runs, more than one BUSCO version, and the measured cost per predictor. **Paste back the `report` output.** If jobs failed:
the last 30 lines of `logs/bc_run/<arm>/<acc>.log`; to redo a failed genome delete `runs/<arm>/<acc>` and rerun the same command.

Then the comparison, the phase-2 projection and the notebook (the ceiling is optional and needs network):
```bash
serpent -s benchmarks/busco_predictor.smk notebooks/rendered/busco_predictor/busco_predictor.ipynb          # bc_compare + bc_phase2_sizes (~2 min) + notebook
# ceiling: panel genomes with a published proteome (P10K protein URL, RefSeq twin), BUSCO -m proteins on each
serpent -s benchmarks/busco_predictor.smk outputs/annotation/busco_compare/ceiling_list.tsv --config busco_ceiling=true
wc -l outputs/annotation/busco_compare/ceiling_list.tsv                                          # check before the downloads start
serpent -s benchmarks/busco_predictor.smk notebooks/rendered/busco_predictor/busco_predictor.ipynb --config busco_ceiling=true --resources orthodb_conn=2 --keep-going
```
The executed notebook, with every table (CSV) and figure (PNG + SVG), is in `notebooks/rendered/busco_predictor/` (gitignored like the other rendered notebooks: copy the folder to keep it with the verdict); the key
findings and the decision-rule verdict are its first cells. **Paste back** the verdict cell and `tables/decision_ranking.csv`. If the verdict is a switch: edit `metapackage_workflow/scripts/run_busco.py` (add the
predictor flag; for Augustus also the private config folder and `--augustus_species` of `busco_compare_run.py`, and teach `busco_run.BuscoRun` the id-less Augustus headers), then phase 2.
Baselines for scale: 3,765 successful miniprot `run_busco` jobs of October (2 CPUs): ~1.5k CPU-h, median wall 7 min (< 20 Mb) to 46 min (> 600 Mb), peak memory 0.6-6 GB (max 23 GB).

Stale-output traps: the runs live in `outputs/annotation/busco_compare/runs/<arm>/<acc>/` and are shared by the pilot and the full panel; changing the BUSCO version or an arm's options needs a new `out_dir`
(or deleting the arm's folder). `bc_phase2_sizes` scans the BUSCO results folder (~1.5 min) and goes stale as phase 2 progresses; delete `outputs/annotation/busco_compare/phase2_genomes.tsv` to refresh it.
Limits to know: the projection to phase 2 is a straight-line fit to genomes of up to 657 Mb (pilot) and 2.3 Gb (panel); phase 2 also has animals and land plants (the notebook shows the projection for the in-scope genomes and,
separately, for all of them, which is an extrapolation); "Other eukaryotes" is only 114 families in this database.

## 3i. Annotator benchmark for the DB-annotation decision (tool for tier A, `max_genome_mb` for tier B; deadline 2026-11-25)

Plan: `annotation_workflow/PLAN_db_annotation_by_dec2.md`. Question: which gene predictor annotates the eukaryote reference DB (tier A = fungi + P10K + algae, 6.7k genomes, 0.39 Tbp; tier B = every other genome up to `max_genome_mb`),
with measured accuracy AND cost. The branch `annotation-bench` (worktree `/mnt/hpccs01/home/n9985158/phd/euk-singlem-bench`, merged into `annotation` when no job of a live run is queued) adds: BUSCO in protein mode on each tool's
predicted proteome (`bm_proteome`, `bm_busco`), CPU / memory per Mb with a fit (`runtime.tsv` has `cpu_seconds`, `max_rss_mb`, `n_refs`), explicit RNA-seq exclusions (`benchmark.rna_exclude`), RefSeq <-> GenBank sequence names from the
assembly report (`benchmark_genomes.py fix-contigs`), a panel A genome list (`--config benchmark_panel_a=true`), scoring against the RNA-seq truth for genomes without a published annotation (`score_rna_only.py`), a cost-against-references run
(`bm_scaling`) and the decision memo (notebook section 8). Targets go BEFORE `--config`.

**Step 1 (day 0, any time, no merge needed; code of `annotation` as it is): the first scored run of the 9 test genomes.** Needs the RNA-seq truth of 2026-11-09 (it is on disk) and the test subset's marker references.
```bash
cd annotation_workflow
serpent -s benchmarks/annotator.smk --config test_subset=true benchmark_rnaseq_truth=true --keep-going        # 102 jobs before the merge, 121 after (adds bm_proteome, bm_busco): 9 x (reference, truth, 4 tools, 4 comparisons) + collect + notebook; Augustus on 41-82 Mb ~ 1 h each
```
Expect `outputs/annotation/test_subset/benchmark/{summary,runtime,per_og,per_model}.tsv` and `notebooks/rendered/test_subset/annotator_benchmark.ipynb`. Tell the agent it finished (the files are readable from the sandbox; nothing to paste).
Known and intended with this code version: *Naegleria* still has contig names that do not fit (fixed on the branch), the *Trypanosoma* and *Blepharisma* RNA numbers are to be ignored (excluded on the branch); the test-subset marker references are tiny
(60 OGs per clade from ~1,100 OrthoDB organisms: 58-1,469 proteins), so miniprot / MetaEuk recall and BUSCO-on-proteome are NOT representative: Augustus numbers, intron precision and the cost per Mb are what this run is for.

**Step 2 (day 0): the full marker references** (the panel A run is not a test subset: it needs the OrthoDB `og_aa_fasta` join, the same as the discovery step 3f, ~35 GB download, then hours of joins; no DIAMOND index is needed):
```bash
cd annotation_workflow
serpent outputs/annotation/markers/refsets/other.faa --keep-going            # og_stats, og_candidates, og_references, og_refsets (all 10 refsets)
grep -c ">" outputs/annotation/markers/refsets/*.faa                       # expect ~3,000-8,000 proteins per refset (the test subset has 58-1,469)
```
**Step 3: DONE 2026-11-17** (`annotation-bench` merged into `annotation`, 263 annotation tests pass; no metapackage / tree file changed, so the running phase 2 is unaffected). The merge also carries the fix of the 2026-11-13
`bm_compare` failures: optional inputs are read with `_first()` (the old `input.junctions[0]` gave the first letter of the path). Step 1 is now a 121-job run (dry run): 32 `bm_compare`, 4 `rt_report`, 36 `bm_proteome`, 45 `bm_busco` (BUSCO on each tool's predicted proteome: the reference-free metric), collect, notebook.

**Step 4 (day 1 after the merge, ~10 min): look at the genome list before anything expensive runs.**
```bash
cd annotation_workflow
serpent -s benchmarks/annotator.smk outputs/annotation/benchmark_panel_a/genomes.tsv --config benchmark_panel_a=true
column -t -s$'\t' outputs/annotation/benchmark_panel_a/genomes.tsv | cut -c1-200      # 28 genomes: 10 RefSeq, 5 P10K, 13 with no published annotation (source panel_rna), 849 Mb in total
```
**Step 5 (day 1-2): the panel A run** (RNA-seq truth of the judge set only, 10 Gbp per genome; 4 tools; BUSCO on 4 proteomes + the published one; cost scaling on one genome). Needs `pixi install --all` once (env `rnaseq` and `busco` exist already).
```bash
cd annotation_workflow
serpent -s benchmarks/annotator.smk notebooks/rendered/annotator_benchmark_panel_a.ipynb --config benchmark_panel_a=true benchmark_rnaseq_truth=true benchmark_scaling=true --resources ena_conn=8 --keep-going
```
~560 jobs. Cost estimate: RNA alignment 28 x <= 10 Gbp (8-34 wall-min per Gbp, mostly download; CPU a third of it), Augustus ~850 Mb x ~1-1.7 CPU-min per Mb = 15-24 CPU-h, MetaEuk ~ 40 s per Mb, miniprot minutes, BUSCO
proteins ~1 CPU-min each. Reads `outputs/annotation/benchmark_panel_a/` and writes the executed notebook `notebooks/rendered/annotator_benchmark_panel_a.ipynb` (decision memo = section 8, tables in
`notebooks/rendered/tables/annotator_benchmark_panel_a/`, e.g. `decision_memo.md`, `decision_table.tsv`, `projection.tsv`). Re-run the same command after a failure (`--keep-going` skips genomes that failed); `truth_reports.tsv` lists genomes whose RNA-seq
truth failed its checks (`truth_ok = no`: they stay in the marker and BUSCO results, not in the RNA-seq ones).

**Publication figures** (merged into `annotation` 2026-11-20, plan `phd/BENCHMARK_FIGURES_PLAN.md`): `serpent -s benchmarks/annotator.smk figures/benchmark/print/test_subset_main.pdf --config test_subset=true` (add `benchmark_panel_a=true` for the panel A run) draws the main figure from the run's tables
(`scripts/figure_benchmark_main.py`, rule `figure_benchmark_main`), colour (`print`) and two-colour (`duotone`), png + pdf. Only reads tables, 1 CPU, seconds.
Supplementary S1-S7 are the rules `figure_benchmark_s1_heatmap` ... `s7_references` (same folder, `<run>_<name>`); `benchmark.figures_extra_runs` adds runs to S5 and S7.

**Step 5b: the per-phylum run (the full analysis; added 2026-11-20).** Two genomes of every phylum with a published-annotation candidate (5-150 Mb): the highest and the lowest contig N50 (about 41 genomes, 21 phyla,
~2 Gb, ~30-40 Augustus CPU-h), full marker references, RNA-seq truth (judge set only; Euglenozoa and Ciliophora get none: trans-splicing / 15-25 bp introns; a genome with no usable public runs gets none either, the plan step asks ENA live).
```bash
cd annotation_workflow
serpent -s benchmarks/annotator.smk --config benchmark_per_phylum=true benchmark_rnaseq_truth=true --resources ena_conn=8 --keep-going
```
Expect: `outputs/annotation/benchmark_per_phylum/{genomes,summary,runtime,per_og,busco_proteins}.tsv`, the executed notebook `notebooks/rendered/annotator_benchmark_per_phylum.ipynb`, and the figures `figures/benchmark/{print,duotone}/all_per_phylum_{main,s1_heatmap,...,s7_references}.{png,pdf}`.
**It also rebuilds the OrthoDB sequence file** (`outputs/orthodb/index/orthodb_2759.faa`, ~35 GB download, then `og_references` and the DIAMOND index): the file was deleted after step 2 (2026-11-13), so a plain `-s benchmarks/annotator.smk` run wants it too. `genome_list` is cheap. Look at the genome list first:
`serpent -s benchmarks/annotator.smk outputs/annotation/benchmark_per_phylum/genomes.tsv --config benchmark_per_phylum=true` then `column -t -s$'\t' outputs/annotation/benchmark_per_phylum/genomes.tsv | cut -c1-200`
(columns `phylum`, `contig_n50`, `n50_rank` = high / low / only). Re-run the same command after a failure. `benchmark.figures_extra_runs` adds runs to S5 / S7 (e.g. the test subset next to the full references).

**What to decide before reading the memo:** `benchmark.decision.budget_cpu_hours` (config; 20,000 is an ASSUMPTION): the CPU-hours you can spend on tiers A + B. The memo shows CPU-hours per size cap for each tool, so the cap can also be read off for another budget.
Helixer is not in this run (needs a GPU env, no protist model; TODO).

## 3c. Build the metapackage from the OrthoDB markers (after step 3)

```bash
cd metapackage_workflow
serpent -s subworkflows/generate_metapackage.smk --config marker_source=orthodb --rerun-triggers mtime -n   # dry run: check the DAG first
```
This reads the exported marker list, QC manifest and HMMs from `../annotation_workflow/outputs/annotation/export/` (`export_hmms` builds
the HMMs: MAFFT + hmmbuild of each marker's reference proteins; markers with fewer than `markers.hmm_min_sequences` references are dropped).
BUSCO still decides which genomes pass QC. Not supported with this setting: subset runs and `singlem.derep.enabled`.
Packages, windows and transcripts are written to `outputs/orthodb_markers/` (not `outputs/singlem/`): OrthoDB ids look like BUSCO ids
("12345at2759") but name other genes, so the two builds never share paths. The executed intron notebook goes to
`notebooks/rendered/orthodb_markers/`. The tree workflow still reads `outputs/singlem/input` (BUSCO genes) unless its
`metapackage.singlem_input_dir` is changed.

## 4. Tree workflow: one tree per external set (after phase 2)

One tree per set of `external.sets` in `annotation_workflow/config/external_sets.yaml` (references + that set), trees in `output/<set>/`; the set's
BUSCO results are in `../annotation_workflow/outputs/external_sets/external/busco/<group>/` (bc-euks and the 263 unresolved references: group `external`,
rumen-euks: `rumen-euks`), its QC / galah / aggregation in `../annotation_workflow/outputs/external_sets/<set>/` (since the workflow split; the tree
includes those rules). Branch `tree-multiset`.

**Once, after merging the branch** (nothing of the tree or annotation workflow running): move the old single-set outputs, then check that
nothing reruns (expect only the tree jobs, which have never run on the full data: ~1,585, and zero `run_external_busco`):
```bash
cd tree_workflow
bash scripts/move_to_external_sets.sh
serpent output/bc-euks/published_to.txt -n --rerun-triggers mtime
```
Always use `--rerun-triggers mtime` here: the default triggers rerun all 903 external BUSCO jobs (`busco_run` changed on Nov 10).

**Wait for the references**: the trees read `metapackage_workflow/outputs/singlem/input` (2026-10-20, before phase 2) and the derep
representatives (2026-08-27); run derep and the metapackage aggregation first, or every tree is built on the old references.

```bash
# rumen-euks, BUSCO part: independent of the reference refresh, can run now. BUSCO on all 1,930 bins, candidate QC, then galah (1 job, 32 CPUs)
serpent ../annotation_workflow/outputs/external_sets/rumen-euks/metadata/busco_quality_control_results.tsv --rerun-triggers mtime --keep-going
# rumen-euks end to end (tree, taxonomy, notebooks, publish to ~/trees/rumen-euks/<date_time>/)
serpent output/rumen-euks/published_to.txt --rerun-triggers mtime --keep-going
# bc-euks end to end; or plain `serpent --rerun-triggers mtime --keep-going` for every set
serpent output/bc-euks/published_to.txt --rerun-triggers mtime --keep-going
```
rumen-euks plan (dry run 2026-11-20, up to the galah checkpoint: 1,958 jobs = 1,930 BUSCO + 28; the tree jobs after galah are added when it is done): BUSCO
1,930 + candidate QC and report 2 + galah 2 + final QC/report/aggregation 3, then per tree variant ~(N reps) merge (local) + FAMSA + BMGE (258 each for
bc-euks, one `derep` tree) + 8 + 3 notebooks + publish. Cost: BUSCO <= ~600 CPU-h used
(all 1,930 bins, 97 Gb; measured miniprot 922 CPU-s + 4.4 CPU-s/Mb) and the tree side the same as for bc-euks (it re-aligns all references):
family5 (2.3k tips) took 48.5 CPU-h of FAMSA and 0.6-1.2 CPU-h per FastTree, so ~24k tips is roughly 1-4k CPU-h of FAMSA and ~16-40 h /
~130 GB per FastTree (now the `derep` variants only).

## 5. Genome database overview notebook (any time; needs no BUSCO)

```bash
cd metapackage_workflow
pixi run snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua --use-conda -s subworkflows/generate_metapackage.smk \
    --rerun-triggers mtime notebooks/rendered/genome_database.ipynb
```
Two jobs: `genome_assembly_stats` (~4 min, 36 queries to NCBI Datasets, writes `outputs/metadata/reports/genome_assembly_stats.tsv`) then
`genome_database_notebook`. Tables and figures land in `notebooks/rendered/genome_database_tables/`; make an HTML copy with
`.pixi/envs/notebook/bin/python -m nbconvert --to html notebooks/rendered/genome_database.ipynb`. It is also a target of `rule all`.
Rerun it after phase 1 changes the manifest or taxonomy (delete `genome_assembly_stats.tsv` to requery NCBI).

## 6. Does low marker occupancy distort novelty calls? (taxonomy_analysis/bc-euks, was bin-chicken-euks; 3 trees, ~1 h each)

Bin Chicken genomes have a median marker occupancy of 0.36; the reference genomes used to calibrate the novelty confidence have >= 0.6.
`occupancy_degradation.py` removes whole genes from reference genomes of random taxa until their occupancy matches a random Bin Chicken genome,
builds one tree per replicate on the degraded alignment (same steps as the tree workflow: FastTreeMP, midpoint root, PhyloRank decorate + outliers, monotone RED),
and `analyse_occupancy_degradation.py` compares calls on the degraded and the original tree (paired). Tested on a 260-tip subset (5 min, 2 CPUs).
```bash
cd taxonomy_analysis/bc-euks
PY=../../euk-singlem/tree_workflow/.pixi/envs/taxonomy/bin/python
for s in 1 2 3; do $PY scripts/occupancy_degradation.py design --out /work/microbiome/msingle/josh/occ_deg/rep$s --seed $s; done   # ~1 min each
for s in 1 2 3; do mqsub -t 8 -m 24 --hours 4 -- bash scripts/run_occupancy_degradation.sh /work/microbiome/msingle/josh/occ_deg/rep$s 8; done
# when all three have red/tree.decorated.red_decorated.tree:
$PY scripts/analyse_occupancy_degradation.py /work/microbiome/msingle/josh/occ_deg/rep{1,2,3}      # ~10 min; writes data/occupancy_degradation_*.csv/txt
```
(The work directory must be writable from the sandbox; any other path works.) Check `fasttree.err` ends with the `TreeCompleted` line before analysing.
Paste back `data/occupancy_degradation_summary.txt`.

### 6b. The same at rumen-euks marker counts (3 trees, ~1 h each)

The rumen bins that pass the tree QC (`min_complete_markers: 5`) have 6-17 BUSCO genes (median 7; occupancy ~0.06), far below Bin Chicken.
`--target-genes` gives each degraded genome as many genes as a random passing rumen bin. Runs on the existing reference alignment (the rumen tree is not needed).
Tested on a 260-tip subset (design 6 s, FastTree 4.5 min at 2 CPUs, analysis < 1 min).
```bash
cd taxonomy_analysis/rumen-euks
PY=../../euk-singlem/tree_workflow/.pixi/envs/taxonomy/bin/python
$PY scripts/rumen_target_genes.py      # data/rumen_target_genes.txt: 71 bins, 6-17 genes
cd ../bc-euks
for s in 1 2 3; do $PY scripts/occupancy_degradation.py design --out /work/microbiome/msingle/josh/occ_deg_rumen/rep$s --seed $s --target-genes ../rumen-euks/data/rumen_target_genes.txt; done
for s in 1 2 3; do mqsub -t 8 -m 24 --hours 4 -- bash scripts/run_occupancy_degradation.sh /work/microbiome/msingle/josh/occ_deg_rumen/rep$s 8; done
# when all three have red/tree.decorated.red_decorated.tree:
$PY scripts/analyse_occupancy_degradation.py /work/microbiome/msingle/josh/occ_deg_rumen/rep{1,2,3} --out ../rumen-euks/data/occupancy_degradation_rumen
```
Paste back `rumen-euks/data/occupancy_degradation_rumen_summary.txt`. Every degraded genome is in the lowest occupancy bin (0-0.2), so read section 1
(exact / over / under, original vs degraded tree) and the per-rank table; `design.tsv` has the genes before / target / after per genome.

## What to paste back
* the output of `check_run.py` (it is short and lists problems);
* for a failed job: the last 30 lines of its `logs/<rule>/...log`.
