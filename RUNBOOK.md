# RUNBOOK: what to run, in order

Everything here is run by you from your login shell (the assistant's sandbox only does dry runs, unit tests and
small trials). Each step says what to expect and what to paste back if something looks wrong.
`serpent` is the user's alias for `snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua` (the profile sets `use-conda` and the `snakemake_mqsub` submitter; it does NOT add `--keep-going`, so add it for multi-job runs); run it from inside the workflow directory.

## 0. Free disk space first (BUSCO results are ~340 MB each)

```bash
cd metapackage_workflow
pixi run python scripts/condense_busco_runs.py outputs/busco                       # report only: how much would be freed
pixi run python scripts/condense_busco_runs.py outputs/busco --apply --threads 8   # do it (or: mqsub -t 8 -m 8 --hours 4 -- ...)
cd ../tree_workflow
../metapackage_workflow/.pixi/envs/default/bin/python ../metapackage_workflow/scripts/condense_busco_runs.py output/external/busco --apply --threads 8
xargs -a output/external/metadata/stale_busco_dirs.txt rm -rf                      # the 108 stale external BUSCO dirs (list is in that file)
```
Expect: `{'condensed_now': ~9000}; freed ~3000 GB`-sized numbers; nothing downstream reruns.

## 1. Finish the TSA download, then phase 2 (BUSCO etc.)

```bash
cd metapackage_workflow
serpent -s subworkflows/download_data.smk            # expect 4 jobs: download_tsa GDKK00000000.1, cleanup, manifest, all
serpent -s subworkflows/generate_metapackage.smk --rerun-triggers mtime     # ~29k BUSCO jobs + TSA in transcriptome mode
```
Afterwards, check that the TSA genomes are in the manifest: `grep -c /tsa/ outputs/metadata/manifests/genomes_to_process.paths` (expect 377).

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
serpent --config test_subset=true run_benchmark=true      # one benchmark genome per refset, ~20 min; needs the test subset's refsets
pixi run python scripts/check_run.py --test-subset
serpent --config run_benchmark=true                       # 3 genomes per refset (config benchmark.*); 4 tools each, hours; or put on the queue
```
Results: `outputs/annotation/benchmark/{summary,per_og,per_model,runtime}.tsv` (`per_model` = where each predicted gene sits in the published
annotation; `truth.tsv` per genome has the evidence tier of each marker OG: look at `weak_reason` to see why an OG was not strong; `benchmark.truth_tier: any` scores all) and the notebook `notebooks/rendered/annotator_benchmark.ipynb`
(key findings at the top: best tool by recall, what a second tool adds, intron recovery, cost). The published annotations are
downloaded from CNCB (the P10K links); if the cluster cannot reach them, `outputs/annotation/benchmark/reference/<acc>.{gff,faa}.gz`
can be put there by hand and Snakemake will use them. The genome's own species and genus are removed from the references first.

## 3a. Benchmark v2 genome panels (small, any time)

```bash
cd annotation_workflow
serpent benchmark_panel                      # panel A (60 truth-rich families) + panel B (250 random): outputs/benchmark_panel/panel.tsv
python scripts/benchmark_panel.py provenance outputs/benchmark_panel/panel.tsv outputs/benchmark_panel/panel_provenance.tsv --only-panel A   # needs NCBI
```
Uses the truth-source scan in `outputs/benchmark_panel/scan/` (rerun `scripts/scan_truth_sources.py` to refresh it). Settings: `benchmark_panel:` in the config.

## 3d. RNA-seq intron truth of a panel genome (first test; needs `pixi install --all` once for the `rnaseq` env)

```bash
cd annotation_workflow
pixi install --all
serpent outputs/benchmark_panel/truth/GCF_001720195.1/judge_truth.tsv      # Cryptococcus depauperatus, 16 Mb: plan, HISAT2 index, align the judge runs, truth
cut -f1-3 outputs/benchmark_panel/truth/GCF_001720195.1/runs.tsv | head     # which runs went to evidence / judge (never the same study or sample)
awk -F'\t' 'NR>1{n++; c+=($NF=="yes")} END{print n, "junctions,", c/n, "canonical"}' outputs/benchmark_panel/truth/GCF_001720195.1/judge_truth.tsv
```
Expect ~10-30k junctions and mostly canonical (GT-AG) motifs for a fungus. Each run is 5-15 Gbp of FASTQ (downloaded to a temporary folder and deleted after alignment).
`evidence_truth.tsv` (the other set) is what tools with RNA-seq evidence (arm E2) may use. Settings: `rnaseq_truth:` in the config.

## 3e. Marker discovery from predicted genes (data-driven candidate OGs)

```bash
cd annotation_workflow
serpent outputs/annotation/test_subset/discovery/candidates.tsv --config test_subset=true   # 200 families, 365 genomes (discovery.test_families): Augustus ~400-650 CPU-h, DIAMOND, candidates
cat outputs/annotation/test_subset/discovery/candidates_summary.txt                       # genomes, families, multi-genus families, candidates and conservation per clade
serpent outputs/annotation/discovery/candidates.tsv                                       # all 643 families / 1,083 genomes (~600 CPU-h of Augustus, DIAMOND not measured yet)
```
Then set `markers.candidate_source: discovery` in `config/config.yaml` (the rule `og_candidates_from_discovery` takes over from `og_candidates`) and run steps 2-3 as usual. Needs the
OrthoDB sequences and DIAMOND index of step 2 (`orthodb_diamond_index`). Look first at the share of proteins that got an OG (`assign_stats.tsv` of a genome) and at the median conservation.

## 3f. Discovery with the FULL OrthoDB database, 100 families (and the compute it costs)

```bash
cd annotation_workflow
serpent -n outputs/annotation/discovery/candidates.tsv          # dry run first: expect ONE fetch_orthodb_file (the 35 GB og_aa_fasta), orthodb_fasta, orthodb_diamond_index, 178 x (disc_augustus, disc_proteins, disc_diamond, disc_assign)
serpent outputs/annotation/discovery/candidates.tsv --keep-going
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
serpent outputs/benchmark_panel/truth/truth_reports.tsv --config test_subset=true --resources ena_conn=8    # the 9 test-subset benchmark genomes: plan the runs, align the EVIDENCE and JUDGE sets, truth, quality report
column -t outputs/benchmark_panel/truth/truth_reports.tsv | cut -c1-200                # junctions, canonical share, evidence/judge reproducibility, agreement with the published annotation
serpent --config test_subset=true run_benchmark=true benchmark_rnaseq_truth=true        # every tool scored against the RNA-seq junctions (gw_* columns, notebook section 2c)
```
Per genome the alignment budget is `rnaseq_truth.max_gbp_set` Gbp for each of the evidence and judge sets (20 + 20 Gbp in a full run; the test subset uses `test_max_gbp_set` = 6 Gbp and 2 runs per set). `ena_conn` limits simultaneous ENA downloads. Look first at `truth_reports.tsv`: `evidence_confirmed` / `judge_found_10plus`
tell how reproducible the truth is (they cap what any tool can agree on), `canonical_share` should be > 0.9 for most genomes, and `published_introns_supported` shows how well the published annotation agrees with the RNA-seq.

## 3h. BUSCO predictor head-to-head (decides the predictor of phase 2; do this BEFORE step 1's `run_busco` jobs)

One random genome per family (2,728 with the plan's eligibility) + the 640 Bin Chicken genomes, each with BUSCO 6.1.0 `--miniprot` / `--metaeuk` / `--augustus`, scored by complete single-copy markers,
pass rates, per-marker occupancy, agreement between predictors, cost, and (network) BUSCO on the published proteome. Plan and results of stage 0: `annotation_workflow/PLAN_busco_predictor.md`
(sections 2 and 8). Everything is in the annotation workflow (`rules/busco_compare.smk`, config block `busco_compare:`); targets go BEFORE `--config`.

**Stage 1: pilot (18 genomes x 3 arms = 54 BUSCO jobs, hours; the Augustus job on the ~600 Mb genomes is the unknown).**
```bash
cd annotation_workflow
pixi install --all                           # once: creates .pixi/envs/busco (BUSCO 6.1.0 + miniprot, MetaEuk, Augustus ...) and updates pixi.lock
serpent -n outputs/annotation/busco_compare/test_subset/summary.tsv --config test_subset=true run_busco_compare=true busco_retries=1
serpent outputs/annotation/busco_compare/test_subset/summary.tsv --config test_subset=true run_busco_compare=true busco_retries=1 --keep-going
```
Dry run: only `bc_panel` and `bc_collect` (the panel is a checkpoint, so the 54 `bc_run` jobs appear after it ran: the real run prints them). Expect: `bc_panel` (local, ~10 s), 54 `bc_run`, `bc_collect`;
`outputs/annotation/busco_compare/test_subset/panel_summary.txt` (12 families: Metazoa, Fungi, Viridiplantae and Other eukaryotes at small / median / large genome sizes, up to ~660 Mb; 6 Bin Chicken
genomes from 1.5 to 420 Mb). `busco_retries=1`: one retry with doubled memory/time, so a job that dies at the walltime is not repeated at full length (default 2). The resource requests of `bc_run` are GUESSES
(`busco_compare.arms.*.base_minutes` ... in the config, capped at 48 h); a job killed for memory or time shows up as failed in the report below. Run the report as soon as the jobs finish (or fail):
```bash
python scripts/busco_compare.py report --panel outputs/annotation/busco_compare/test_subset/panel.tsv --runs outputs/annotation/busco_compare/runs --predictors miniprot metaeuk augustus
cut -f2,7,8,9,10,11,12,20,21,22,24 outputs/annotation/busco_compare/test_subset/summary.tsv | column -t          # genome, clade, Mb, predictor, failed, single, dup, wall_s, cpu_s, peak MB, Augustus model
python3 ~/phd/env_predictors/tools/resource_history.py collect /tmp/bc_jobs.tsv --since 2026-11-10 --workflow annotation_workflow --rule bc_run
python3 ~/phd/env_predictors/tools/resource_history.py summary /tmp/bc_jobs.tsv --by arm                           # requested vs used, per predictor
serpent notebooks/rendered/busco_predictor/test_subset/busco_predictor.ipynb --config test_subset=true run_busco_compare=true     # compare + phase-2 sizes (~2 min) + notebook; read only its cost section and the figures
```
**What to paste back (stage 1b):** the `report` output, the `cut ... | column` table, the `resource_history` summary, and any `bc_run` log tail of a failed job (`logs/bc_run/<arm>/<acc>.log`). The agent then projects the
phase-2 cost per predictor from these, sets `busco_compare.arms.augustus.max_genome_mb` (and the other limits), and asks you (one batched question) to confirm the decision rule, the compute budget, the Augustus
coverage, the Bin Chicken stratum size, the 263 unresolved P10K genomes and whether the 337 fragmented-only families join (`min_contig_n50: 0`). The pilot notebook compares only 12 + 6 genomes: its verdict is NOT a result.
Measured baseline for scale (3,765 successful miniprot `run_busco` jobs, 2 CPUs): ~1.5k CPU-h in total, median wall 7 min (< 20 Mb) to 46 min (> 600 Mb), peak memory 0.6-6 GB (max 23 GB). Stage-0 trial on a 9 Mb genome: miniprot
200 s wall / 536 CPU-s, MetaEuk 127 s / 340 CPU-s, Augustus 154 s / 400 CPU-s (the cost is mostly a fixed part independent of the genome).

**Stage 2: the full panel (after 1b; ~3,370 genomes x 3 arms minus the arm limits, minus the pilot's 54 runs, which are reused).**
```bash
serpent -n outputs/annotation/busco_compare/summary.tsv --config run_busco_compare=true       # again only the checkpoint; the panel is ~2,728 + 640 genomes
serpent outputs/annotation/busco_compare/summary.tsv --config run_busco_compare=true --keep-going
python scripts/busco_compare.py report --panel outputs/annotation/busco_compare/panel.tsv --runs outputs/annotation/busco_compare/runs --predictors miniprot metaeuk augustus --limit augustus=<max_genome_mb>
# ceiling (needs network): first the RefSeq assembly summaries and the list of panel genomes that have a published proteome ...
serpent outputs/annotation/busco_compare/ceiling_list.tsv --config run_busco_compare=true busco_ceiling=true
wc -l outputs/annotation/busco_compare/ceiling_list.tsv                                          # genomes with a proteome (P10K + RefSeq twins); check before the downloads start
# ... then the proteome downloads, BUSCO -m proteins on each, the comparison tables and the notebook
serpent notebooks/rendered/busco_predictor/busco_predictor.ipynb --config run_busco_compare=true busco_ceiling=true --resources orthodb_conn=2 --keep-going
```
`report` exits non-zero and lists failed or missing runs, more than one BUSCO version in the results, and the measured cost. The executed notebook, with every table (CSV) and figure (PNG + SVG), is in
`notebooks/rendered/busco_predictor/` (gitignored like the other rendered notebooks: copy the folder, e.g. to a dated `snapshots/` folder, to keep it with the verdict); the key findings and the decision-rule verdict are the
first cells. Paste back the verdict cell and `tables/decision_ranking.csv`. If the verdict is a switch: edit `metapackage_workflow/scripts/run_busco.py` (add the predictor flag; for Augustus also the
private config folder and `--augustus_species` of `busco_compare_run.py`, and teach `busco_run.BuscoRun` the id-less Augustus headers), then phase 2.

Stale-output traps: the runs live in `outputs/annotation/busco_compare/runs/<arm>/<acc>/` and are shared by the pilot and the full panel; changing the BUSCO version or an arm's options needs a new `out_dir`
(or deleting the arm's folder). `bc_phase2_sizes` scans the BUSCO results folder (~1.5 min) and goes stale as phase 2 progresses; delete `outputs/annotation/busco_compare/phase2_genomes.tsv` to refresh it.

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

## 4. Tree workflow (after phase 2)

```bash
cd tree_workflow
serpent -n --rerun-triggers input mtime              # dry run first: expect 263 run_external_busco jobs (unresolved genomes)
serpent --rerun-triggers mtime                       # raise build_tree memory to ~24 GB in config first
```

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

## 6. Does low marker occupancy distort novelty calls? (bin-chicken-euks; 3 trees, ~1 h each)

Bin Chicken genomes have a median marker occupancy of 0.36; the reference genomes used to calibrate the novelty confidence have >= 0.6.
`occupancy_degradation.py` removes whole genes from reference genomes of random taxa until their occupancy matches a random Bin Chicken genome,
builds one tree per replicate on the degraded alignment (same steps as the tree workflow: FastTreeMP, midpoint root, PhyloRank decorate + outliers, monotone RED),
and `analyse_occupancy_degradation.py` compares calls on the degraded and the original tree (paired). Tested on a 260-tip subset (5 min, 2 CPUs).
```bash
cd bin-chicken-euks
PY=../euk-singlem/tree_workflow/.pixi/envs/taxonomy/bin/python
for s in 1 2 3; do $PY scripts/occupancy_degradation.py design --out /work/microbiome/msingle/josh/occ_deg/rep$s --seed $s; done   # ~1 min each
for s in 1 2 3; do mqsub -t 8 -m 24 --hours 4 -- bash scripts/run_occupancy_degradation.sh /work/microbiome/msingle/josh/occ_deg/rep$s 8; done
# when all three have red/tree.decorated.red_decorated.tree:
$PY scripts/analyse_occupancy_degradation.py /work/microbiome/msingle/josh/occ_deg/rep{1,2,3}      # ~10 min; writes data/occupancy_degradation_*.csv/txt
```
(The work directory must be writable from the sandbox; any other path works.) Check `fasttree.err` ends with the `TreeCompleted` line before analysing.
Paste back `data/occupancy_degradation_summary.txt`.

## What to paste back
* the output of `check_run.py` (it is short and lists problems);
* for a failed job: the last 30 lines of its `logs/<rule>/...log`.
