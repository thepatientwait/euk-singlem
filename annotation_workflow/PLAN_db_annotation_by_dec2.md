# Plan: annotator benchmark decided and the reference DB annotation running by 2026-12-02

Written 2026-11-10 (planning only; nothing implemented). Target (user): by leaving (~2026-12-02, 22 days) the predictor benchmark is done and the reference DB is annotated or running.
Interpretation (user, 2026-11-10): BOTH benchmarks, BUSCO head-to-head first; "full DB" = TIERED (below). Priority order of the user's whole workspace is in `/mnt/hpccs01/home/n9985158/phd/PROJECTS.md`.

## 1. The size of the problem (assembly stats, 39,250 genomes, 2026-11-10)
- 21.3 Tbp in total: Chordata 9.6, Streptophyta 4.9, Arthropoda 4.3, Mollusca 0.9 Tbp; fungi + P10K protists + algae together 0.39 Tbp (6.7k genomes).
- Cumulative: <= 100 Mb 19.9k genomes / 0.69 Tbp; <= 250 Mb 22.3k / 1.1 Tbp; <= 500 Mb 26.4k / 2.6 Tbp; <= 1 Gb 32.2k / 6.8 Tbp.
- Genome-wide Augustus measured 1.2-1.7 min per Mb on one CPU (12 genomes, 13-96 Mb): ~0.5 million CPU-h for everything, ~10k CPU-h for the 0.39 Tbp microbial tier, ~28k CPU-h up to 250 Mb.
  Available compute (user, Nov 4): "hundreds to thousands of CPU-hours"; the queue was busy (~19k queued jobs on Nov 4), 48 h cap per job. Genome-wide cost of miniprot / MetaEuk / Helixer is NOT measured.
So the tool's cost per Mb decides how far the tiers reach; the benchmark has to measure it, not only accuracy.

## 2. Tiers of "the DB annotated"
- **Tier A:** microbial eukaryotes (fungi, P10K protists, algae; 6.7k genomes, 0.39 Tbp) genome-wide with the benchmark winner. Must be launched by the departure date.
- **Tier B:** every other genome up to a size cap `max_genome_mb`, chosen after the benchmark from the winner's cost per Mb and the compute budget (candidates 100 / 250 / 500 Mb). Launched if the budget allows, otherwise queued as the next job.
- **Tier C:** all remaining (large animal and plant) genomes get only the targeted marker annotation of the existing annotation workflow (placement of reference proteins), run later; not part of the departure target.
Fallback if the winner is not known in time: launch Tier A with the best-so-far tool (Tier A is small enough to redo).

## 3. Schedule (D0 = 2026-11-10; "G" = decision gate; dates assume the user starts the runs the same day they are ready)
| Dates | BUSCO head-to-head (agent 1, prompt exists) | Annotator benchmark (agent 2, prompt exists) | DB annotation (agent 3, prompt written at G2) | User |
|---|---|---|---|---|
| Nov 10-13 | Stage 0: build subworkflow, tests, dry run | Stage 0: re-read state, fix open truth items that are cheap (RefSeq <-> GenBank names, exclusions), add genome-wide metrics + cost per Mb, run `bm_*` scoring on the test subset path (dry run, tests) | - | `pixi install --all` in annotation_workflow (envs: annotate, rnaseq, busco); push repos |
| Nov 14-17 | Pilot (user runs), cost projection (stage 1b) | First scored run on the 7 usable truth genomes (RUNBOOK 3g last command), read results | - | Start pilot + first scored run |
| Nov 17-24 | Full panel runs (3,100 + 640 genomes x 3 predictors) | Extend truth to ~25-30 genomes across the clades (fungi, protists, algae, a few animals/plants); score all tools; BUSCO-on-predicted-proteome as a reference-free metric; Helixer check on one GPU genome if an env can be made | - | Start full panel; build truth for extra genomes |
| **Nov 24-26 G1/G2** | Verdict: keep miniprot or switch -> phase 2 can start | Verdict: tool per tier + cost per Mb -> choose `max_genome_mb` | Start | Confirm both verdicts; set the budget |
| Nov 26-29 | - | Decision memo | Rules per tier, resources from the measured cost, tests, dry runs (`-n`) | Review commands |
| Nov 29-Dec 1 | - | - | Hand over RUNBOOK commands | **Launch Tier A (and B if budget)**; check the first jobs ran before leaving |

Hard dependencies: the benchmark run needs the user to start jobs and (for RNA-seq truth) ENA network access from the cluster; agents cannot run anything big. Every "user runs" step is a day of latency at best. Risks, in order of likelihood:
queue waits (nothing in the schedule has slack for a 3-day wait), BUSCO-Augustus not working on `eukaryota_odb12` without a trained species (stage 0 checks it), Helixer GPU availability, truth coverage (3 of 7 truth genomes were unusable: trans-splicing, 15 bp introns, name mismatch), the user's attention shared with the refactor and the bin-chicken figures.
If the queue is slow, drop in this order: Tier B, the Helixer check, the extra truth genomes (keep the 7 + any that are ready).

## 4. Scope of the annotator benchmark for this deadline (agent 2; reduced benchmark v2)
IN: score miniprot / miniprot_sensitive / MetaEuk / Augustus (already coded, tested on synthetic data and one real genome; never scored on real truth) against the RNA-seq truth (`benchmark_rnaseq_truth=true`) on the usable truth genomes, genome-wide metrics (`gw_*`: intron precision, junction recall, recall inside predicted genes) and marker metrics; cost (CPU-s, GB) per Mb for genome-wide use; BUSCO in protein mode on each tool's predicted proteome (completeness without any truth); report per clade (fungi, protists, algae, animals, plants). Tier-A candidates must handle fungi and protists (Helixer has no protist model; Augustus needs a species model per clade: `benchmark.augustus_species`).
OUT (park in TODO): GlimmerHMM, SNAP, CodingQuarry, GeMoMa, Spaln, EvidenceModeler / TSEBRA combiners, Funannotate, panel B, marker discovery D3-D6, provenance B5, window-level score B7, looser intron match B8. Run them only after the departure.
Genome choice for the truth set comes from `outputs/benchmark_panel/panel.tsv` (panel A, 60 families, 12 with RNA only); prefer small genomes (alignment budget is the cost).

## 5. Synergy to decide at G1/G2 (not now)
If the DB annotation produces a proteome for each genome, BUSCO could be run in protein mode on those proteomes instead of genome mode (much cheaper). That would only help the tiers that get annotated, and the tree needs all genomes, so the BUSCO head-to-head stays the gate for the tree. Revisit when both verdicts exist.

## 6. Open items for the user
1. Real CPU-h and number of concurrent jobs you can use for the DB annotation (sets `max_genome_mb`).
2. Whether the visit needs anything shown beyond "benchmark done, annotation running" (slides, a table of tools by clade).
3. Who starts which run on which day (the schedule assumes you can launch within a day of being told).
