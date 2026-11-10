# MEMORY: current state, decisions and gotchas

Last updated: 2026-11-06 (branches: `transcripts` = TSA + galah derep, already merged into `feature/v2-ncbi-hybrid`; `annotation` = OrthoDB/own markers, 16 commits ahead of it, checked out). Update the status table and decisions when they change; put narrative in `HISTORY.md`,
open work in `TODO.md`, code locations in `ARCHITECTURE.md`.

## Project

Eukaryotic SingleM metapackage (`metapackage_workflow`), a genome tree with RED-based taxonomy (`tree_workflow`),
an annotation/marker-set exploration (`annotation_workflow`, skeleton) and a benchmark (`benchmarking_workflow`, early).
Branch `feature/v2-ncbi-hybrid`. Remote `github.com/thepatientwait/euk-singlem`. Run on PBS (aqua); the sandbox cannot
submit via `snakemake_mqsub`, the user starts big runs.

## Status

| Stage | Status |
|---|---|
| Metadata and taxonomy (39,251 genomes) | Done (`taxonomy_mapping.tsv` in new schema; 9,056 complete, 1,116 partial, 263 unresolved) |
| Genome downloads | **Done** (Oct 28). 39,244 expected; 7 p10k zero-byte markers accepted as lost. On disk: ncbi 33,178, p10k 2,751, algae 260, fungi 3,861 |
| BUSCO/QC on the new manifest | ~25%: 9,830 result dirs on disk 2026-11-06 (ncbi 3,763, fungi 3,083, p10k 2,751, algae 233); no metapackage run since 2026-10-30, so phase 2 has not started (dry run plans 29,426 `run_busco` jobs) |
| Intron-aware windows, exon-block transcripts, `*` fix | Implemented and committed; verified on `family5` subset only. Full survey needs phase 2 |
| Per-gene packages (129 genes) | Must be regenerated (new `{introns}` paths, `*` fix) |
| Final metapackage | Not built |
| Genome database overview notebook | Done and run (Nov 4): `metapackage_workflow/notebooks/rendered/genome_database.{ipynb,html}`, tables/figures in `genome_database_tables/`. Genome counts, assembly size, sampling depth, taxonomy completeness, contiguity. BUSCO completeness and QC/derep sections not added yet (TODO 21) |
| TSA transcriptomes | **Downloaded** (2026-10-30: `download_tsa` + manifest finished; 377 projects in `outputs/genomes/tsa/`, 377 `/tsa/` rows in `genomes_to_process.paths`, 39,614 genomes in total). BUSCO transcriptome mode on them not run (part of phase 2) |
| Derep | galah on marker CDS implemented (`extract_marker_cds`, `dereplicate_genomes`); validated on 1,303 genomes. Not run on the full set (needs phase-2 BUSCO) |
| tree_workflow | RED monotone fix, MIXED majority naming, peer copy selection, label masking all done; tested on `family5` only (subset run 2026-10-30 -> 10-31, 1,856/1,856 steps, 7 h 54 min). Full tree not run |
| annotation_workflow | Implemented end to end on branch `annotation` (download, candidates, placement, QC, greedy selection, export, HMMs, QC notebook, annotator benchmark); tested on synthetic data and a few real genomes; no full run yet |
| benchmarking_workflow | Early stage; needs `final.smpkg`; `plan.md` committed locally in the nested repo (not pushed) |

## Decisions in force

- Scope of the full tree (user, 2026-11-10): the tree serves bin-chicken-euks, i.e. the NOVELTY of the novel genomes only. The species guard and introns are not needed for it; the one requirement is not having to rerun all BUSCO later with a better predictor. The annotator benchmark v2 (intron truth, panels, discovery) serves the metapackage windows, not this tree. Proposed (not yet approved): decide the BUSCO predictor by running BUSCO with miniprot / MetaEuk / Augustus on ~60 genomes (see `/mnt/hpccs01/home/n9985158/phd/PROJECTS.md` section 1). The Bin Chicken genomes (~640 cluster reps + 263 unresolved) run through the small `run_external_busco` route, so rerunning them is cheap; the references are the expensive rerun.
- Annotation (Nov 3): both marker sets (BUSCO and OrthoDB) feed both the metapackage and the tree, to compare; markers are chosen per clade (whole Eukaryota has almost no universal OG) by a greedy multi-cover that maximises the genomes reaching a target number of markers; the number of markers per genome is to be tuned with the benchmarking workflow once it works (TODO); the tree-only `external` genomes are annotated too; BUSCO ids and OrthoDB v13 ids are not mapped.
- The user runs workflows with the alias `serpent` (the conda-env `snakemake` + the aqua profile, which sets `--use-conda`; no `--keep-going`); write commands with `serpent`, not `$P` or a spelled-out profile.
- Marker discovery (Nov 6, user): candidate OGs should come from predicted genes of our own genomes (Oct 27 request), not from OrthoDB's tables alone. Discovery set = up to 3 genera per family (one genome per genus) to measure within-family conservation; annotator = Augustus placeholder until the benchmark has a winner; protein -> OG by DIAMOND against OrthoDB (proteins without an OG are not scored). `markers.candidate_source` (orthodb | discovery) chooses the candidate list; everything downstream (references, placement, QC, greedy selection) is unchanged.
- RNA-seq truth source and limits (Nov 9): public short-read RNA-seq from ENA (EMBL-EBI mirror of SRA), found by species (`tax_tree(species)`, `library_strategy=RNA-Seq`, `library_source=TRANSCRIPTOMIC`, >= 0.5 Gbp per run; Nanopore / PacBio excluded), any tissue or condition, matched at SPECIES level (not the assembly's strain). Of the 962 benchmark candidate genomes 525 have a splittable set (>= 2 runs); the 9 test-subset genomes: 4 split by study, 3 only by sample within one study (weaker independence), 2 have no usable RNA-seq (Heterostelium album: 1 run; Synchytrium microbalum: none) and are left out of the RNA assessment. Coverage is skewed to Apicomplexa, Oomycota, Euglenozoa, diatoms and ciliates (80-100 % splittable) and thin in fungi (Ascomycota 30 %, Basidiomycota 47 %). The judge reads are held out from the TOOLS under test, not from the published annotation: RefSeq (Gnomon) and many P10K annotations used public RNA-seq of the same species, so `ref_gw_*` is not an independent baseline.
- First RNA-seq truth results (Nov 9, 7 of the 9 test benchmark genomes; 22 alignments, 0.7-17.5 Gbp each, 20-200 min wall, peak 2.7 GB, CPU time a third of wall: the download dominates): GOOD truth for Coprinopsis (65k junctions, 99 % canonical, 84-86 % reproducible between the evidence and judge runs, published annotation 75 % confirmed), Hyaloscypha (51k, 96 %, 86 %), Aphanomyces (31k), Bathycoccus (3.9k). UNUSABLE by the checks of `rt_report` (`truth_ok`): Trypanosoma cruzi (published annotation has 0 introns; the 5,066 junctions, median length 3 kb, are spliced-leader trans-splicing artefacts: all 54 Euglenozoa candidates are suspect), Blepharisma stoltei (ciliate introns are 15 bp, below the aligner's 20 bp minimum), Naegleria gruberi (the P10K GFF uses RefSeq sequence names NW_*, the genome file GenBank names GG*: every number against the published annotation of that genome is meaningless; `bm_reference` now writes `<acc>.contigs.tsv` and the summary has `reference_contig_share`). Judge sets are shallow for some genomes (Naegleria judge: 1 run, 1,187 junctions).
- Snakemake gotcha (Nov 9): a rule whose params/resources read a checkpoint table (bm_rows(), disc_rows(), ...) must also list the table as an input. A dry run is fine without it, but the cluster job re-parses the workflow for that one rule and stops with "Rule parameter depends on checkpoint but checkpoint output is not defined as input" after ~5 s. Fixed in bm_reference, bm_refs, bm_augustus, disc_diamond.
- Command line: `--config` swallows every following argument as `name=value`, so put targets BEFORE it (`serpent <target> --config test_subset=true`).
- Working style: small runs are done directly; big jobs go on the queue and are listed in `RUNBOOK.md`.

- BUSCO's gene predictor (user, Nov 9): BUSCO 6.x runs MINIPROT by default for eukaryote genomes (`run_busco.py` passes no tool flag), which the user finds not good enough (limited sensitivity to divergent orthologs; our trial: default miniprot found 12/33 markers on *Theileria*, MetaEuk 14, `-k 5 -M 0` 20, Augustus 30). Part of the point of the annotator benchmark is to choose the predictor BUSCO should use instead (BUSCO has `--metaeuk` / `--augustus` switches; a different annotator would need an adapter that writes the `run_*/` layout `busco_run.py` reads). Not changed yet. User confirmed (Nov 9): everything will be rerun with the new predictor, so do NOT start phase 2 until the benchmark has chosen it; the 9,830 miniprot results on disk are then obsolete (delete them when the rerun replaces them; condensing them only helps while disk is short).
- Species guard (Nov 9): `dereplicate_genomes.py` `apply_species_guard` runs after galah when `singlem.derep.preserve_all_species` is true (SET TO FALSE for the next run, Nov 9, to make the tree smaller; false = plain galah; input `taxonomy_mapping.tsv`): in each cluster, every species other than the representative's is split off with its best-quality member (completeness - 5 x contamination) as representative, so every species keeps one; unlabelled genomes stay with the galah representative. Writes `genome_clusters.galah.tsv` (original) and `genome_clusters.species_added.tsv`. On the August clusters (3,089 reps, 5,182 genomes) 400 of 3,301 species had no representative; the guard restores all (3,532 clusters). Galah at ANI 97 will differ, but the same effect is expected. Tests: `tests/test_derep_species_guard.py`.
- `condense_busco_runs.py` FAILED cases (Nov 9): 90 of the BUSCO results (87 p10k, 3 ncbi) have no BUSCO hit at all (C:0 %, M:100 %, tiny assemblies), so there were no `.faa` files and the verification after condensing failed. Fixed in `busco_run.condense_run` (writes an empty `proteins.faa.gz`; test added). Runs already reported FAILED had their empty `busco_sequences` removed and now read as `no_sequences`, which downstream treats as empty: nothing is lost.
- FastTree sizing (measured Nov 9 from the Oct 30 family5 jobs + subsamples): memory ~0.2 GB per MB of alignment FASTA (derep 936 tips, 25 MB: 5.0 GB; all 2,259 tips, 50 MB: 9.0 GB; ~22k columns, ~4 MB per tip), so ~30k tips needs ~120-160 GB, ~39k ~210 GB. Time 33 min for 2.3k tips with only ~2.5 cores used; extrapolated ~25-40 h for 30-39k (N^1.5), against the 48 h queue cap. `build_tree` memory/runtime come from `tree.fasttree_mem_per_aln_mb` / `fasttree_runtime` / `fasttree_max_hours`.
- Genome numbers (taxonomy_mapping, Nov 9): 37,031 complete-taxonomy genomes in 27,300 species (2,020 species have >= 2 genomes, 9,731 genomes beyond one per species), plus 2,334 partial, 263 unresolved, (377 TSA in the manifest). Species-level derep floor is therefore ~30k tips, not a dramatic cut. The novelty estimation needs every known species kept.
- Tree variants: `{derep: all|derep} x {copies: single|multi}`. `single` = Complete BUSCOs only; `multi` adds one Duplicated copy.
- Duplicated copy choice: peer similarity (`multi_copy_selection: peer`) with `min_gain` 0.02; falls back to top BUSCO score.
- MIXED nodes above their rank's RED cutoff take the majority reference name (listed in `mixed_nodes.tsv`). Polyphyletic clade splitting stays **shelved**.
- Reference database taxonomy names are never changed (asserted). Placeholders are `Eukarya_pN`.
- 263 unresolved p10k genomes: tree targets only (routed through the external genomes, `external.include_unresolved`); excluded from the metapackage by `tax_status`.
- Midpoint rooting (`outgroup.enabled: false`); Asgard outgroup caused the PhyloRank crash.
- Windows: best-covered window crossing an intron in <=5% of covering genomes (`max_span_fraction`); `naive` variant is a negative control, off by default.
- Genomic data only for intron analysis; TSA transcripts are spliced, so intron status for them comes from genome relatives or is unknown.
- Transcriptomes: only taxa no genome covers (genomes are trusted more); they go into the tree too (complete/partial taxonomy). BUSCO transcriptome mode (MetaEuk). Derep: galah on marker CDS, `ani: 97`, transcriptomes lose 50 completeness points so genomes win clusters.
- Token rotation is handled by the user.

- The user always runs the Snakemake workflows; the assistant only does dry runs, tests and scratch trials (see `AGENTS.md`).

- Annotator benchmark (Nov 4): the published annotation is NOT ground truth. For the trial genome (*Theileria orientalis* Goon Nure, GCA_003072535.3; Yam et al. 2022, Pathogens 11:801, doi 10.3390/pathogens11070801, PMC9323827) it is a Funannotate consensus (EvidenceModeler) of Augustus, SNAP, GlimmerHMM and GeneMark-ES trained on a related genome + RNA-seq (SRA DRR118936-9), Exonerate protein alignments and Trinity transcripts, then RATT transfer from Shintoku and manual curation in Geneious. So: Augustus is a voter in the yardstick (inflated agreement); the authors had same-genus proteins and RNA-seq that our tools are deliberately denied (own genus removed from the references). Benchmark numbers = agreement with that annotation. Provenance is not in the GFF (source `Genbank`, processor `NCBI annotwriter`); it comes from the GenBank record's references -> PubMed. Fix list: `TODO.md` B1-B9.
- Annotator benchmark v2 (Nov 4, user decisions): hundreds to thousands of CPU-hours available, but heavy methods only on panel A because the winning strategy must run on all ~39k genomes; fungi and everything else in scope; GPUs available (Helixer); GeneMark/BRAKER excluded (licence). Design and steps: `TODO.md` V1-V6. Truth-source scan done: 334 of 723 in-scope families have species-level split-capable RNA-seq (`annotation_workflow/outputs/benchmark_panel/scan/summary.txt`).
- Intron sensitivity = reference introns reproduced exactly (both ends) / all reference introns in found loci; intron precision = predicted introns that are in the reference / all predicted introns. Low sensitivity = unknown real introns (windows may span them: the serious failure); low precision = phantom introns (windows avoided needlessly: costs coverage).
- Benchmark yardstick (Nov 6): the truth has evidence tiers; `benchmark.truth_tier: strong` is the default, so numbers are no longer comparable with the first Theileria trial (`any`). Gene precision is defined only for tools that label models with the placed reference protein (miniprot, MetaEuk); Augustus gets genome-wide locus precision. Code is tested on synthetic data only.
- Benchmark v2 truth (Nov 6): intron truth = splice junctions of the JUDGE RNA-seq runs only; tools that may use RNA-seq (arm E2) get the TRAIN runs; the split is by study (else sample, else run). `benchmark_genomes.py` also uses RefSeq annotations (fungi, algae). RefSeq is matched by `GCF_` accession or an identical `GCA_` twin: the genome list contains both forms (the Nov 4 scan missed the `GCF_` ones; fixed).
- The v1 benchmark (`benchmark_genomes.py`, rules `bm_*`) now takes P10K genomes with a GFF + protein file (711 of 2,783, protists) AND RefSeq-annotated genomes (fungi, algae, more protists; 962 candidates on the real list); the v2 panels (`benchmark_panel.py`) are separate and will replace its genome list in V5.

## Run status (read from the latest logs on 2026-11-06; re-check before relying on it)
- `metapackage_workflow`: last run `2026-10-30T110030` (phase 1: TSA download, cleanup, manifest) finished 4/4 steps. Nothing since.
- `tree_workflow`: last run `2026-10-30T164914` (`output_subset_family5`) finished 1,856/1,856 steps on 2026-10-31 00:43.
- `annotation_workflow` (corrected 2026-11-10 from `annotation_workflow/.snakemake/log`): runs exist since 2026-11-06. 2026-11-09T125116 stopped after 20 min on `bm_reference` errors (the checkpoint-input gotcha, fixed); 2026-11-09T131444 finished 58/58 steps in 4 h 52 min (ends in `rt_report_all`: RNA-seq truth reports for the 9 test benchmark genomes, results in the 'First RNA-seq truth results' entry above). Not run: the benchmark itself scored against the truth, tool environments (V4), the annotator rules (V5), panel B (V6). No cluster jobs running 2026-11-10.
- `benchmarking_workflow`: last run 2026-10-07.
- No euk-singlem cluster jobs in `~/qsub_logs` after 2026-10-31 (only the tree/famsa/bmge/external BUSCO jobs of 2026-10-30).

## Gotchas

- The assistant's PBS job has a wall time (12 h) and `/tmp` scratch disappears when it ends; tool calls time out at ~2 min, so full-DAG dry runs of the metapackage (5-10+ min) go in the background (`setsid nohup`).
- `--config benchmark=...` would overwrite the `benchmark:` settings block of the annotation config: the flag is `run_benchmark`.
- OrthoDB ids look like BUSCO ids (`12345at2759`) but name other genes: builds from the two sets never share output paths (`outputs/orthodb_markers/`).

- `--config key=false` arrives as the string `"false"`; use the helper that parses booleans.
- Use `--rerun-triggers mtime` (or the orchestrator's flags) or code edits rerun hundreds of BUSCO jobs. `ancient()` guards `run_external_busco` inputs.
- `build_tree` ran out of memory at 7 GB on `family5`; raise to ~24 GB for the full run.
- The QC manifest `busco_quality_control_results.tsv` goes stale until BUSCO is rerun; `extract_transcripts` now intersects it with `genomes_to_process.paths`.
- Orchestrator skips a phase if its `outputs/orchestration/phase*.done` flag exists. Delete the flag to force a rerun.
- Dry run of the full phase 2 takes ~2 minutes (exceeds the sandbox tool limit; run it in the background).
- Two BUSCO versions are mixed in results (6.0.0: 5,286 genomes; 6.1.0: 3,645).
- `.pixi/envs/notebook` lacks Biopython, so metapackage tests need the `default` env.
- BUSCO transcriptome mode has no `Gene Start/End/Strand` columns (Sequence = `contig:start-end`, strand only in FASTA headers); `scripts/busco_table.py` normalises both modes.
- Running a BUSCO job from the tool shell with `nohup &` dies when the tool call times out; use `setsid nohup ... < /dev/null &`.
- The tree reads `metapackage_workflow/outputs/singlem/input` (only `complete`/`partial` taxonomy); unresolved genomes reach it through the external route instead (dry run: 263 extra `run_external_busco` jobs). Use `--rerun-triggers input mtime` for dry runs: with `mtime` alone new jobs do not cascade to their consumers.
- NCBI needs an explicit CA bundle (`/etc/pki/tls/certs/ca-bundle.crt`) in the sandbox. OrthoDB: `data.orthodb.org/<v>/download` answers 403, but `.../download/odb_data_dump/` works (also from the sandbox, ~7 MB/s).
- BUSCO `eukaryota_odb12` OG ids are OrthoDB v12; the annotation workflow uses v13 (user's choice), so BUSCO genes must be mapped to OGs by sequence (DIAMOND), not by id.
- The sandbox cannot see `/work/microbiome/users/n9985158/` (the user's conda envs).
- Sandbox `/tmp/pbs.*/opencode` is the writable scratch space; its job id changes per session.
- Old Sep-29 `merged_input` had copy numbers up to 23; stale outputs in `output*` are a common source of confusing results.

- Assembly sizes come from metadata (NCBI Datasets for GCA/GCF, JGI portal tables, P10K table), never from the FASTA (5.8 TB for NCBI): `genome_assembly_stats.tsv`. Checked against BUSCO "Total length" on 237 genomes: ratio 1.0 except one JGI algae (0.52, portal metadata of another assembly version). Datasets rejects long accession lists in the URL (431): use `--inputfile`. JGI `*_meta.csv` are not valid UTF-8 (read with `utf8-lossy`). Selmo1 has no JGI size.
- `nbconvert` runs a notebook with the notebook's directory as cwd, so run it with `NB_PARAMS` (absolute paths) as `scripts/run_notebook.py` does. Polars 2.0 has no `Expr.div`.

## Facts worth remembering

- Genome database (Nov 4, 39,251 genomes without the 377 TSA): ncbi 32,576, fungi (JGI) 3,667, p10k 2,758, algae (JGI) 250. Fungi 16,409 / Metazoa 14,930 / Viridiplantae 4,460 / other 3,452. 68 phyla, 249 classes, 921 orders, 3,323 families, 11,648 genera, 28,394 species; 92% of species have one genome. Median assembly 90 Mb (fungi 34, metazoa 754, plants 584). 69 assemblies are < 1 Mb (18 < 10 kb: single sequences filed as "Complete Genome", e.g. GCA_9862814xx Aspergillus) and cannot pass BUSCO.

- 129 marker genes (`*at2759`, BUSCO `eukaryota_odb12`). Existing legacy windows are wrong-coordinate for 105 genes (see `HISTORY.md` section 8).
- `family5` subset = 5 random genomes per family (2,209) + 50 external; trees: `all` 2,259 tips, `derep` 936.
- Label masking on `family5` all/single: phylum 99.4%, class 95.1%, order 88.6%, family 74.0%, genus 64.3% recovered.
- Fragmented clades: 77 of 132 extra order-level pieces are single tips; suspects are label errors and contamination (e.g. `Umbisa1`, `Umbsp_AD052_1`, `Umbelo1` flagged in every variant).
- Intron-survey snapshots: `metapackage_workflow/snapshots/intron_survey/{baseline_2026-10-26,subset_family5_2026-10-27}`.
- Session history is queryable: `~/.local/share/opencode/opencode.db` (read-only SQLite; tables `session`, `message`, `part`, `todo`). The saved `todo` table is unreliable; use `TODO.md`.
