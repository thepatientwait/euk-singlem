# TODO

Last updated: 2026-11-11. Mark items done (move to `HISTORY.md` with a line) rather than leaving them here.

## Runs only the user can start (batch queue)

1. **Metapackage phase 2.** (TSA download finished 2026-10-30, so the 377 transcriptomes are included.) ~29,426 `run_busco` jobs (+ QC), then regenerate `dereplicated_genome_representatives.txt` (now with the species guard)
   (August list has 3,089 genomes). Downloads are finished, so this is unblocked.
   `cd metapackage_workflow && pixi run snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua --use-conda -s subworkflows/generate_metapackage.smk`
2. **Rerun the full intron survey** after step 1 (`--forcerun intron_window`), create a snapshot and `compare` it with `baseline_2026-10-26`.
3. **Full tree run** after step 1: `cd tree_workflow && pixi run snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua --use-conda --keep-going`.
   `build_tree` memory now scales with the alignment size (`tree.fasttree_mem_per_aln_mb`, Nov 9: ~160 GB for 30k tips, ~210 GB for 39k) and runtime is 48 h (queue cap, FastTree cannot checkpoint); check the real alignment size in the dry run. No cap on NCBI genomes: the novelty estimation needs every known species, so shrink the tree by dereplicating WITHIN species (the galah ANI-97 clustering does not guarantee one representative per species; see MEMORY).
4. Check the new tree machinery on full data: peer copy selection (switch rate, `copy_selection` notebook), MIXED naming (`mixed_nodes.tsv`), label masking.

The ordered list of commands to run is in `RUNBOOK.md`.

## Tree per external set (branch `tree-multiset`, Nov 19; RUNBOOK 4)
- [ ] User: merge `tree-multiset` into `annotation`, run `scripts/move_to_external_sets.sh` once, dry-run bc-euks (RUNBOOK 4).
- [ ] User: rumen-euks BUSCO part, then both trees after the reference refresh (derep + metapackage aggregation).
- [ ] Decide: EukCC lineage of rumen bins as reference labels? (now metadata only, bins are targets).
- [x] `all` tree retired (2026-11-19, user: pointless; `tree.derep_modes: ["derep"]`). Bc-euks dry run: 795 jobs instead of 1,585.
- [x] rumen-euks galah ranked by BUSCO marker occupancy, BUSCO before galah (2026-11-20). Metapackage already does this (BUSCO completeness in the checkm2-style report); only raw occupancy vs completeness - 5 x contamination (contamination is 0) is the same thing.
- [ ] Idea, needs a benchmark first: combine marker sets across a cluster to raise per-species occupancy (risk: chimeric/contaminated species-level sets, paralog mixing, strain differences).
- [ ] EukCC lineage is not a reference label (user, 2026-11-19: not trusted); compare it with the tree calls in the analysis instead.
- [ ] Session 3: the annotation workflow still reads bc-euks files through the compat symlinks in `tree_workflow/output/external/metadata/`.

## BUSCO predictor (decided to change, Nov 9)

P1. **[BUILT 2026-11-10, waiting for the user's pilot: RUNBOOK 3h; plan `annotation_workflow/PLAN_busco_predictor.md`, stage 0 results in its section 8]** **Choose the gene predictor BUSCO uses** (the default miniprot is not good enough; see MEMORY). A direct BUSCO miniprot / MetaEuk / Augustus head-to-head, one genome per family + the Bin Chicken genomes (NOT the annotator benchmark, which stays a separate track for the metapackage and the collaboration). Decide BEFORE phase 2 (item 1 above): everything is rerun with the new predictor, so phase 2 waits for this; the 9,830 existing results are miniprot.
  - [x] P1a. Stage 0 (code, 58 tests, DAG dry run, trial on a 9 Mb genome). Done.
  - [x] P1b. (done 2026-11-10; the failed Augustus run, a Cnidaria genome, is outside the new scope) **User**: `pixi install --all`, then the pilot (RUNBOOK 3h: 18 genomes x 3 arms); paste back the report, the cost table and the `resource_history` summary.
  - [x] P1c. (2026-11-11, user answers) scope = micro-eukaryotes, protists, fungi (no animals / land plants; green algae stay), fragmented-only families IN, 263 unresolved P10K genomes IN, thresholds as in the plan, no fixed budget, no arm limits needed (full panel ~1.5k CPU-h). Panel 719 families + 903 Bin Chicken genomes.
  - [ ] P1d. **User now**: full panel (RUNBOOK 3h stage 2: `serpent outputs/annotation/busco_compare/summary.tsv --config run_busco_compare=true busco_retries=1 --keep-going --rerun-triggers mtime`), paste back the `report`; then the ceiling proteomes (network) and the notebook. **Agent**: execute the notebook, write the verdict into MEMORY/HISTORY, update `PROJECTS.md` (stage 3). Old text: full panel (RUNBOOK 3h stage 2), then the ceiling proteomes (network). Agent (stage 3): execute the notebook, write the verdict into MEMORY/HISTORY, update `PROJECTS.md`.
  - Note for P2: BUSCO's Augustus output (and `-m proteins`) has per-hit protein headers without the BUSCO id and no `models.gff`; `busco_run.BuscoRun` / `condense_run` read the id from the header, so they need the same id-tagging as `busco_compare_run.tag_headers` before Augustus can be used in the pipeline.
  - Parked (outside P1, noticed while building it): BUSCO's miniprot "Complete" calls include sequences with internal stop codons (16 of 72 on the 9 Mb trial genome; `*` is stripped in `aggregate_busco_sequences`): check how many such calls the tree uses.
P2. Implement the choice in `run_busco.py` (BUSCO `--metaeuk` / `--augustus` is a flag change; another annotator needs an adapter to the `run_*/` layout) and check `busco_table.py`, `condense_run`, `extract_marker_cds.py` and `intron_utils` on the new output.
P3. Rerun BUSCO for all genomes with the chosen predictor (user: everything is rerun), then phase 2 as usual; remove the obsolete miniprot results.

## Disk space (do before phase 2 finishes)

A. Condense the BUSCO results that already exist (about 9k metapackage genomes + 263 external): `cd metapackage_workflow && pixi run python scripts/condense_busco_runs.py outputs/busco` (report only), then add `--apply --threads 8` (or `mqsub`); same for `../tree_workflow/output/external/busco`. A BUSCO result is ~340 MB (a 167 MB miniprot index, 120 MB logs, 48 MB `tmp`) and becomes ~0.2 MB. New runs condense themselves (`busco.condense: true`).

## Annotator benchmark: make the yardstick defensible (do before trusting its numbers)

The first benchmark design called the published annotation "ground truth". It is not (Nov 4): it is a consensus of other tools, and it
had closer evidence than the tools under test. Steps, in order:

B1. [x] **Stricter truth** (code + tests done Nov 6, NOT yet run on real genomes). `reference_truth.py` grades every single-gene OG as `strong` (the best
    reference protein covers >= 0.8 of itself and >= 0.7 of the published protein, bitscore >= 100, and is a reciprocal best hit: the published
    protein's best reference gene is in the OG and no gene outside it scores within 0.9) or `weak`, with `weak_reason`; `multi` is still excluded.
    `benchmark.truth_tier: strong` (default) scores only the strong OGs; `any` restores the old yardstick; thresholds in `benchmark.truth_*`.
    TODO: run on the Theileria trial genome and see how many of the 33 OGs stay strong, and which OGs drop and why (`weak_reason`); tune the thresholds on that.
B2. [x] **Gene-level precision** (code + tests done Nov 6, not yet run on real genomes). `compare_models.py` classifies every predicted gene of a
    homology-based tool (labelled with the reference protein it placed: miniprot `Target`, MetaEuk `Target_ID`) as `correct` (at the OG's truth gene),
    `wrong_gene`, `no_reference_gene` or `unjudged` (OG not in the truth) and reports `gene_precision`, `locus_precision`, `pred_no_reference_gene`;
    `per_model.tsv` has every model. Augustus (no labels) gets genome-wide `locus_precision` only. Notebook section 2b + a finding.
    Open: a model that sits at no published gene may be a real gene the annotation lacks, so read `pred_no_reference_gene` with B4 (RNA-seq).
B3. **Diagnose the 17-of-33 miniprot misses** (zero overlap) beyond the one OG checked: default sensitivity, six distant references per OG
    (own genus removed), the Complete/Fragmented thresholds. `-k 5 -M 0` found 20 instead of 12.
B4. [x] **Independent intron truth from RNA-seq** (code + tests + rules done Nov 6, NOT run: needs `pixi install --all` for the new env `rnaseq` = hisat2, and the queue).
    `scripts/rnaseq_truth.py` (plan / sam / star-sj / merge / truth / urls) and `rules/rnaseq_truth.smk`; `compare_models.py --junctions truth.tsv` scores predicted
    introns against RNA-seq junctions (`rna_intron_precision`, `rna_junction_sensitivity`, and the same for the published models `ref_rna_*`, over expressed loci).
    See V3.
B5. **Record provenance per benchmark genome** (BioProject -> linked PubMed, "Annotation Method" in the GenBank record when present) in
    `benchmark/genomes.tsv`, and report results by annotation method. Prefer RefSeq (NCBI Gnomon, transcript evidence) and curated genomes.
B6. [x] **Cover fungi** (code + tests done Nov 6, not yet run through the queue). `benchmark_genomes.py select --refseq ...` reads NCBI RefSeq assembly summaries
    (fungi, protozoa, plant = the green algae; rule `bm_refseq_summary`, config `benchmark.refseq_groups`) and takes every genome of the list that is a
    latest, annotated RefSeq assembly (listed by its `GCF_` accession, or as the `GCA_` twin with `paired_asm_comp` = identical); the GFF and protein files are on
    the NCBI FTP. On the real list: 962 candidate genomes instead of 615 (RefSeq 437 + P10K 525): ascomycota 192, basidiomycota 46, fungi 6, chlorophyta 3, more
    alveolata / euglenozoa / amoebozoa; provenance columns `source`, `annotation_provider`, `annotation_name`, `bioproject`, `pubmed_id`. JGI MycoCosm catalogues
    (login needed) are not used. Caveat: RefSeq annotations are pipeline output (Gnomon, or a propagated submitter annotation), not curated: the provider column tells which.
B7. **Score by the real goal:** does the SingleM window chosen from a tool's introns overlap a real (RNA-supported) intron? Report that next to
    intron sensitivity (reference introns reproduced exactly / all reference introns) and precision (predicted introns that are real / all predicted).
B8. Optional: a looser intron match (ends within a few bases) alongside the strict one.
B9. Until B3-B5 are done (B1, B2 are coded), read benchmark numbers as "agreement with the published annotation", and do not choose the placement tool from the
    Theileria trial alone.

### Annotator benchmark v2: design agreed Nov 4 (supersedes the single-genome Theileria trial)

Goal: the annotation strategy that recovers the most high-quality marker genes per genome with good introns, affordable for all 39k genomes.
Two panels: **A** truth-rich (~40-80 genomes, one random per family, stratified by phylum; heavy methods allowed here only) and **B** tree-wide
(~200-300 random family reps, no truth: reference-free metrics, used to test generalisation and the BUSCO correlation).
Evidence arms: E0 genome only, E1 + OrthoDB proteins (own genus removed), E2 + RNA-seq (ceiling, panel A only). Truth = RNA-seq splice
junctions from runs that no tool saw (train/validation split of the runs); combinations are scored leave-one-out.
Tools decided: no GeneMark (licence), so no BRAKER2/3. Candidates: miniprot (2 settings), MetaEuk, Augustus, Helixer (GPU queues exist; lineages
fungi/land_plant/vertebrate/invertebrate, no protist model), GlimmerHMM, SNAP, CodingQuarry (fungi), GeMoMa (needs annotated relatives), Spaln/Exonerate;
combiners union / k-of-n / EVidenceModeler / TSEBRA-style; Funannotate on panel A only as the reference pipeline. Metrics: marker recall AND precision,
intron sensitivity/precision vs RNA-seq junctions, SingleM-window-level score, cost (CPU-h, memory, GPU).
Budget: hundreds to thousands of CPU-hours; the cpu_batch queue is busy (~19k queued jobs on Nov 4), so expect queue waits.

- [x] V1. (corrected Nov 6: the scan only matched the GenBank twin of RefSeq assemblies, so the 341 genomes listed by their `GCF_` accession counted as having no RefSeq annotation; now 106 families with RefSeq, 476 with any truth; the numbers below are the old ones) Feasibility scan of truth sources (`scripts/scan_truth_sources.py`, results `annotation_workflow/outputs/benchmark_panel/scan/`): 723 families
  in scope; 334 have a genome whose species has >= 2 public short-read RNA runs (>= 0.5 Gbp each, >= 1 Gbp total), 61 long-read RNA, 20 RefSeq-annotated,
  396 any curated annotation, 472 any truth. See `HISTORY.md` section 17.
- [x] V2. Panel selection (Nov 6): `scripts/benchmark_panel.py select` (rule `benchmark_panel`, config `benchmark_panel:`, tests `tests/test_benchmark_panel.py`).
  Panel A (60 families, independent RNA-seq truth required: 2 refseq+rna, 46 curated+rna, 12 rna; median genome 38 Mb, max 193 Mb) and panel B (250 random
  families, no truth) from `outputs/benchmark_panel/scan/`; quotas per phylum (one each, the rest in proportion); output `outputs/benchmark_panel/panel.tsv`
  + `panel_summary.txt`. B5 provenance: `benchmark_panel.py provenance` adds BioProject, annotation name / provider / pipeline (RefSeq twin for RefSeq truth),
  sequencing tech and assembly method from NCBI Datasets (found for 19 of 60 panel A genomes; JGI genomes carry the PubMed id from the scan;
  `outputs/benchmark_panel/panel_provenance.tsv`). Open: the panel is chosen from the scan only (no BUSCO yet: re-check completeness after phase 2),
  and the benchmark rules (`bm_*`) still use the P10K-only genome list until V5 switches them to `panel.tsv`.
- [x] V3. Truth builder (code + 24 tests + rules done Nov 6; the alignment has NOT been run: hisat2 is not installed in the sandbox). `rnaseq_truth.py plan`
  queries ENA by species and splits the short-read runs into train / judge sets by study, else sample, else run (seeded, balanced by bases, capped by `rnaseq_truth.max_*`);
  tested live on *Theileria orientalis* (41 runs listed, 32 usable: train PRJNA1227583 2 runs / 13.9 Gbp, judge 3 runs from 2 other studies / 19.1 Gbp; DRR118936 is not
  under tax id 5874 so it was not in the list). Rules (run by name): `serpent outputs/benchmark_panel/truth/<genome_acc>/judge_truth.tsv` = plan (checkpoint), HISAT2 index,
  one alignment per judge run (FASTQ downloaded to a temp folder, reduced to junctions, deleted), merge, truth with motif / canonical flag; `train_truth.tsv` for the E2 arm.
  Dry-run of the DAG for panel genome GCA_977012365.1 is correct (index, 2 alignments, merge, truth). FIRST TEST (USER): `pixi install --all`, then the target above for a small
  intron-rich panel A genome, e.g. `GCF_001720195.1` (Cryptococcus depauperatus, 16 Mb), and check `judge_truth.tsv` (junction count, `canonical` share ~ >90 %).
  Caveats: the species' RNA-seq is not necessarily from the assembly's strain; HISAT2 junctions in low-coverage regions are noisy (`min_reads`, `min_runs`, `canonical_only`).
  Still to do under V3: the strict marker truth is B1 (done); the Theileria trial genome is not a panel genome (P10K), so test it by adding it to the panel or with the commands by hand.
- [x] V3b. RNA-seq assessment expanded (Nov 9; code + tests, NOT run on real data): the rt_* rules now build the truth for the annotator benchmark genomes (`rnaseq_truth.genomes: benchmark`, or `panel`); genome-wide
  metrics for every tool and for the published annotation (`gw_*`, `ref_gw_*`: intron precision, junction recall, recall inside predicted genes, by junction depth); truth quality report (`rt_report`, `truth_reports.tsv`:
  reproducibility of train vs judge runs, canonical share, agreement with the published annotation); notebook section 2c with a finding; switch `--config benchmark_rnaseq_truth=true`. Commands: RUNBOOK 3g.
  Genomes with no train or no judge set (live ENA plan of the 9 test genomes: Heterostelium album, Synchytrium microbalum) are skipped by `rt_report_all` and `bm_compare` (`rt_has_truth`).
  RESULT (Nov 9, 7 genomes): see MEMORY. Checks added: `truth_ok` / `truth_issue` in the report (intron-poor or trans-splicing genomes, introns shorter than 20 bp, contig-name mismatch, RNA confirms < 20 % of the published introns); `bm_reference` contig check; the notebook leaves flagged genomes out of the RNA comparison.
  OPEN -> see "Annotator benchmark for the DB annotation" below: (a) DONE on branch `annotation-bench` (`fix-contigs`, assembly report), (b)+(c) DONE as exclusions (`benchmark.rna_exclude`, `panel_a_exclude_phyla`), (d) first scored run = RUNBOOK 3i step 1.
- [ ] V4. Tool environments (helixer, glimmerhmm, snap, spaln/exonerate, gemoma, codingquarry, evidencemodeler, tsebra, hisat2/star, regtools): the
  bioconda packages exist except Helixer (container / pip + GPU) and GeneMark (excluded). Check Helixer on a GPU node first.
- [ ] V5. One rule per annotator (GFF3 out + timing), combiners, extend `compare_models.py` (precision, junction truth, window-level score), notebook.
- [ ] V6. Panel B run + BUSCO-completeness correlation notebook; calibrate BUSCO vs recovered markers, feed `target_per_genome` (10b).

## Annotator benchmark for the DB annotation (deadline ~2026-11-25; plan `annotation_workflow/PLAN_db_annotation_by_dec2.md`; RUNBOOK 3i)

Goal: the tool for tier A (fungi + P10K + algae, 6.7k genomes, 0.39 Tbp) and `max_genome_mb` for tier B, from accuracy AND cost. Code on branch `annotation-bench` (worktree `~/phd/euk-singlem-bench`; merge into `annotation` when no live job is queued).
- [x] E1. Cost per Mb (CPU-s, peak GB; fit; projection to tiers A / B; `max_genome_mb` from a budget, wall and memory limit): `benchmark_cost.py`, notebook section 5 + 8. Budget in `benchmark.decision.budget_cpu_hours` (20,000 is an ASSUMPTION: the user sets it).
- [x] E2. BUSCO `-m proteins` on each tool's predicted proteome + the published proteome (`bm_proteome`, `bm_busco`; notebook section 6). Checked on real Augustus / MetaEuk / miniprot output (translation identical to the tools' own proteins).
- [x] E3. Name mapping RefSeq <-> GenBank (`benchmark_genomes.py fix-contigs`, rule `bm_reference`), exclusions in the config (`rna_exclude`: Trypanosoma, Blepharisma; panel genomes of Euglenozoa / Ciliophora never selected), the notebook's genome table (section 0b), and the notebook now reads `truth_reports.tsv` from where `rt_report_all` writes it (it read the wrong folder before, so no genome was ever flagged).
- [x] E4. Panel A mode (28 genomes, `--config benchmark_panel_a=true`) incl. genomes with no published annotation (13 of 28: RNA-seq + BUSCO only; only 20 of the 60 panel A genomes have a P10K / RefSeq GFF + protein file).
- [ ] E5. **User**: RUNBOOK 3i step 1 (first scored run, 9 test genomes), step 2 (full marker references: needed for the panel A run), step 3-5 (merge, genome list, panel A run). **Agent**: read the results, execute the notebook, write the memo into MEMORY / HISTORY.
- [ ] E6. Decide what "genome-wide" means for miniprot / MetaEuk: they are given marker references (hundreds to thousands of proteins), so they annotate the marker genes. A genome-wide homology annotation needs a broad protein set (not defined; OrthoDB at clade level would be 10^5-10^6 proteins); `bm_scaling` measures the cost per 1,000 references so the notebook can extrapolate. If the memo prefers a homology tool for tier A, the protein set is the next decision.
- [ ] E7. Helixer (GPU; fungi / land_plant / vertebrate / invertebrate models, none for protists): not run (optional in the plan, dropped first). Needs a container / pip env and a GPU node; one genome would do.
- [ ] E8. Check that the first scored run and the panel A run agree on the 9 test genomes' tool ranking; if the marker-reference size changes the order (test subset vs full refsets), say so in the memo.
- Parked (OUT of scope this round, run only after 2026-12-02): GlimmerHMM, SNAP, CodingQuarry, GeMoMa, Spaln, EvidenceModeler / TSEBRA combiners, Funannotate, panel B, marker discovery D3-D6, provenance B5, window-level score B7, looser intron match B8.

## Marker discovery from predicted genes (decided Nov 6)

- [x] D1. Discovery set with up to 3 genera per family (`benchmark_panel.py discovery`, rule `discovery_panel`): 643 families / 1,083 genomes (49 Gbp); tests.
- [x] D2. Pipeline `rules/discover.smk` + `scripts/discover_markers.py` (Augustus -> proteins -> DIAMOND vs OrthoDB OGs -> OG copy numbers -> candidates with within-family conservation); `markers.candidate_source: discovery` swaps it in for `og_candidates` (12 tests, DAG dry-run of 1,083 genomes OK). NOT run on real data.
- [~] D3. First run done on 12 genomes (Nov 9, see HISTORY section 22); LARGER RUN (USER): `serpent outputs/annotation/test_subset/discovery/candidates.tsv --config test_subset=true` (200 families). Original D3 text: `serpent outputs/annotation/test_subset/discovery/candidates.tsv --config test_subset=true`; check the Augustus and DIAMOND wall times and memory (rule estimates are guesses: `discovery.augustus_*`, `diamond_*`), the share of proteins with an OG, and the conservation numbers. Needs the OrthoDB DIAMOND index (annotation test-subset index exists).
- [ ] D4. Replace Augustus by the benchmark's winner once the annotator benchmark (V4-V5) has run (the later steps only need `proteins.faa.gz`).
- [ ] D5. Proteins without an OrthoDB hit are ignored; if the share is large, cluster them (MMseqs2) across the discovery genomes to find families OrthoDB lacks.
- [ ] D6. Compare the two candidate sets on the same genomes (OrthoDB-table candidates vs discovery candidates): overlap, and coverage after placement (greedy curves).

## Workflow split (branch `refactor-annotation`; ARCHITECTURE "Workflow split")
- [ ] W1. **User**: say when to merge (after derep / metapackage / tree for the conference); then run `annotation_workflow/scripts/move_genome_data.sh` (dry, then `--apply`) with nothing queued.
- [x] W2. Rebased onto `annotation` (2026-11-20) after the Errno 7 fix and `tree-multiset`; `marker_cds_list` ported to `annotation_workflow/subworkflows/genomes.smk`.
- [x] W3. Tree external BUSCO / QC / checkm2 / galah / taxonomy / aggregation -> `annotation_workflow/rules/external_sets.smk` (shared by stage 1b and the tree), data to `annotation_workflow/outputs/external_sets/` with the W1 move (2026-11-20).
- [x] W4. rumen-euks: no bin passed the BUSCO QC (> 20 Complete markers; the bins have <= 9 of 129, EukCC 10-19% complete for 1,648 of 1,930). User (2026-11-20): per-set `min_complete_markers: 5` (71 bins pass, i.e. >= 6 markers) and per-set `min_genes_per_genome: 5` (whole rumen tree). Also on branch `rumen-threshold` (off `annotation`) for a run before the merge: `serpent output/rumen-euks/published_to.txt --rerun-triggers mtime -R external_busco_candidates_quality_control --keep-going` (28 jobs).
- [ ] W5. Benchmark tree accuracy at rumen-like marker counts (user, 2026-11-20): the bc-euks occupancy-degradation experiment (`taxonomy_analysis/bc-euks/scripts/occupancy_degradation.py`, METHODS section 4) degrades whole reference taxa to occupancies drawn from the Bin Chicken tips (median 0.36; floor `MIN_GENES_KEPT = 3`). For rumen, draw the targets from the rumen bins that pass QC (6-9 genes, occupancy ~0.05) instead, e.g. a `--targets` file; it runs on the existing reference alignment, so it does not need the rumen tree and can show first whether 5 genes is usable at all.
- [ ] W6. Consider the expanded own marker set (annotation-main stage 2, OrthoDB candidates -> greedy per-clade selection, `outputs/annotation/export/`) instead of BUSCO for the tree (user, 2026-11-20): at 10-19% completeness more markers give more genes per bin in absolute numbers. Needs the full stage 2 run and the tree to read the exported marker set (marker_source switch).

## Next to build

5. **TSA transcriptomes** (branch `transcripts`; code done, runs pending).
   - Run phase 1 (`download_data.smk`, no `--config` change needed; TSA is `tsa.enabled: true`): downloads 377 projects (~7 GB), regenerates the unified manifest, taxonomy and genome manifest. Then phase 2 runs BUSCO transcriptome mode on them.
   - Check after the first TSA BUSCO runs: completeness distribution, contamination/isoform redundancy (QC does not filter yet), and how many TSA taxa get `partial` or `unresolved` taxonomy.
   - TSA tips are flagged (`source_group`) and broken out in `tree_accuracy`/`tree_diagnostics` (done). Check the thresholds `TSA_EXCESS` and `TSA_GENES` against the first real run.
   - Intron status for TSA taxa is unknown by design (excluded from `intron_window`).
6. **Derep with galah on marker CDS** (done, branch `transcripts`; full run pending). Rerun the validation on the full set after phase 2 (compare with `genome_clusters.tsv`, tune `ani` 97 and `min_aligned_fraction` 15). `enabled: false` still means the metapackage is not built from representatives; the tree's `derep` mode uses them.
7. **Annotation workflow** (branch `annotation`; implemented, see `RUNBOOK.md` steps 2-3c): run the test subset, then the full run; read the QC notebook and `check_run.py`; run the annotator benchmark (after B1-B5 above) and decide the placement tool (first trial on one protist genome, agreement with a consensus annotation: default miniprot misses many markers, `-k 5 -M 0` finds 1.7x more, Augustus overlaps most but has low intron precision; not conclusive); choose `target_per_genome` / `export_markers` from the curves; then `marker_source: orthodb` for the metapackage (HMMs come from MAFFT + hmmbuild of the references: check the windows/intron survey on them) and point the tree at the OrthoDB markers (not wired: the tree reads `outputs/singlem/input`).
8. (Decided: no speed-up of the intron survey. A genome lookup costs ~31 ms, the 129 gene jobs run in parallel; raise `threads` of `intron_window` if the first full run is slow.)
9. Test whether the window-coordinate bug (`HISTORY.md` section 8) affected recovery of existing packages. **Blocked on the benchmarking workflow** (needs `final.smpkg`); finish that first.

21. **Genome database notebook** (done Nov 4; extend once phase 2 finishes): add BUSCO completeness/duplication per clade (QC manifest, `checkm2_quality_report.tsv`), genomes passing QC per clade, derep clusters, genomes per marker gene. Decide what to do with the 69 assemblies < 1 Mb (filter before BUSCO: ~29 jobs saved; they are listed in `genome_database_tables/smallest_assemblies.tsv`). The notebook's phylum -> major-group table is hand made (the taxonomy file has no kingdom column): check it if phyla change.

## Decisions pending

10. Cap on NCBI genomes in the `all` tree.
10b. **Markers per genome** (also: compare the greedy curve's N with recovery) (annotation workflow): aim for a fixed number of marker genes per genome. Tune it with the benchmarking workflow once it works: run a small genome subset with different thresholds (prefixes of the greedy marker order) and measure recovery from synthetic genomes. Blocked on the benchmarking workflow.
11. Whether peer copy selection beats `single` on full data (otherwise drop duplicated copies).
12. Polyphyletic clade splitting: shelved; revisit only after labels/contamination are fixed.

## Housekeeping

D-list reminder (ask the user to pick from items 8, 9, 13-19 once the A/B/C work below is finished).

0. `transcripts` is already merged into `feature/v2-ncbi-hybrid` (c34a327). Merge `annotation` (16 commits ahead) when the annotation workflow is run and checked. Phase 2 can run from `feature/v2-ncbi-hybrid` or `annotation`.

13. Tree outputs: just rerun the tree workflow after phase 2 (the taxonomy schema already matches; the rebuilt mapping is simply older than the metapackage's).
15. Delete the 108 stale BUSCO result directories listed in `tree_workflow/output/external/metadata/stale_busco_dirs.txt` (after the external-sets move: `output/bc-euks/metadata/`) (unversioned accessions from April-September, not in the external genome list): `xargs -a that_file rm -rf`. (The 640 vs 748 directories are explained; the 656 vs 655 job count could not be reproduced and is dropped.)
17. `benchmarking_workflow`: `plan.md` is committed (local, not pushed); the workflow still needs `final.smpkg` and has other uncommitted edits (`config.yaml`, `generate_community.py`, `generate_metadata.py`, `snakefile`) that are the user's.
19. `metapackage_workflow/sandbox.ipynb` and `tree_workflow/sandbox.ipynb`: kept on purpose (the user still uses them).
20. `outputs/orchestration/phase1_download.done` was refreshed on Oct 28; delete it whenever phase 1 must rerun.

- [ ] F1. Run the per-phylum benchmark with RNA-seq truth (RUNBOOK 3i step 5b); then look at the figures (`figures/benchmark/`), check the high / low N50 triangles in panels b and e, and read S2 / S5 for what the new genomes show.
- [ ] F2. Augustus on *Bathycoccus prasinos* (57 models, 0% BUSCO): species model that does not fit, or a failed run? S5 shows it as a failure case with the cause open.
- [ ] F3. Naegleria and Heterostelium: rerun the reference and comparison jobs with `fix-contigs` (outputs date from 2026-11-12); use `benchmark.figures_extra_runs` to show before and after in S5.
