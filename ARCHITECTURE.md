# ARCHITECTURE: where things are

Use this to find code without searching. Commands and config details are in `README.md`; state in `MEMORY.md`;
open work in `TODO.md`. Paths are relative to the repo root. Tests are `unittest`-style: run
`<workflow>/.pixi/envs/default/bin/python -m unittest discover -s tests -q` (metapackage default env has Biopython/polars). Tree tests need two envs: `default` (alignment, diagnostics, accuracy; no dendropy) and `taxonomy` (assign_taxonomy, label masking, monotone RED; no Biopython); each errors only on the other's modules.

## Data flow

```
JGI / NCBI / P10K  --download_data.smk-->  outputs/genomes/{fungi,algae,ncbi,p10k}/*.fasta.gz
        + taxonomy_mapping.tsv (tax_status)      + genomes_to_process.paths (manifest)
   --generate_metapackage.smk-->  BUSCO per genome -> QC -> (derep) -> per-gene FASTAs (aggregate_busco_sequences)
        -> graftm_create -> intron_window (per gene) -> singlem_create -> off-target screen -> draft metapackage
        -> extract_transcripts (exon blocks) -> nucleotide DB -> final metapackage
   per-gene FASTAs  --tree_workflow-->  alignment -> FastTree -> reroot -> PhyloRank RED -> monotone RED
        -> assign_taxonomy (RED-based names) -> tree_metadata -> notebooks -> publish_trees (~/trees/<date>/)
   genomes  --annotation_workflow (planned)-->  OrthoDB / own OGs to test an own marker set
```

## metapackage_workflow/

| Path | What |
|---|---|
| `snakefile` | Orchestrator: runs phase 1 then phase 2 as nested snakemake calls; done-flags in `outputs/orchestration/*.done` (delete a flag to force a phase) |
| `subworkflows/download_data.smk` | Phase 1. Rules: `download_jgi_metadata`, `jgi_request_restore`, `download_jgi_genome`, `download_p10k_metadata`, `discover_ncbi_genomes`, `build_unified_manifest`, `download_ncbi_genome`, `fetch_ncbi_taxonomy`, `cleanup_failed_genomes`, `write_genome_manifest`, plus `discover_tsa` (checkpoint) and `download_tsa` (NCBI TSA transcriptomes). `onsuccess/onerror` print the download summary |
| `subworkflows/generate_metapackage.smk` | Phase 2 (~25 rules): `run_busco`, `busco_results_quality_control`, `extract_marker_cds`, `dereplicate_genomes` (galah on marker CDS), `aggregate_busco_sequences`, `graftm_create`, `intron_window`, `window_intron_summary`, `intron_survey_notebook`, `singlem_create`, off-target rules, `create_draft_metapackage`, `extract_transcripts`, `eukaryotic_transcripts`, `aggregate_transcript_taxonomy`, `make_nucleotide_sdb`, `create_final_metapackage` |
| `config/config.yaml` | Behaviour (multicopy: `busco.quality_control.multi_copy_selection`/`multi_copy_min_gain`, `singlem.introns.*`, BUSCO, derep, download limits). `paths.yaml` = every output path. `secrets.yaml` = JGI token (gitignored). `dryrun.yaml` |
| `helpers.py` | Config/paths loading, DAG filters (skip PURGED, present genomes), `get_genomes_with_transcripts_factory`, bool parsing of `--config` overrides |
| `scripts/` | One script per rule. Key ones below. `marker_source: orthodb` (config or `--config`) builds from the annotation workflow's markers into `outputs/orthodb_markers/` |
| `notebooks/` | `build_intron_survey.py` generates `intron_survey.ipynb`; `build_genome_database.py` generates `genome_database.ipynb` (genomes and assembly size per clade, sources, taxonomy completeness, sampling depth, contiguity; rules `genome_assembly_stats` + `genome_database_notebook`, tables/figures in `notebooks/rendered/genome_database_tables/`); executed copies in `notebooks/rendered/` (gitignored) |
| `snapshots/intron_survey/` | Frozen survey results (gitignored); `scripts/snapshot_intron_survey.py create/compare/render` |
| `tests/` | downloads, taxonomy, multicopy, peer copy selection, introns, transcripts, snapshot, tsa (discovery, download filter, transcriptome BUSCO tables, marker CDS, quality penalty), genome assembly stats |
| `OUTPUT_LAYOUT.md` | Output directory map (partly pre-`{introns}`) |
| `sandbox.ipynb` | Scratch; its TSA discovery cells were ported to `scripts/discover_tsa.py`. `nuccore_tsa_metadata.tsv` = old output |

Key scripts: `fetch_ncbi_taxonomy.py` (single taxonomy path, `tax_status`), `build_unified_manifest.py`,
`download_genome.py` / `download_jgi_genome.py` / `jgi_request_restore.py` / `jgi_common.py`,
`download_summary.py` (classifies undownloaded genomes), `run_busco.py`, `aggregate_busco_sequences.py`
(strips `*`, top-scoring or peer copy, `<gene>_status.tsv` sidecar), `peer_copy_selection.py`,
`intron_utils.py` + `intron_window.py` + `window_intron_summary.py` (intron-aware windows),
`extract_busco_transcripts.py` (exon blocks), `subset_busco_manifest.py` (subset mode), `run_notebook.py`,
`discover_tsa.py` + `download_tsa.py` (TSA transcriptomes), `busco_table.py` (genome- and transcriptome-mode full tables with one column set), `extract_marker_cds.py` (spliced marker CDS per genome), `dereplicate_genomes.py` (galah/skani on marker CDS), `build_checkm2_quality_report.py` (BUSCO completeness, TSA penalty), `log_config.py` (per-rule logging), `genome_assembly_stats.py` (assembly length/N50/GC of every genome from NCBI Datasets + JGI/P10K tables, no FASTA read).

Output layout (under `outputs/`, gitignored): `genomes/<group>/` (groups fungi, algae, p10k, ncbi, tsa), `derep/marker_cds/<group>/`, `metadata/source/tsa/tsa_projects.tsv`, `metadata/{source,manifests,taxonomy,qc,reports}/`,
`busco/<group>/<acc>/`, `singlem/{input,genome_input,packages,metapackages,introns,off_target}/`,
`transcripts/<introns>/{extracted,...}`, `subset_<name>/` (subset runs), `orchestration/`.
The `{introns}` wildcard (`corrected` | `naive`) is in package, metapackage and transcript paths.

## tree_workflow/

| Path | What |
|---|---|
| `snakefile` | All rules, one tree per external set (`{set}` wildcard): external genomes BUSCO (per `{group}`), candidate QC + `galah_genome_info` + `galah_dereplicate` (sets without a cluster table, after BUSCO of every bin), `aggregate_*`, `merge_gene_fastas`, `famsa`, `bmge`, `generate_alignment`, `build_tree`, `reroot_tree`, `phylorank_decorate`, `phylorank_red`, `prepare_taxonomy`, `assign_taxonomy`, `generate_metadata`, `label_masking`, notebook rules, `publish_trees` |
| `config.yaml`, `paths.yaml` | `external_sets` (bc-euks, rumen-euks); tree settings (`tree.derep_modes`, `copy_modes`, `fasttree_args`, `outgroup`, `subset`); paths incl. notebook dir |
| `scripts/assign_taxonomy_v5.py` | RED-based naming; pure tree logic separate from I/O. MIXED-node majority naming, name-change assertion |
| `scripts/monotone_red_tree.py` | Makes RED non-decreasing root to tip, checks cutoff clearance; raw trees kept as `*.phylorank_raw.tree` |
| `scripts/label_masking.py` | Hide 15% of reference labels, re-assign, report recovery |
| `scripts/copy_selection_lib.py`, `tree_accuracy_lib.py`, `tree_diagnostics_lib.py`, `tree_fragmentation.py` | Notebook computations |
| `scripts/notebook_narrative.py`, `run_notebook.py` | Generated key findings/verdicts; nbconvert runner (moves tagged `findings-top` cells up) |
| `scripts/source_groups.py` | genome -> download source (from the BUSCO QC manifests); `source_group` column, by-source notebook tables |
| `scripts/publish_trees.py` | Copies finals to `~/trees/<date>/` with MANIFEST/RUN_INFO |
| `notebooks/` | `tree_diagnostics`, `tree_accuracy`, `copy_selection` templates; `rendered/` executed copies |
| `output/<set>/{derep}/{copies}/`, `output_subset_<name>/<set>/` | Results; four trees per set = `{all,derep}` x `{single,multi}`; `output/<set>/metadata/` set QC; `output/taxonomy/` shared reference taxonomy; `output/external/busco/<group>/` BUSCO results |
| `scripts/move_to_external_sets.sh` | One-off move of the single-set outputs to the per-set layout (keeps time stamps) |
| `helpers.py` | includes `unresolved_genome_paths` (unresolved metapackage genomes -> external genomes), `load_external_genome_map` (a set's genomes) |
| `tests/` | source groups, unresolved genomes, assign_taxonomy, monotone RED, label masking, copy selection, alignment, diagnostics, accuracy, publish, subset, narrative |
| `quick_dist.py`, `test_trimmed_alignment.faa`, `*_example.*` | Misc/example inputs |

## annotation_workflow/ (branch `annotation`)

See `annotation_workflow/README.md`. `snakefile` (OrthoDB download/subset/index rules, `test_subset`) includes `rules/annotate.smk`
(genome list, OG statistics and candidates, references and refsets, `orthodb_place`, `annotation_qc`, `select_markers`, exports,
`export_hmms`, QC notebook) and `rules/benchmark.smk` (annotator benchmark, `--config run_benchmark=true`).
Scripts: `fetch_file.py`, `orthodb_tables.py` (subset, join-fasta, truncated-gzip-safe reader), `og_candidates.py`, `orthodb_place.py`,
`build_genome_list.py`, `annotation_qc.py`, `select_markers.py`, `build_marker_hmms.py`, `check_run.py`, `download_summary.py`;
benchmark figures (rules at the end of `rules/benchmark.smk`): `figure_benchmark_lib.py` (palettes, group tree, genome table, dot strip) and one script per figure, `figure_benchmark_main.py` (a-e) and `figure_benchmark_s1_heatmap.py` ... `s7_references.py`; `benchmark_genomes.py select --per-phylum` (`--config benchmark_per_phylum=true`, folder `benchmark_per_phylum/`).
benchmark: `scan_truth_sources.py` (truth-source scan for benchmark v2: ENA RNA-seq, RefSeq pairing), `benchmark_genomes.py`, `gff_models.py`, `reference_truth.py`, `compare_models.py`, `collect_benchmark.py`.
BUSCO predictor head-to-head (`rules/busco_compare.smk`, config block `busco_compare:`, `--config run_busco_compare=true`; plan `annotation_workflow/PLAN_busco_predictor.md`, RUNBOOK 3h):
`checkpoint bc_panel` (`scripts/busco_panel.py`: one random genome per family + the Bin Chicken genomes; `--test` = spread-out subset of the same panel), `bc_run` (genome x predictor;
`scripts/busco_compare_run.py`: BUSCO in scratch, private Augustus config, condensed result via `metapackage_workflow/scripts/busco_run.py`, `cost.json` with wall / CPU / peak memory),
`bc_collect` / `bc_compare` (`scripts/busco_compare.py`: `summary.tsv`, `markers_long.tsv`, `cost.tsv`, `occupancy.tsv`, `agreement.tsv`, `ceiling.tsv`; metrics, cost projection, `decide()` = the decision rule;
`report` = run check), ceiling rules (`bc_refseq_summary`, `bc_ceiling_list`, `bc_proteome`, `bc_ceiling_run`, with `busco_ceiling=true`), `bc_phase2_sizes`, `busco_predictor_notebook`
(`notebooks/build_busco_predictor.py` -> `notebooks/busco_predictor.ipynb`; executed copy, tables (CSV) and figures (PNG + SVG) in `notebooks/rendered/busco_predictor/`). Outputs under `outputs/annotation/busco_compare/`
(`runs/<arm>/<acc>/` shared by the pilot and the full panel; pixi env `busco` = BUSCO 6.1.0 + its tools). Tests: `tests/test_busco_{panel,compare_run,compare,notebook}.py` (+ `synthetic_busco_compare.py`;
run with `.pixi/envs/notebook/bin/python -m unittest discover -s tests -p "test_busco_*.py"`).
Annotator benchmark v2 for the DB-annotation decision (branch `annotation-bench`, RUNBOOK 3i; plan `annotation_workflow/PLAN_db_annotation_by_dec2.md`): `rules/benchmark_v2.smk` (`bm_proteome`, `bm_busco`, `bm_scaling`; included last in the snakefile),
`scripts/predicted_proteome.py` (tool GFF + genome -> proteins, one per gene, overlaps reduced; verified against miniprot's, Augustus' and MetaEuk's own protein output), `scripts/benchmark_cost.py` (cost fits per Mb, database tiers A / B from `genome_assembly_stats.tsv`,
`projection`, `max_genome_mb`, `recommend` = the per-clade tool rule), `scripts/score_rna_only.py` (genome-wide RNA-seq metrics for panel genomes with no published annotation), `scripts/subsample_fasta.py` (cost-scaling runs),
`benchmark_genomes.py select --panel` (panel A genome list, `--config benchmark_panel_a=true`, own folder `outputs/annotation/benchmark_panel_a/`) and `fix-contigs` (RefSeq <-> GenBank sequence names from the assembly report), `collect_benchmark.py` (adds `n_refs`
to `runtime.tsv` and writes `busco_proteins.tsv`); `rules/benchmark.smk` got `benchmark.rna_exclude`, optional marker truth (`bm_annotated`), the notebook inputs; `rules/rnaseq_truth.smk` got `judge_only` and the exclusion check in `rt_has_truth`.
Tests: `tests/test_{predicted_proteome,benchmark_cost,score_rna_only,subsample_fasta}.py` (+ extended `test_benchmark_{genomes,notebook}.py`, `test_rnaseq_truth.py`; `synthetic_benchmark.py` now also writes cost and BUSCO results).
Notebooks: `notebooks/annotation_qc.ipynb`, `notebooks/annotator_benchmark.ipynb`, `notebooks/busco_predictor.ipynb` (templates built by `notebooks/build_*.py`; executed copies
in `notebooks/rendered/`). `config/clades.tsv` = clades for candidate markers; `config/config.yaml` = refsets, markers, benchmark, genomes.
`tests/` has `synthetic_run.py` / `synthetic_benchmark.py` fixtures. Not yet run on real data at scale.

## benchmarking_workflow/

Separate nested git repo (gitignored here). Early stage; `plan.md` holds the expansion plan. Needs `final.smpkg`.

## Top level

`RUNBOOK.md` = the commands the user runs, in order, with expected output. `AGENTS.md`, `MEMORY.md`, `TODO.md`, `HISTORY.md`, this file = the docs.

## Conventions

- Environments: pixi per workflow (`pixi.toml`), rules use `conda: env("<name>")` -> `.pixi/envs/<name>`.
- Logs: every rule writes `logs/<rule>/<wildcards>.log`.
- Re-running: use `--rerun-triggers mtime` (or the orchestrator's `DOWNLOAD_FLAGS`) so code edits do not rerun BUSCO.
- galah's tool check calls `which -- <tool>`; RHEL's exported `which` bash function rejects `--`. `unset -f which` (or use the pixi `galah` env on the compute nodes) when running galah by hand.
- Heavy runs go to the batch queue (`mqsub` / `snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua`); the sandbox cannot submit via `snakemake_mqsub`.
- Never rewrite reference database taxonomy names (asserted in `assign_taxonomy`).
- Docs to keep fresh: `MEMORY.md` (state/decisions), `HISTORY.md` (append per session), `TODO.md`, this file.

## Workflow split (DESIGN, 2026-11-19, awaiting the user's approval; branch `refactor-annotation`)

Target: download -> annotation-main (all genomes: references and every external set) -> tree (per set) and metapackage. Benchmarks are
their own workflows. A rule is defined once; later stages read earlier outputs by path (the pattern the tree already uses for the metapackage).

### Entry points after the split

| Entry point (run from) | Contents | Working directory |
|---|---|---|
| `annotation_workflow/genomes.smk` (annotation-main, stage 1) | download (all of `download_data.smk`), BUSCO, QC, checkm2-style report, marker CDS, derep, genome DB stats/notebook | `metapackage_workflow/` (set by `workdir:`; see "Outputs stay valid") |
| `annotation_workflow/snakefile` (annotation-main, stage 2) | OrthoDB download/subset/index, own marker set (`annotate.smk`) | `annotation_workflow/` (unchanged) |
| `annotation_workflow/benchmarks/busco_predictor.smk` | `busco_compare.smk` | `annotation_workflow/` |
| `annotation_workflow/benchmarks/annotator.smk` | `benchmark.smk` + `benchmark_v2.smk` + `rnaseq_truth.smk` | `annotation_workflow/` |
| `annotation_workflow/benchmarks/discovery.smk` (if discovery is a benchmark) | `discover.smk` | `annotation_workflow/` |
| `metapackage_workflow/subworkflows/generate_metapackage.smk` | packages, windows, off-target, transcripts, metapackage | `metapackage_workflow/` (unchanged) |
| `tree_workflow/snakefile` | per-set tree, taxonomy, notebooks, publish | `tree_workflow/` (unchanged) |

The benchmark entry points and annotation-main stage 2 share one prelude (`rules/common.smk` = the current top of `snakefile`: config, `_flag`,
`env`, `log_path`, env check), the same `config/config.yaml`, scripts, pixi envs and `outputs/`. So every output path stays the same. The
`run_benchmark` / `run_busco_compare` switches only add targets to `rule all`; the entry point replaces them (`--config` overrides such as
`test_subset`, `benchmark_panel_a`, `busco_ceiling` stay).

### Every current rule -> new home

| Now | Rules | New home |
|---|---|---|
| `metapackage_workflow/subworkflows/download_data.smk` | all 15 (`download_jgi_metadata` ... `write_genome_manifest`, `discover_tsa`, `download_tsa`) | annotation-main stage 1 (`annotation_workflow/rules/download.smk`, moved unchanged) |
| `metapackage_workflow/snakefile` (orchestrator) | `run_download_subworkflow`, `run_generate_subworkflow` | stays; phase 1 points at `genomes.smk` (one path) |
| `generate_metapackage.smk` | `init_busco_lineage_cache`, `run_busco`, `busco_results_quality_control`, `build_checkm2_quality_report`, `extract_marker_cds`, `dereplicate_genomes` | annotation-main stage 1 (`annotation_workflow/rules/busco.smk`) |
| `generate_metapackage.smk` | `genome_assembly_stats`, `genome_database_notebook` | annotation-main stage 1 (genome DB overview; the benchmarks read `genome_assembly_stats.tsv`) |
| `generate_metapackage.smk` | `make_subset_manifest`, `aggregate_busco_sequences`, `graftm_create`, `intron_window`, `window_intron_summary`, `intron_survey_notebook`, `singlem_create`, `singlem_chainsaw`, `acquire_and_concat_hmms`, off-target rules (4), `singlem_regenerate`, `filter_invalid_singlem_packages`, `create_draft_metapackage`, `extract_transcripts`, `eukaryotic_transcripts`, `assign_eukaryotic_taxonomy`, `aggregate_transcript_taxonomy`, `make_nucleotide_sdb`, `create_final_metapackage` | metapackage (stay) |
| `tree_workflow/snakefile` | `build_external_manifest_table`, `init_external_busco_lineage_cache`, `run_external_busco`, `external_busco_results_quality_control`, `external_build_checkm2_quality_report` | annotation-main stage 1, per `{set}`: the same rules as the references (`run_busco` etc.); **after `tree-multiset` is merged** |
| `tree_workflow/snakefile` | `build_external_taxid_manifest`, `rebuild_taxonomy_mapping`, `aggregate_external_busco_sequences` | annotation-main stage 1 per `{set}` (taxonomy of a set, marker extraction); after `tree-multiset` |
| `tree_workflow/snakefile` | `make_subset_list`, `aggregate_subset_busco_sequences`, `merge_gene_fastas` ... `publish_trees` (all other rules) | tree (stay) |
| `annotation_workflow/snakefile` | `link_orthodb_file`, `head_orthodb_sequences`, `fetch_orthodb_file`, `fetch_orthodb_sequence_head`, `orthodb_subset`, `orthodb_fasta`, `orthodb_diamond_index` | annotation-main stage 2 (the DIAMOND index is only read by discovery; it stays with the other OrthoDB files) |
| `rules/annotate.smk` | `genome_list`, `og_stats`, `og_candidates`, `og_references`, `og_refsets`, `orthodb_place`, `annotation_qc`, `select_markers`, `export_markers`, `export_hmms`, `annotation_qc_notebook` | annotation-main stage 2 |
| `rules/busco_compare.smk` | `bc_*` (8), `busco_predictor_notebook` | benchmark: BUSCO predictor |
| `rules/benchmark.smk`, `benchmark_v2.smk` | `benchmark_candidates`, `bm_*` (12), `benchmark_genomes`, `benchmark_panel`, `annotator_benchmark_notebook`, `bm_proteome`, `bm_busco`, `bm_scaling` | benchmark: annotator |
| `rules/rnaseq_truth.smk` | `rt_*` (7) | benchmark: annotator (see below) |
| `rules/discover.smk` | `discovery_panel`, `disc_*` (4), `discovery_candidates`, `og_candidates_from_discovery` | benchmark: discovery, except `og_candidates_from_discovery`, which annotation-main keeps (it reads `discovery/candidates.tsv` by path when `markers.candidate_source: discovery`) |

Why `rt_*` goes with `bm_*`: they are coupled both ways. `rt_*` builds the truth for the genomes of the `benchmark_genomes` /
`benchmark_panel` checkpoints and reads `benchmark.rna_exclude` / panel A mode, and `bm_compare` reads the truth. As two workflows, one of
the checkpoints would have to be duplicated, or every run would become two runs. They stay two rule files in one entry point.

Discovery's inputs: `benchmark_candidates` output (`benchmark/all_genomes.tsv`, on disk), the truth-source scan, and stage 2's OrthoDB
index and refsets, all read by path.

### Shared rules (one definition each)

- **BUSCO** (`run_busco` + `init_busco_lineage_cache`): one rule for references and external sets. Today the tree has a copy
  (`run_external_busco`, own lineage cache in `tree_workflow/busco_downloads`); after `tree-multiset` the copy goes and the tree's external
  genomes become `{group}` = the set name in the same rule, writing to the paths they have now.
- **QC** (`busco_results_quality_control`) and the **checkm2-style report**: one rule each, per set (references = the current manifest).
- **Marker extraction**: `extract_marker_cds` (for derep) moves now. The per-gene FASTAs (`aggregate_busco_sequences`) stay in the
  metapackage for now: its subset / `marker_source: orthodb` / derep modes are metapackage-only. After `tree-multiset`, the tree's
  `aggregate_external_busco_sequences` becomes annotation-main's per-set aggregation. The tree's subset aggregation stays a tree-only quick check.
- Scripts stay where they are (`metapackage_workflow/scripts/`, already used by the tree), as do the pixi envs (`busco`, `galah`).
  Moving them would change every `script:` path and the `busco_run` imports for no gain.

### Outputs stay valid without rerunning BUSCO (recommended: keep every path)

The manifests hold paths relative to `metapackage_workflow/` (`outputs/busco/algae/X/...`, `outputs/genomes/...`), and ~20 config entries
and scripts in the metapackage, tree and annotation workflows resolve them against that folder. So stage 1 runs with `metapackage_workflow/`
as its working directory (`workdir:` in `genomes.smk`, the same thing the orchestrator does with `--directory`):

- no file moves, no manifest is rewritten, no consumer changes;
- Snakemake's metadata (`metapackage_workflow/.snakemake/`) is the same, so the BUSCO, QC, marker CDS and derep jobs plan as they do now;
- logs keep going to `metapackage_workflow/logs/<rule>/`;
- the existing `ancient()` on the genome and lineage inputs of `run_busco` stays; nothing new is needed.

The alternative is to move `outputs/{genomes,busco,derep}` and part of `outputs/metadata` into `annotation_workflow/outputs/` with `mv`
(instant, keeps mtimes) plus `--rerun-triggers mtime`. It also needs a base directory in every consumer of the manifests (scripts
`aggregate_busco_sequences`, `intron_window`, `prepare_off_target_*`, `snapshot_intron_survey`, `subset_genomes`, the tree's
`source_groups` / unresolved route, and the annotation config). It's a larger change, and the payoff is only a cleaner folder name, so I'd
leave it for later.

External sets (step after `tree-multiset`): their BUSCO results stay in `tree_workflow/output/...`. From `metapackage_workflow/`, the
path `../tree_workflow/output/...` is also valid from `tree_workflow/`, so manifests written by the shared QC rule resolve from both.

### How the tree and metapackage consume annotation-main

By path, with no producing rule (an absent file is a MissingInputException that says to run annotation-main):
- metapackage: `busco_quality_control_results.tsv`, `checkm2_quality_report.tsv`, `full_table.tsv` per genome (introns, transcripts), derep
  outputs (when `singlem.derep.enabled`), `genomes_to_process.paths`, `taxonomy_mapping.tsv`, genome files: the same path strings as now.
- tree: unchanged for the references (it reads the metapackage's `outputs/singlem/input` and annotation-main's QC/derep paths, as now).
  External sets (after `tree-multiset`): annotation-main's per-set QC manifest, checkm2 report, taxonomy and per-gene FASTAs.

### Order of work on the branch

1. Split the annotation workflow: `rules/common.smk`, main `snakefile`, `benchmarks/*.smk`. Equivalence: dry runs of each target used in RUNBOOK
   3/3a-3i plan the same jobs as before.
2. Stage 1 `genomes.smk`: move download + BUSCO/QC/checkm2/marker CDS/derep (+ genome DB) out of the metapackage. Equivalence: from
   `genomes.smk` the phase-2 BUSCO, QC and derep targets plan as up to date (same command as RUNBOOK 1 A/B without `--forcerun`), and the
   metapackage's full dry run plans the same jobs minus the moved rules.
3. After `tree-multiset` is merged: rebase, then move the tree's external BUSCO/QC/checkm2/taxonomy/aggregation into stage 1 per `{set}`.
   Equivalence: tree dry run per set "Nothing to be done" or the same jobs as before.
4. Update the docs and RUNBOOK commands, run all unit tests.
