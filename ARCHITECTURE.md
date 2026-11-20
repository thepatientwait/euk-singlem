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
| `subworkflows/download_data.smk` | Moved to `annotation_workflow/subworkflows/download_data.smk` (annotation-main stage 1a; see "Workflow split" below). Rules: `download_jgi_metadata`, `jgi_request_restore`, `download_jgi_genome`, `download_p10k_metadata`, `discover_ncbi_genomes`, `build_unified_manifest`, `download_ncbi_genome`, `fetch_ncbi_taxonomy`, `cleanup_failed_genomes`, `write_genome_manifest`, `discover_tsa`, `download_tsa` |
| `subworkflows/generate_metapackage.smk` | Phase 2 (~25 rules; `run_busco`, QC, checkm2-style report, `extract_marker_cds`, `dereplicate_genomes` moved to `annotation_workflow/subworkflows/genomes.smk`): `aggregate_busco_sequences`, `graftm_create`, `intron_window`, `window_intron_summary`, `intron_survey_notebook`, `singlem_create`, off-target rules, `create_draft_metapackage`, `extract_transcripts`, `eukaryotic_transcripts`, `aggregate_transcript_taxonomy`, `make_nucleotide_sdb`, `create_final_metapackage` |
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
| `snakefile` | One tree per external set (`{set}` wildcard); includes `../annotation_workflow/rules/external_sets.smk` (external genomes BUSCO per `{group}`, candidate QC + `galah_genome_info` + `galah_dereplicate`, QC, checkm2, taxonomy, `aggregate_external_busco_sequences`); own rules: `aggregate_subset_*`, `merge_gene_fastas`, `famsa`, `bmge`, `generate_alignment`, `build_tree`, `reroot_tree`, `phylorank_decorate`, `phylorank_red`, `prepare_taxonomy`, `assign_taxonomy`, `generate_metadata`, `label_masking`, notebook rules, `publish_trees` |
| `config.yaml`, `paths.yaml` | tree settings (`tree.derep_modes`, `copy_modes`, `fasttree_args`, `subset`); paths incl. notebook dir. The sets, outgroup, BUSCO and aggregation settings: `annotation_workflow/config/external_sets.yaml` |
| `scripts/assign_taxonomy_v5.py` | RED-based naming; pure tree logic separate from I/O. MIXED-node majority naming, name-change assertion |
| `scripts/monotone_red_tree.py` | Makes RED non-decreasing root to tip, checks cutoff clearance; raw trees kept as `*.phylorank_raw.tree` |
| `scripts/label_masking.py` | Hide 15% of reference labels, re-assign, report recovery |
| `scripts/copy_selection_lib.py`, `tree_accuracy_lib.py`, `tree_diagnostics_lib.py`, `tree_fragmentation.py` | Notebook computations |
| `scripts/notebook_narrative.py`, `run_notebook.py` | Generated key findings/verdicts; nbconvert runner (moves tagged `findings-top` cells up) |
| `scripts/source_groups.py` | genome -> download source (from the BUSCO QC manifests); `source_group` column, by-source notebook tables |
| `scripts/publish_trees.py` | Copies finals to `~/trees/<date>/` with MANIFEST/RUN_INFO |
| `notebooks/` | `tree_diagnostics`, `tree_accuracy`, `copy_selection` templates; `rendered/` executed copies |
| `output/<set>/{derep}/{copies}/`, `output_subset_<name>/<set>/` | Results; four trees per set = `{all,derep}` x `{single,multi}`; `output/taxonomy/` shared reference taxonomy (prepared); set QC, galah, aggregation, taxid manifest and NCBI rebuild in `../annotation_workflow/outputs/external_sets/` |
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

## Workflow split (branch `refactor-annotation`; design approved 2026-11-19, steps 1-3 built, not merged)

Target: download -> annotation-main (every genome: references and every external set) -> tree (per set) and metapackage. Benchmarks are their
own entry points. A rule is defined once; later stages read earlier outputs by path (the pattern the tree already used for the metapackage).

User decisions (2026-11-19): download lives in annotation-main; the genome data MOVES to `annotation_workflow/` (the new data root); discovery
is a benchmark; `rt_*` stays with `bm_*` in one annotator benchmark. Gene prediction (2026-11-20, from the annotator benchmark): miniprot
is accurate and ~480x cheaper than Augustus, so annotation-main uses miniprot for the broader gene prediction as well as for BUSCO (BUSCO's
default predictor, already in use). Nothing new is built for this: it is the predictor choice the rules already make.

### Entry points (all run from `annotation_workflow/` unless noted)

| Entry point | Contents |
|---|---|
| `subworkflows/download_data.smk` (stage 1a) | download, moved unchanged from the metapackage (config `config/genomes.yaml`, `config/genomes_paths.yaml`, `config/secrets.yaml`) |
| `subworkflows/genomes.smk` (stage 1b) | `init_busco_lineage_cache`, `run_busco`, `busco_results_quality_control`, `build_checkm2_quality_report`, `extract_marker_cds`, `dereplicate_genomes` (moved verbatim) |
| `snakefile` (stage 2) | OrthoDB download/subset/index (`rules/orthodb.smk`), own marker set (`rules/annotate.smk`, incl. `og_candidates_from_discovery`) |
| `benchmarks/busco_predictor.smk` | `bc_*` (`rules/busco_compare.smk`) |
| `benchmarks/annotator.smk` | `bm_*`, `benchmark_panel`, `rt_*` (`rules/benchmark.smk`, `benchmark_v2.smk`, `rnaseq_truth.smk`) |
| `benchmarks/discovery.smk` | `disc_*` (`rules/discover.smk`; includes the annotator files for its genome list and panel settings) |
| `metapackage_workflow/subworkflows/generate_metapackage.smk` | packages, windows, off-target, transcripts, metapackage, genome DB overview (`genome_assembly_stats`, notebook) |
| `metapackage_workflow/snakefile` | orchestrator: phase 1 = stage 1a, phase 2 = stage 1b then the metapackage |
| `rules/external_sets.smk` (stage 1b, target `external_sets` of `subworkflows/genomes.smk`) | the external sets: `build_external_manifest_table`, BUSCO, QC, checkm2-style report, candidate QC + galah, taxid manifest + NCBI rebuild, `aggregate_external_busco_sequences` (config `config/external_sets.yaml`) |
| `tree_workflow/snakefile` | per-set tree, taxonomy, notebooks, publish; includes `rules/external_sets.smk` (its checkpoints are part of the tree DAG) |

`rules/common.smk` is the shared prelude of stage 2 and the benchmarks (config, `_flag`, `env`, `log_path`); the benchmark entry points
include annotation-main's rule files, so a benchmark run still builds the refsets it needs. The `run_benchmark` / `run_busco_compare` switches
are gone (the entry point replaces them); other `--config` switches are unchanged. Stage 1 still uses metapackage_workflow's scripts,
`helpers.py` and pixi envs (`busco`, `galah`), which the tree shares; moving them would only change paths.

### Data root and how consumers read it

The manifests store paths relative to the data root (`outputs/busco/<group>/<acc>/...`, `outputs/genomes/...`); stage 1 runs in
`annotation_workflow/`, so they stay as they are. Consumers:
- metapackage: `config/paths.yaml` entries of annotation-main outputs start with `../annotation_workflow/`; `config/genomes.yaml` is loaded
  first (one copy of the BUSCO QC switches the aggregation must agree with); `aggregate_busco_sequences.py` and `intron_window.py` take
  `busco_base` (relative manifest rows resolve there, absolute ones stay); the derep manifest is read by path instead of from the checkpoint.
- tree: `config.yaml` `metapackage:` paths of the genome manifest, taxonomy, QC and derep point to `../annotation_workflow/`; `ANNOTATION_ROOT`
  is the base for manifest rows (unresolved genomes, subset, source groups).
- annotation stage 2 / benchmarks: `genomes.metapackage_root: "."`, QC base `"."`, `busco_downloads`, `p10k_meta` now local.
- CLI scripts: `select_phase2_genomes.py`, `download_summary.py`, `snapshot_intron_survey.py` read the data under `annotation_workflow/`.

The move itself is `annotation_workflow/scripts/move_genome_data.sh` (RUNBOOK, top): `mv` of `outputs/{genomes,busco,derep}`,
`outputs/metadata/{source,manifests,taxonomy}`, the moved QC / download-report files, `busco_downloads/` and `config/secrets.yaml`, and of the
external sets' data (`tree_workflow/output/{external/busco,<set>/{metadata,singlem_input,singlem_genome_input},taxonomy/{taxid_manifest,
taxonomy_mapping_rebuilt}.tsv}` -> `outputs/external_sets/`); mtimes are kept, so with `--rerun-triggers mtime` nothing reruns. Tables that hold
ABSOLUTE paths (genome lists, panels, external-set metadata) and the relative BUSCO rows of the external QC manifests are rewritten in place with
their mtime kept. `tree_workflow/busco_downloads/` stays: the external aggregation's `hmms_and_names_busco.tsv` points into it. `.snakemake` metadata of the moved outputs stays behind in
`metapackage_workflow/`, so params/code triggers have no record for them: use `--rerun-triggers mtime`, as the RUNBOOK already does.

### Every rule -> its home

| Now | Rules | Home |
|---|---|---|
| metapackage `download_data.smk` | all 15 | stage 1a |
| metapackage `generate_metapackage.smk` | BUSCO, QC, checkm2-style report, marker CDS, derep (6) | stage 1b |
| metapackage `generate_metapackage.smk` | the other ~25 (aggregation, packages, windows, off-target, transcripts, genome DB) | metapackage |
| tree | `build_external_manifest_table`, `init_external_busco_lineage_cache`, `run_external_busco`, `external_busco_results_quality_control`, `external_build_checkm2_quality_report`, `build_external_taxid_manifest`, `rebuild_taxonomy_mapping`, `external_busco_candidates_quality_control`, `external_candidates_checkm2_quality_report`, `galah_genome_info`, `galah_dereplicate`, `aggregate_external_busco_sequences` | stage 1b per `{set}` (`rules/external_sets.smk`, step 3) |
| tree | the rest (subset, merge, alignment, tree, RED, taxonomy, notebooks, publish) | tree |
| annotation `snakefile` + `annotate.smk` | OrthoDB rules (7), `genome_list` ... `annotation_qc_notebook` (11) | stage 2 |
| annotation `busco_compare.smk` | `bc_*` (8), `busco_predictor_notebook` | busco_predictor benchmark |
| annotation `benchmark*.smk`, `rnaseq_truth.smk` | `benchmark_candidates`, `bm_*`, `benchmark_genomes`, `benchmark_panel`, notebook, `rt_*` | annotator benchmark |
| annotation `discover.smk` | `discovery_panel`, `disc_*`, `discovery_candidates` | discovery benchmark |

Marker extraction: `extract_marker_cds` moved (step 2). The per-gene FASTAs (`aggregate_busco_sequences`) stay in the metapackage for the
references (its subset / `marker_source: orthodb` / derep modes are metapackage-only); in step 3 the tree's `aggregate_external_busco_sequences`
becomes stage 1b's per-set aggregation.

### Steps

1. Done: annotation split (commit "annotation: split into annotation-main ..."); dry runs of RUNBOOK 3/3b/3e/3h/3i targets plan the same jobs as before.
2. Done: stage 1 (download + BUSCO/QC/checkm2/marker CDS/derep) out of the metapackage, data root `annotation_workflow/`; paired dry runs of the
   old and new layouts on the same data (see HISTORY).
3. Done (2026-11-20): the tree's external BUSCO/QC/checkm2/galah/taxonomy/aggregation are `rules/external_sets.smk` (config `config/external_sets.yaml`),
   included by stage 1b (target `external_sets`) and by the tree, whose DAG needs the two checkpoints (user decision: one shared rule file rather than a
   separate stage read by path). Their data moves too (user decision), `tree_workflow/output/X` -> `annotation_workflow/outputs/external_sets/X`; every
   path in the config starts with `../`, so it means the same file from both workflow folders, and so do the rewritten relative manifest rows. Paired dry
   runs: tree 822 jobs in both, the external targets the same 6 jobs (+ the `external_sets` target rule), BUSCO head-to-head and stage 1b `all` nothing to do.
