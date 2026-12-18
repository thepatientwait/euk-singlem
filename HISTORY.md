# HISTORY: what was done, in order

Append-only log. Current state lives in `MEMORY.md`, open work in `TODO.md`, code layout in `ARCHITECTURE.md`.
Sessions are stored in `~/.local/share/opencode/opencode.db` (SQLite, read-only queries work), but this file is
the cheap way to recover context. Add a section at the end of each working session.

| Session | Dates | Topic |
|---|---|---|
| Greeting and conversation start | Oct 19-20 | `graftm_create` crash, taxonomy leaks, non-reference NCBI genomes |
| Singlem not found in PATH | Oct 20 | Broken conda env (stopped early) |
| PhyloRank sample population error | Oct 20-21 | Tree rooting, `assign_taxonomy` rewrite, taxonomy query consolidation |
| Genomes missing taxonomy mapping | Oct 22 | Download DAG, pixi conversion, per-rule logs, JGI tape restore |
| Debugging download failures | Oct 23 | Download hardening, tree diagnostics, 4-tree design, subset mode, notebooks |
| Consolidate sessions into one | Oct 26-27 | Introns and SingleM windows, `*` fix, `{introns}` variants, snapshots |
| Previous session todo list | Oct 27 | Decisions, RED/MIXED/copy-selection work, annotation workflow |
| Context check | Oct 28 | Recovered context, refreshed these docs, commits |

---

## 1. Taxonomy and manifest fixes (Oct 19)

**Trigger:** `graftm_create` failed with "Unable to find sequence ... in the taxonomy definition" for 48 `GCA_*` sequences.

**Root cause:** 137 p10k genomes had an empty `tax_id`. `write_genome_manifest` had its taxonomy filter commented out, so they entered BUSCO and gene aggregation. `aggregate_busco_sequences.py` wrote all sequences to the FASTA but only taxonomy-resolved ones to the TSV.

**Why the tax_ids were missing (confirmed against the NCBI API):**
- 126 had strain-level tax IDs that the old Entrez lookup never matched to the manifest's accession version.
- 11 were replaced or suppressed assemblies. Datasets drops them, and Entrez reports the paired `GCF_` accession.

**Fixes:**
- Restored the taxonomy gate in `write_genome_manifest`.
- `aggregate_busco_sequences.py` now writes the FASTA and TSV from the same resolved set.
- New `scripts/ncbi_taxid_resolver.py`: Datasets REST in batches of 20, with an Entrez fallback and GCA/GCF matching. Wired into `build_unified_manifest.py`.
- Patched the live data: all 137 recovered. `taxonomy_mapping.tsv` went from 10,298 to 10,435 rows.

**Environment notes:**
- The user's `euk-singlem` and `tree` conda envs live under `/work/microbiome/users/n9985158/`, which is not mounted in the sandbox.
- NCBI network access needs an explicit CA bundle (`/etc/pki/tls/certs/ca-bundle.crt`).

## 2. NCBI scope change (Oct 19-20)

- **Counts for Eukaryota (2759):** 74,299 total (25,515 reference, 48,784 non-reference).
- **With the Metazoa/Viridiplantae exclusion:** 30,328 total (6,670 reference, 23,658 non-reference).
- **After the p10k/JGI anti-joins:** 9,944 net-new non-reference genomes.
- **Stock-take of `outputs/genomes/ncbi/` (24,658 files):**
  - 17,762 were off-target Metazoa/Viridiplantae references.
  - 6,588 were on-target references.
  - 13 were non-reference.
  - 295 were replaced or unknown.
- **Implemented (user's two requests):**
  - `discover_ncbi_genomes.py` now runs two queries. References come without subclade exclusions (`include_metazoa_viridiplantae_refs: true`), and non-references are always subclade-filtered.
  - `reference_only: false`.
  - `download_genome.py` skips genomes already on disk.
  - Removed `ncbi_genomes.tsv` as a download-rule input, so regenerating discovery doesn't force re-downloads.
- **Result:** 32,576 assemblies planned, 66% already cached, 11,077 to download (~2.5 TB).

## 3. Tree rooting and PhyloRank crash (Oct 20)

- **Crash:** `phylorank outliers` raised `ValueError: Sample larger than population`.
- **Cause (corrected mid-session):** the Asgard-outgroup reroot (`outgroup.enabled: true`) produced a 3299/440 root split. `p__Ascomycota` landed on the root label, so every leaf looked like Ascomycota. The first diagnosis blamed midpoint rooting, which was wrong. The midpoint fallback never ran.
- **Actions:**
  - Set `outgroup.enabled: false` and kept midpoint rooting.
  - `generate_alignment` now drops the Asgard accessions when the outgroup is off.
  - `helpers.py` no longer swallows `IncompleteCheckpointException`. That swallowing had produced an empty gene list and the polars "expected at least 1 input" error.
  - Added `use_multi_copy` params to the tree BUSCO QC rule.
  - Added an `allow_missing_taxonomy` flag to `aggregate_busco_sequences.py`. It defaults to false in the metapackage and is true in the tree workflow, because 636 external genomes have no taxonomy.
- **Re-running:** use `--rerun-triggers mtime` so rule-code and env changes don't rerun 640 BUSCO jobs. `--rerun-incomplete` clears the stale marker on `concatinated_alignment.fasta`.

## 4. `assign_taxonomy_v5` rewrite and taxonomy consolidation (Oct 20-21)

**Six bugs found and fixed:**
- Singletons not counted as clades.
- Conflicts not propagating up and down.
- Lower ranks leaking from the parent.
- Blank-taxonomy genomes classed as reference.
- No truncation below the phylum RED cutoff.
- Exact purity causing `Name_N` suffixes.

**Result of the rewrite:**
- Clade splitting is shelved.
- Database labels are kept below the phylum cutoff.
- The tree logic is separate from file I/O.
- 341 s became 0.9 s.
- 19 unit tests.
- The rule now writes headers, and `generate_tree_metadata.py` reads both formats.
- On the real tree, 0 reference labels changed, 27 genomes moved from reference to target, and distinct phyla went from 46 to 68 because of new `Eukarya_pN` placeholders.

**Taxonomy query consolidated:**
- `metapackage_workflow/scripts/fetch_ncbi_taxonomy.py` is now the single query and cleaning path.
- Outputs: explicit rank columns, `tax_status` (complete, partial or unresolved) and `parsed_taxon_string`.
- Domain is always `Eukarya`, and `k__` is dropped.
- Same-named different species get `_1`, `_2`.
- `prepare_taxonomy` now just splits the mapping by `tax_status`.
- Deleted dead scripts: old fetch v1, `assign_taxonomy_v4`, `summarize_eukcc_results`, `aggregate_gene_sequences`, `create_gene_taxonomy_files`.
- Real-data result: 10,435 rows (9,056 complete, 1,116 partial, 263 unresolved).
- The 263 unresolved are p10k "Eukaryota sp." / "uncultured eukaryote" genomes. They are dropped by the manifest gate (undecided whether to give them a placeholder).

## 5. Download DAG, pixi, logging, orchestrator (Oct 22)

- **Missing genomes:**
  - Many genomes were missing: 11,077 NCBI, ~600 JGI, and 7 zero-byte p10k files.
  - A `--touch` on Oct 20 had marked everything done, so the dry run said "nothing to do".
  - The DAG now schedules only genomes that are not on disk (`build_all_genomes_to_download`).
  - Zero-byte markers are left in place. `retry_failed_downloads: false` is the opt-in to retry them.
  - `download_jgi_genome.py` got a skip-if-exists guard.
- **Pixi conversion (commits `7274535`, `f8458be`, `8c7384e`, `bdf95ec`):**
  - Both workflows now follow the `env_predictors` layout: a default env plus per-rule envs (`singlem`, `graftm`, `busco`, `coverm`, and tree `busco`/`eukcc`/`taxonomy`/`align`).
  - Rules use `conda: env("<name>")`.
  - Old `envs/*.yml` were deleted.
  - Pins to keep: tree `busco>=5` (the solver otherwise picked `4.0.beta1`).
- **Orchestrator (`fc62f8c`, `f65bfb2`):**
  - Fixed config paths, secrets loading and `sys.executable -m snakemake`.
  - `--config dryrun=true` dry-runs both phases (download 11,691 jobs, generate 42,188).
- **Per-rule logs (`4e6ca7a`):**
  - Every rule writes `logs/<rule>/<wildcards>.log`, overwritten on each run.
  - `configure_logger()` dup2s fds 1 and 2.
  - `shell:` rules use `exec > {log} 2>&1`.
  - `run:` rules use `redirect_to_log`.
- **JGI tape-restore redesign (`55a70fa`):**
  - `jgi_request_restore` sends batched restore requests.
  - Batches that fail with a 4xx are split to isolate bad entries. `Aspparac1` can't be restored (404, its file is named `Asppha1_...`).
  - Fail-fast on 401/403.
  - 586 fungi and 15 algae genomes were requested.
- **Cleanup:** 859 queued `metapackage_wor*` jobs from an earlier run were `qdel`'d.

## 6. Download hardening (Oct 23)

**Failure analysis of the first big download:**
- **JGI 409 (261):** files in `RESTORE_REGISTERED` were not excluded from the DAG.
- **JGI 500/timeouts:** ~600 jobs hit the API at once, with no concurrency cap and no jitter.
- **Stale metadata:** the JGI JSONs never refreshed (the API said RESTORED for 295 genomes the JSON listed as registered).
- **NCBI:** 3 huge genomes (12/30/11 GB) hit the 4 h walltime while gzipping.
- **Token:** a later failure was a double `Bearer Bearer` prefix in `secrets.yaml`.

**Fixes (commits `9d829e4`, `80cc344`, `d4b3393`, `54dc9e7`, `468a6f0`, `233a976`):**
- NCBI downloads fetch the pre-gzipped `*_genomic.fna.gz` from FTP with an md5 check. They fall back to `datasets` plus pigz, and CPUs double on retry.
- JGI: `jgi_api` resource cap (10), jitter and `Retry-After`, a 120 s file-list timeout, and a token preflight that rejects non-JWTs. A double `Bearer` prefix is now tolerated.
- Waiting jobs: genomes still on tape get jobs that poll every 15 min with no limit of their own. Runtimes are 2/4/6 h across three attempts. They re-read `secrets.yaml` before each authenticated call.
- `download_jgi_metadata` is a normal rule again. Force it with `--forcerun`, or delete the JSONs.
- Deleted 2,569 orphan genomes (134 GB): 2,557 NCBI, 7 fungi, 5 algae. The list is in `outputs/metadata/reports/deleted_orphan_genomes.tsv`.
- Removed 3 stale `.partial` files and the 7 empty p10k files (all available from the NCBI FTP).
- Memory fixes: capped polars/rayon threads for 190-CPU nodes (a JGI job was OOM-killed at 1 GB while parsing the Snakefile), and bumped JGI jobs to 2 GB. My 2 GB setting for the big NCBI genomes was a bug and is now 8 GB.
- Final state: NCBI 33,178, p10k 2,751, algae 250, fungi 3,631 on disk. 68 JGI genomes were still restoring and 1 (`Aspparac1`) was refused.
- Run with `--keep-going --resources jgi_api=10`. The orchestrator adds these, but a direct `snakemake -s subworkflows/download_data.smk` call does not.

## 7. Tree quality investigation (Oct 23)

**User complaint:** negative branches, Bigyra and others fragmented, `_N` suffixes on clade names, and a remembered better tree.

**Findings:**
- **Negative branches:** these come from PhyloRank's RED rescaling (median over rootings, then child minus parent). They are not from FastTree. Only 3 nodes in the old tree, worst -0.027. `assign_taxonomy` now clamps child RED to at least the parent's. The branch lengths are not fixed.
- **`_N` suffixes:** stale outputs from the old script (Oct 20 19:40). The current script does no splitting.
- **`fasttree -nt` on a protein alignment** was in the first commit. Switching to `-lg -gamma` (now the default) explains only ~10% of the fragmentation.
- **Fragmented clades:** 77 of 132 extra order-level pieces are single tips. Support is high (82-94% have SH-like support of at least 0.95). Labels, contamination and NCBI non-monophyly are the main suspects. Examples:
  - Mortierellomycota among Mucoromycota.
  - A Rhodophyta genome among Bacillariophyta.
  - `Ashace_FM2008_1` (Dothideomycetes) sitting in Saccharomycetes.
- **No indexing bug.** The duplicates were in the stale Sep-29 `merged_input` (copy numbers up to 23).
- **Multicopy code:** the intent is to keep the single top-scoring copy per BUSCO, which the code does. Real problems were fixed: the flag sat at the wrong config path and was never passed to the tree checkpoint, and QC counted rows rather than distinct genes.
- **Top-copy heuristic** matches the most peer-like paralog only 73-77% of the time.
- **Old "good" tree** couldn't be located in git or the logs. The only non-derep JGI+p10k artifact is `backup/final_metapackage.smpkg` (April, 4,910 genomes).

**Changes (commits `b4e9eb9`, `7e9818a`, `c048552`, `155c552`, `e78f085`, `94d4764`, `6aa47b2`, `d1195ef`, `43ee46e`):**
- **Four trees:** `{derep: all|derep} x {copies: single|multi}`. `single` uses Complete BUSCOs only. `multi` adds the top Duplicated copy. Both come from one aggregation through a `<gene>_status.tsv` sidecar.
- **Genome filters:** merge fails on duplicate IDs, stop codons are cleaned, and genomes with fewer than 20 genes are dropped.
- **Subset mode:** `--config subset=family5|jgi_p10k|jgi_p10k_family5` writes to `output_subset_<name>/`. `family5` is 5 random genomes per family (2,209) plus 50 external.
- **Notebooks:**
  - Two global notebooks, `tree_diagnostics.ipynb` and `tree_accuracy.ipynb`, in `output/notebooks/`.
  - Executed via nbconvert to `.ipynb`, mostly figures.
  - `tree_accuracy` includes the old comparison notebook.
  - A rooting-independent, sister-aware monophyly metric.
- **`publish_trees` rule:** copies the final trees, metadata and the two notebooks to a timestamped `~/trees/<date>/` with `MANIFEST.tsv` and `RUN_INFO.txt`.
- **`reroot_tree` bug:** it was a `run:` rule that ignored `conda:` and failed 16 times with `No module named dendropy`. It is now a `script:` rule.
- **`ancient()` on the two upstream inputs of `run_external_busco`:** code or env edits no longer trigger 640 BUSCO reruns.
- **`family5` smoke test (25 steps, all passed):**
  - `all` trees have 2,259 tips and `derep` trees have 936.
  - RF distance between single and multi is ~0.05, and between `all` and `derep` ~0.10.
  - Order-level extra pieces: ~155 for `all` vs ~60-65 for `derep`.
  - `build_tree` ran out of memory at 7 GB on the first attempt, so raise the base memory for the full run (suggested 24 GB).

---

## 8. Introns and SingleM windows (Oct 26-27; commits `54eac49`, `21cc22c`)

**Why:** SingleM windows (20 aa / 60 nt) are matched against metagenomic DNA reads, which cannot span an intron.
A window containing an intron in a genome can never be recovered from that genome.

**Findings (8,931 genomes, 129 genes, ~92% of gene models mappable):**
- Existing windows (from `singlem seqs`) cross an intron in >5% of covering genomes for 49 of 129 genes (13 are >25%; worst `344220at2759` 74%).
- Best-covered window ignoring introns: 51 of 129 over the limit. The window the workflow now picks: 1 of 129 (`248751at2759`, 14.8%, no cleaner window exists).
- Avoiding introns costs little: new windows score a mean 99.8% of the best coverage, never below 97.4%.
- Median marker gene has 2 introns; Basidiomycota and Chlorophyta are intron-rich, Ciliophora nearly intronless.
- **Coordinate bug:** `singlem seqs` ran on GraftM's reference alignment, which has extra insert columns (386 vs 373 HMM columns for one gene; 117 of 129 genes mismatched). `singlem create/pipe` number windows in HMM columns, so for 105 genes the stored window pointed to a different place than scored (up to 25 columns). Root cause: BUSCO proteins contain `*`, which `graftm create --hmm` keeps as nearly empty columns. Recovery effect on existing packages not tested.

**Implemented (`metapackage_workflow/`):**
- `intron_utils.py` (GFF exons -> introns -> HMM columns), `intron_window` rule (per gene), `window_intron_summary` (gates `create_draft_metapackage`; `introns.strict: true` stops on a gene with no clean window).
- `{introns}` wildcard: `corrected` always built; `naive` (negative control) only with `build_naive: true`. Paths of packages, metapackages and transcripts carry it; old `initial/final/regenerated` folders are orphaned.
- `extract_transcripts` rewritten: one record per intron-free exon block (`<gene>|exon<i>of<n>`), output in `outputs/transcripts/exon_blocks/`.
- `aggregate_busco_sequences.py` strips `*`; `graftm_create` fails if alignment width != HMM length.
- Subset mode (`--config subset=family5|jgi_p10k|jgi_p10k_family5`) -> `outputs/subset_<name>/`.
- Notebook `notebooks/intron_survey.ipynb` is generated by `notebooks/build_intron_survey.py`; rendered copies go to `notebooks/rendered/`.
- Snapshots: `scripts/snapshot_intron_survey.py create|compare|render`; baseline `baseline_2026-10-26` (47 MB, gitignored) and `subset_family5_2026-10-27`.
- Subset results (2,209 genomes): genes over the 5% limit 66 (naive) vs 1 (corrected); mean span fraction 12.7% vs 1.5%.
- Boolean `--config` overrides (`"false"` string) are now parsed correctly. Deleted `backup/final_metapackage.smpkg` (as asked) and the old `outputs/singlem/introns/`.
- Fixed `MissingInputException` in `extract_transcripts`: the stale QC manifest still listed 3 deleted genomes; `get_genomes_with_transcripts_factory` now intersects with `genomes_to_process.paths`.

**Transcriptomes (TSA): planned, not started.** Plan in TODO.md. Only discovery code is in `metapackage_workflow/sandbox.ipynb`.

## 9. Decisions and tree work (Oct 27; commits `419b826` ... `6e40118`)

User decisions: MIXED nodes take the majority name (1B); keep polyphyletic splitting shelved (2); replace top-score copy with peer-closeness (3B); unresolved p10k genomes are tree targets only (4); print a summary of undownloaded genomes on exit (5).

- `419b826` download summary at exit (`scripts/download_summary.py`, onsuccess/onerror in `download_data.smk`); manifest warns about absent genomes.
- `5967538` 263 unresolved p10k genomes pass the manifest gate (tree targets); metapackage still skips them via `tax_status`.
- `dcaece0` MIXED nodes above the rank's RED cutoff take the majority reference name; audit in `mixed_nodes.tsv`. On `family5` no real database label changed (32 placeholders replaced).
- `a522d8e`, `b521d17` peer-similarity copy selection for Duplicated BUSCOs (`peer_copy_selection.py`, `copy_selection_lib.py`, `multi_copy_selection: peer`). On `family5` 31% of choices switched away from top score.
- `48e9a66` negative RED branches: cause is PhyloRank taking medians over different rooting sets for parent and child. `monotone_red_tree.py` makes RED non-decreasing root-to-tip in place; raw trees kept as `*.phylorank_raw.tree`. Full tree: 3 negative branches, 8 nodes raised, max 0.040; no rank decision can change.
- `609c85e`, `06f4fc5` tree notebooks to `notebooks/rendered/`, with generated key findings, per-figure takeaways, thresholds cell and what-to-do-next table (`notebook_narrative.py`).
- `75802b9` safeguards: raised nodes must stay 0.05 below the lowest rank cutoff; warning if `enforce_monotone_red` fires; assertion that reference database names never change.
- `26797cd` `multi_copy_min_gain` (0.02): switch rate fell 31% -> 11%.
- `549f791` `annotation_workflow/`: OrthoDB download as Snakemake rules (file names unverified: OrthoDB returned 403 from the sandbox).
- `6e40118` `label_masking` rule: hides 15% of reference labels and re-assigns. `family5` all/single recovery: phylum 99.4%, class 95.1%, order 88.6%, family 74.0%, genus 64.3%; wrong-name rates 0.6-3.9%.

## 10. Context recovery and clean-up (Oct 28)

- Downloads finished: `DOWNLOAD SUMMARY` shows 39,244 expected, 7 outstanding (all p10k zero-byte markers, accepted). On disk: ncbi 33,178; p10k 2,751 (7 empty); algae 260; fungi 3,861.
- Committed the intron work (`54eac49`, `21cc22c`) and removed tracked PBS logs (`7043e78`). Unit tests: 92 pass in the metapackage default env.
- Deleted stale: `jgi_not_ready.*` / `jgi_restore_requested.*` reports, `tree_workflow/output_subset_family5/comparison/`. Refreshed the `phase1_download.done` flag (it was dated Mar 23 and would have made the orchestrator skip phase 1). `LOGGING_HANDOFF_env_predictors.md` no longer exists in this repo.
- Wrote `MEMORY.md`, `HISTORY.md`, `TODO.md`, `ARCHITECTURE.md`, `AGENTS.md` (this file replaces `SESSIONS_SUMMARY.md`).

## 11. TSA transcriptomes and galah dereplication (Oct 28; branch `transcripts`)

User decisions: add TSA to the tree too; novel taxa only (genomes are trusted more); switch derep to galah now; the assistant may run the Coolia BUSCO trial. Branches `transcripts` and `annotation` created from `76b2c40`.

- **Coolia trial** (`test/Coolia_malayensis_transcripts.fasta`, 27,749 contigs, BUSCO 6.1.0 `-m transcriptome`, 8 CPUs, ~6 min): C 41.1% (53 Complete, 10 Duplicated), F 25, M 51. `full_table.tsv` has no `Gene Start/End/Strand`; `Sequence` = `contig:start-end`. MetaEuk writes `busco_sequences/*/<gene>.{faa,fna,gff}` (`.fna` = CDS). Headers: `>gene_..|contig:start-end|+`.
- **Discovery** (`discover_tsa.py`): Entrez gave 1,163 masters; 531 covered by a genome (species or tax ID), 134 under 5 MB, 38 without a bulk file, 83 smaller duplicates of a tax ID; lineage check removes Metazoa/Viridiplantae. Result: 377 projects, ~7 GB, all single-part files. NCBI publishes no md5 for TSA files, so the download verifies Content-Length and the gzip stream.
- **Plumbing**: `tsa` group in `helpers.py`, `paths.yaml`, `config.yaml` (`tsa:`), `download_data.smk` (`discover_tsa`, `download_tsa`), `build_unified_manifest.py`; BUSCO mode per group in `generate_metapackage.smk`; `busco_table.py` makes both BUSCO table formats look alike; `aggregate_busco_sequences.py` matches records by coordinates without a strand for transcriptomes; `extract_busco_transcripts.py` writes MetaEuk CDS for TSA; `intron_window.py` skips TSA. Download dry run plans 377 `download_tsa` jobs; generate dry run unchanged (29,426 BUSCO jobs, TSA not in the genome manifest yet).
- **Derep**: `extract_marker_cds` (spliced CDS of Complete + best Duplicated copy per genome; MetaEuk CDS for TSA) and `dereplicate_genomes.py` rewritten for `galah cluster` (skani). pixi env `coverm` replaced by `galah`. Validation on 1,303 genomes (200 multi-genome coverm clusters + 400 singletons): ANI 95 on marker CDS merges too much (562 vs 600 clusters, ARI 0.88); ANI 97 gives 590 clusters, ARI 0.986 (3 coverm clusters split, 12 galah clusters merge 2-3 coverm ones); ANI 98: 613 clusters, ARI 0.988; 99: 689. `ani: 97`, `min_aligned_fraction: 15`. The conda-forge galah 0.4.2 build wants quality-report names without `.fasta`, the weka build with it, so the report lists both. TSA quality penalty is 50 completeness points.
- Tests: 105 pass in the metapackage default env (new `tests/test_tsa.py`).
- Finding: the tree only sees taxonomy-gated per-gene FASTAs, so the 263 unresolved p10k genomes never reach it (see TODO).

## 12. TSA flagging in the tree and unresolved genomes as targets (Oct 30; branch `transcripts`)

- TSA download: three TSA header styles exist (`>ACC`, `>gb|ACC|`, `>gi|n|gb|ACC|`); `download_tsa.py` now parses all (`0b22453`, `4209a6f`); 376 of 377 projects were on disk when this session began, the last (`GDKK`, `gb|` style) was the failing one.
- `source_groups.py`: `source_group` column in `tree_metadata.tsv`; by-source breakdowns in `tree_accuracy` (misplaced tips per source, rule `TSA_EXCESS`) and `tree_diagnostics` (genes per genome per source, rule `TSA_GENES`). Both notebook sections were executed in scratch on `family5` data with the real code (with a fake `tsa` labelling of 60 p10k genomes to exercise the finding).
- Unresolved genomes (decision 4 of Oct 27, previously ineffective): `external.include_unresolved` adds the 263 unresolved metapackage genomes to the external genomes; dry run plans 263 `run_external_busco` jobs. Dry runs need `--rerun-triggers input mtime` to show them.
## 13. OrthoDB v13 in the annotation workflow (Oct 30; branch `annotation`)

- The 403 of Oct 27 came from the wrong URL: the files are in `https://data.orthodb.org/v13/download/odb_data_dump/` (listing with sizes and MD5s). The config's v12 file names and its "OG, gene, sequence" table did not exist; the dump has header-less tables and a plain FASTA (`og_aa_fasta`, header `>gene<TAB>organism`, no OG id) plus `OG2genes` (OG, gene). User chose v13 (BUSCO odb12 uses v12 OG ids, so BUSCO genes must be mapped by sequence).
- New `join-fasta` in `orthodb_tables.py`: sorted 64-bit gene hashes + numpy `searchsorted` in batches; streaming zlib reader (the stdlib gzip reader loses already-inflated data on a truncated file). `subset` and `join-fasta` verified on real data: full `OG2genes` (4.96 GB, MD5 matches the published value) -> 83.7M of 799M lines are `at2759` (6 min, 250 MB RAM); joined with a 200 MB head of the sequence file: 540,145 of 741,563 sequences in 84,363 OGs (2.2 min, 4.6 GB RAM). `diamond makedb` on that: 6 s; 113 of the first 1,000 BUSCO `refseq_db` proteins aligned (max-target 1, e-value 1e-10), each hitting an `at2759` OG.
- `test_subset` flag (`--config test_subset=true`): ranged download (`fetch_file.py --max-bytes`) of the head of the sequence file, everything else whole, own `test_subset/` output folders. Dry runs for download and `local_dir` modes plan correctly (14 jobs).
- Not done: a real Snakemake run (the user runs workflows), gene calling, pilot, marker analysis.

## 14. BUSCO condensing, merge, annotation stages (Oct 30 - Nov 3)

- `run_busco` runs BUSCO in scratch and keeps `full_table.tsv` + condensed `proteins.faa.gz` / `models.gff.gz` / `cds.fna.gz` (~0.2 MB instead of ~340 MB per genome); `busco_run.py` (`BuscoRun`) reads both layouts, all six readers use it; `condense_busco_runs.py` condenses existing results. Verified identical aggregation, window models and marker CDS before/after on a real genome.
- `assign_taxonomy` writes `novelty`; `generate_tree_metadata` no longer re-parses placeholder names. OUTPUT_LAYOUT updated. `plan.md` committed in the nested benchmarking repo (not pushed). 108 stale external BUSCO dirs listed.
- `transcripts` merged into `feature/v2-ncbi-hybrid`; `annotation` rebased on it.
- Annotation workflow: greedy multi-cover marker selector (`select_markers.py`; 39k genomes x 5k candidates, 400 markers in 7 s); candidate OGs per clade from OrthoDB's own tables (level 2759 as a whole has almost no universal OGs: 3 of 1.28 M in half the species, so markers are chosen per clade: e.g. 9,902 OGs present in >= 80% and single-copy in >= 80% of the species of some clade); miniprot placement of reference OGs in a genome writing a BUSCO-compatible run directory (284 of 300 fungal OGs Complete in one fungus, 10 s on 4 threads); QC tables; Snakefile stages; `check_run.py`; skip_phyla (animals, land plants).
- The PBS job the assistant runs in ended (wall time), taking its `/tmp` scratch with it; nothing in git was lost. From now on long jobs are not run in the sandbox: see `RUNBOOK.md`.

## 15. QC notebook, annotator benchmark, metapackage switch (Nov 3; branch `annotation`)

- `annotation_qc` notebook (generated findings, per-marker prevalence, greedy curves incl. the *reachable* genomes), `check_run.py`, `RUNBOOK.md`.
- Annotator benchmark: published annotation as yardstick at the marker genes (truth = DIAMOND of the reference proteins against the published proteome, union of HSPs >= 50% of a reference), own species/genus removed from the references, four tools, intron/exon/CDS comparison, runtime. Real trial on Theileria orientalis (9 Mb, 33 reference markers): miniprot 12/33 (default) vs 20/33 (`-k 5 -M 0`), MetaEuk 14/33, Augustus 30/33 (Cryptosporidium model, 6.6 min) but poor intron precision; the first truth run found only 4 markers because one HSP rarely spans 80% of a distant reference (coverage union of HSPs, threshold 0.5).
- `build_marker_hmms.py` / `export_hmms`: HMMs + gene names for exported OrthoDB markers. Metapackage `marker_source: orthodb` (aggregation, HMMs, intron survey, transcripts; BUSCO still decides genomes) writing to `outputs/orthodb_markers/`.
- Verification of `marker_source`: a full dry run of the default (BUSCO) build gives the same job counts as before the change (66,294 jobs, 39,499 `run_busco`); with `marker_source=orthodb` and a fake export folder the DAG parses, takes the genomes from the OrthoDB QC manifest, writes under `outputs/orthodb_markers/` and stops at `extract_transcripts` for the missing OrthoDB run tables (as it should before the annotation run exists). Not tested end to end on real OrthoDB output.
- Placement cost (miniprot, 4 threads, loaded node): 33 Mb fungus, 1,500 references 61 s / 239 CPU-s / 5 GB; 5,000 references 143 s / 566 CPU-s / 5 GB. So ~0.09 CPU-s per reference plus a per-genome part; the rule's memory and time now scale with genome size and reference count. With ~8,000 references per refset the 21k-genome run is on the order of thousands of CPU-hours (RUNBOOK).

## 16. What the benchmark yardstick really is (Nov 4; discussion)

- Question raised: why is a published annotation ground truth, and why does it contain so many more markers than miniprot? Answer: it is not ground truth. For the trial genome (GCA_003072535.3) the GFF says only `Genbank` / `NCBI annotwriter`; the provenance came from the GenBank record (authors Yam, Bogema, Micallef, Djordjevic, Jenkins) -> PubMed 35890045 (PMC9323827): Funannotate v1.8.9; Augustus, SNAP, GlimmerHMM, GeneMark-ES trained on the Shintoku genome + RNA-seq (DRR118936-9); Exonerate protein alignments (>= 40% identity); Trinity transcripts + ESTs; EvidenceModeler consensus; RATT annotation transfer from Shintoku; manual curation (3,924 genes vs 4,058 in Shintoku).
- Consequences: Augustus is a voter in the yardstick; the authors had same-genus proteins and RNA-seq that the benchmark deliberately withholds; the truth definition (DIAMOND, union of HSPs >= 50% of a reference) admits weak look-alikes (one OG with a bitscore-85 hit where miniprot alone reported nothing); the recall metric never penalises false positives, so a whole-genome predictor wins by construction; P10K-only genome choice means no fungi.
- Written up as TODO B1-B9 (stricter truth, precision, diagnose misses, RNA-seq splice-junction truth, per-genome provenance, fungi via RefSeq/JGI, window-level scoring). Earlier headline numbers ("Augustus 91%") were over-stated and are annotated as such in the annotation README.
- Intron sensitivity/precision defined (MEMORY.md).

## 17. Genome database overview notebook (Nov 4; branch `annotation`)

- Asked for: a summary notebook in the style of the intron survey that outlines the genome database (genomes per clade, average size), run so the results can be inspected. BUSCO and other workflow metrics deferred.
- New: `notebooks/build_genome_database.py` -> `genome_database.ipynb` (same pattern as `build_intron_survey.py`: generated template, `NB_PARAMS`, `save_fig`/`save_table`, executed by `run_notebook.py`), rules `genome_assembly_stats` and `genome_database_notebook` in `generate_metapackage.smk` (also in `rule all`), paths under `generate.genome_database`. Dry run of the notebook target: 2 jobs.
- Genome size is not in any manifest and reading 5.8 TB of FASTA is out of the question, so `scripts/genome_assembly_stats.py` takes it from NCBI Datasets (35,334 GCA/GCF accessions in 36 batches via `--inputfile`, ~4 min, all returned), the JGI portal tables (3,916) and the P10K table (fallback). One genome has no size (Selmo1). Cross-check against BUSCO's own "Total length" for 237 already-processed genomes: identical except one JGI algae genome (0.52). Unit test `tests/test_genome_assembly_stats.py`.
- Notebook sections: composition (source x tax_status, major group), genomes per clade (phylum to genus, full TSV per rank incl. mean/median/sd/min/max size), assembly size (major group, source, phylum boxplots), extremes, sampling depth, taxonomy completeness, contiguity (contig N50, assembly level), summary. Major groups come from a hand-made phylum table (no kingdom column); the 19 named phyla left in "Other eukaryotes" are printed for checking.
- Findings worth knowing: 39,251 genomes; fungi (16,409) and metazoa (14,930) are 80% of the database; 92% of species have a single genome; 782 genomes have no phylum (stramenopiles, alveolates etc., shown as `(no phylum) <class>`); 69 assemblies are < 1 Mb, 18 < 10 kb (single-sequence "Complete Genome" records) and will never pass BUSCO; the Endomyxa box has near-zero width because 60 of 63 are *Plasmodiophora brassicae* isolates.
- Ran it directly with nbconvert (not Snakemake, per the working agreement); outputs in `metapackage_workflow/notebooks/rendered/` (gitignored).

## 17. Annotator benchmark v2: design and truth-source scan (Nov 4; branch `annotation`)

- Design agreed with the user (details in `TODO.md` V1-V6): panel A (truth-rich, heavy tools) + panel B (tree-wide, reference-free), evidence arms E0/E1/E2, truth from held-out RNA-seq junctions, leave-one-out combiners, BUSCO-correlation at the end. GeneMark (and so BRAKER) left out by the user; GPU allowed (Helixer has no protist model).
- `scripts/scan_truth_sources.py` (+ `tests/test_scan_truth_sources.py`): candidates (complete taxonomy, not skip_phyla, not TSA: 18,333 genomes, 723 families, 9.8k species), strain->species roll-up from the NCBI taxdump, ENA portal `tax_tree(species)` RNA-seq counts/platforms/bases (8,639 species, ~35 min with 12 threads, ENA reachable from the sandbox), RefSeq pairing (`gbrs_paired_asm`, exact version), P10K and JGI annotation flags.
- Result: families with a genome whose species has >= 2 short RNA runs of >= 0.5 Gbp (>= 1 Gbp total) 334 of 723 (302 with >= 20 Gbp; 271 with >= 2 studies); long-read RNA 61 (almost all also have short reads); RefSeq-paired 20 (only 96 genomes; the pool is mostly non-RefSeq); any published/curated annotation 396; any truth 472. By phylum: Ascomycota 127/299, Basidiomycota 97/195, Chlorophyta 25/44, Oomycota 6/7, Apicomplexa 6/12, Bacillariophyta 9/22, Ciliophora 14/26, Rhodophyta 11/23. So panel A of 40-80 genomes across phyla is feasible without any curated annotation.
- Caveats: RNA-seq is matched at species level (not necessarily the assembly's strain); library_source TRANSCRIPTOMIC only; RefSeq pairing uses the exact assembly version (116 with version-insensitive matching vs 96).

## 18. Status audit from the latest logs (Nov 6)
- Read the newest Snakemake/cluster logs: phase 1 (TSA included) finished Oct 30; 9,830 BUSCO result dirs, phase 2 not started; `family5` tree subset finished Oct 31; no annotation_workflow run yet. `transcripts` was already merged into `feature/v2-ncbi-hybrid`; `annotation` is 16 commits ahead. Added the "check the latest logs first" rule to `AGENTS.md`.

## 19. Benchmark yardstick: strong truth tier and gene-level precision (Nov 6; branch `annotation`; TODO B1, B2)
- `reference_truth.py`: evidence tiers per marker OG (`strong` = query coverage >= 0.8, subject coverage >= 0.7, bitscore >= 100, reciprocal best hit with nested-OG handling; else `weak` with `weak_reason`); DIAMOND now also reports `slen sstart send`. New columns `tier qcov scov rbh weak_reason`.
- `compare_models.py`: `--truth-tier strong|any` (default strong; error if the truth file has no tier column), `classify_models` (gene precision / locus precision, per predicted gene classes), `--out-per-model`. `gff_models.Model` keeps the placed reference protein (`label`, `og`).
- `rules/benchmark.smk`, `config.yaml` (`benchmark.truth_*`), `collect_benchmark.py` (`per_model.tsv`, `truth_single_strong`), notebook section 2b + finding. 23 tests in `test_benchmark_compare.py` (tiers, RBH, nested OGs, classes, collector); the notebook test runs on synthetic results with the new columns. A dry run of `--config run_benchmark=true test_subset=true` parses all rules.
- Not run on real data yet (needs the batch queue + downloads). The next step is the Theileria trial genome: how many of its 33 OGs stay strong and what the precision of each tool is.

## 20. Benchmark panels and provenance (Nov 6; branch `annotation`; TODO V2, B5)
- `scripts/benchmark_panel.py select`: one genome per family; panel A = 60 families with splittable RNA-seq (best truth tier, then best assembly), panel B = 250 random other families; phylum quotas (`allocate`), seeded hashes, size 5-250 Mb, contig N50 >= 20 kb when known. `provenance`: NCBI Datasets report (BioProject, annotation provider / pipeline, sequencing tech, assembly method), RefSeq twin for RefSeq truth, tolerant of the API's intermittent HTTP 500.
- Rule `benchmark_panel` (run by name), config `benchmark_panel:`. 18 tests. Ran it on the Nov 4 scan: `outputs/benchmark_panel/panel.tsv` (310 genomes), `panel_provenance.tsv`.
- Correction of the Nov 4 scan (section 17/V1): genomes in the list under a RefSeq `GCF_` accession (341 in the scan) were flagged as having no RefSeq annotation; `scan_truth_sources.py` now flags both accession forms (`refseq_accessions`). Families with RefSeq annotation 20 -> 106, with any truth 472 -> 476; panel A now has 13 refseq+rna genomes (was 2).
- B6: `benchmark_genomes.py select --refseq` (RefSeq fungi / protozoa / plant summaries; GCF accession or identical GCA twin) adds 437 RefSeq-annotated genomes incl. 192 ascomycetes and 46 basidiomycetes to the P10K-only 525; rule `bm_refseq_summary`; the checkpoint `benchmark_genomes` takes the summaries. 108 annotation tests pass; a dry run of `run_benchmark=true test_subset=true` plans the new rules.

## 21. RNA-seq intron truth (Nov 6; branch `annotation`; TODO V3, B4)
- `scripts/rnaseq_truth.py`: train / judge split of public RNA-seq runs (ENA, by study > sample > run, seeded, balanced, capped), junctions from SAM CIGARs (unique reads, overhang, intron length) or STAR `SJ.out.tab`, merge per set, truth with splice motif (`GT-AG` ...) and canonical flag, `fastq_files` for ENA links, `JunctionIndex` / `model_junction_support` for scoring.
- `compare_models.py --junctions`: `rna_intron_precision`, `rna_junction_sensitivity` over expressed found loci, and the same for the published models.
- `rules/rnaseq_truth.smk` (rt_plan checkpoint, rt_index, rt_align, rt_set_junctions, rt_truth), config `rnaseq_truth:`, pixi env `rnaseq` (hisat2); `benchmark_panel` is now a checkpoint and the panel carries `genome_path` / `refset`. 141 annotation tests pass; the rt_* DAG was dry-run on a real panel genome and the rt_align shell checked with `bash -n`. Not run: no hisat2 here.

## 22. Marker discovery from predicted genes (Nov 6; branch `annotation`)
- Question from the user: the annotation workflow places OrthoDB reference proteins (candidates from OrthoDB's tables), it does not use predicted genes; the Oct 27 request was to get all genes from the genomes and find high-coverage orthologs. Decision: option B with a bigger discovery set, up to 3 genera per family.
- `benchmark_panel.py discovery` (643 families, 1,083 genomes), `scripts/discover_markers.py` (Augustus proteins, protein -> OG, candidates with presence, single-copy share, family presence and within-family conservation), `rules/discover.smk`, config `discovery:` and `markers.candidate_source`. 35 new tests (158 in the folder pass). The DAG for 1,083 genomes dry-runs (Augustus ~1,170 h requested, DIAMOND unmeasured).
- Not run on real data: no Augustus / DIAMOND timing yet (TODO D3).
- Nov 9: first discovery run on 12 genomes (6 families): works end to end; Augustus 19-133 min per genome (1.2-1.7 min/Mb, peak 2.2 GB; two jobs hit the old limit), DIAMOND 1-5 min against the test database (only the first 300 MB of OrthoDB: 154 species, 920,757 sequences, ~3 % of the file), 56.7 % of 133,963 proteins got an OG (diatoms 28-30 %, ascomycetes 80-85 %). Fixes: candidate table now has every clade's numbers for a chosen OG; Augustus 2.0 min/Mb + 15 min, 4 GB; larger test subset (`test_families` 200 = 365 genomes, every refset clade >= 8 genomes except Rhodophyta, Euglenozoa, Amoebozoa); `disc_augustus` reads the panel with `ancient()` so a new panel does not rerun finished genomes.
- Nov 9 (later): full-database run prepared: `discovery.max_families: 100` (178 genomes), DIAMOND 8 threads / 32 GB / 60 min + 1.2 min per Mb (unmeasured against the full database); DAG of 718 jobs checked. RUNBOOK 3f has the commands and the compute report.

## 23. RNA-seq assessment expanded (Nov 9; branch `annotation`; TODO V3b)
- `rnaseq_truth.py`: `genome_wide_junction_metrics` (precision over all predicted introns, recall over all truth junctions, recall inside predicted genes, by junction depth; `SpanIndex` for the containment test), `truth_report` (train vs judge reproducibility, canonical share, depth bins, agreement with the published annotation) and the `report` command; `JunctionIndex` keeps reads per junction.
- `compare_models.py --junctions` now adds `gw_*` for the tool and `ref_gw_*` for the published annotation next to the marker-locus `rna_*` columns.
- Rules: truth for the benchmark genomes (`rnaseq_truth.genomes`), `rt_report`, `rt_report_all` (`truth_reports.tsv`); `bm_compare` takes the judge truth when `benchmark_rnaseq_truth` is on. Notebook section 2c + finding. 46 new tests; the DAG for the 9 test-subset benchmark genomes dry-runs (55 jobs up to the alignments). Not run on real data (no hisat2 here).

## 24. FastTree sizing, genome numbers, condense fix, BUSCO predictor (Nov 9)
- `tree_workflow`: `build_tree` memory now follows the alignment size (`tree.fasttree_mem_per_aln_mb: 250`, measured ~0.2 GB per MB from the Oct 30 family5 jobs: 936 tips 5.0 GB, 2,259 tips 9.0 GB) and runtime starts at 48 h (queue cap; `fasttree_max_hours`). ~30k tips is ~160 GB, ~39k ~210 GB; time extrapolated 25-40 h. Dry run on the family5 subset checked (12 GB, 48 h for the 2.3k-tip tree).
- Genome numbers: 37,031 complete-taxonomy genomes, 27,300 species, 2,020 species with >= 2 genomes; species-level derep floor ~30k tips. The novelty estimation needs every species, so no cap; planned: a within-species guard in `dereplicate_genomes.py` (not written).
- `condense_run`: a run with no hits at all failed the post-condense check (90 such results); now writes an empty `proteins.faa.gz`. Test added.
- User decision: replace BUSCO's default predictor (miniprot) with the benchmark winner (TODO P1-P3) and rerun everything with it; phase 2 waits. compleasm dropped.
- Species guard written (`apply_species_guard`, `preserve_all_species`, 8 tests); on the August clusters it restores 400 species that had no representative.
- Nov 9 (later): the RNA-seq run sets are now called `evidence` / `judge` (was train / judge: nothing is trained; `evidence` is what a tool may use: training genes, hints). ENA FASTQ over https, `ena_conn` resource for the downloads, `test_max_gbp_set` 6 / `test_max_runs_set` 2 for the test subset; stale plan files removed.
- `singlem.derep.preserve_all_species` set to false for the next run (smaller derep tree; species matched by ANI collapse). Set it back to true for the novelty-estimation tree.
- Nov 9 (evening): first real RNA-seq truth run on the test benchmark genomes (58 jobs, 0 errors after fixing the checkpoint-input bug): truth for 7 genomes; `truth_ok` check added to the report (3 genomes flagged: Trypanosoma = trans-splicing / no published introns, Blepharisma = 15 bp introns, Naegleria = RefSeq vs GenBank sequence names); `benchmark_genomes.py contigs` + `reference_contig_share` guard against such mismatches; alignment resources set from the measured values (4 GB, 4 threads, 20 + 14 min per Gbp).


## 25. assign_taxonomy: deep-node label leak, phylum floor (Nov 10; found while making the Bin Chicken novelty figures)
- Bug: `truncate_by_red` kept EVERY inherited label (down to the species) on a node older than the phylum cutoff, so a target beside a single reference at a deep node was called the same species ("known") as that reference. On the Oct 27 RED tree + Oct 30 taxonomy: 11 Bin Chicken genomes with a parent RED < 0.543 had novelty known/species/genus/family. Now such a node keeps the phylum label only; class..species become placeholders. 4 old tests had put deep REDs on genus-level clades (they encoded the leak); their trees now use RED 0.92-0.94.
- New, off by default: `assign_taxonomy(..., phylum_floor_quantile=q)`. The floor is the q-quantile of the crown RED of well-sampled, clean (>= 95% pure) reference phyla in the same tree (min = 0.402 on 12 phyla; the median cutoff 0.543 is not a boundary: established phyla span 0.40-0.96). Below it the phylum label is dropped (a new phylum); between it and the median cutoff MIXED nodes are named by their majority instead of becoming new phyla. Not wired into the snakefile yet.
- The 20 Oct `tree_metadata.tsv` (novelty column) predates the monotone-RED / MIXED / novelty-per-leaf commits; re-running the current script on the current inputs gives 37-44 Bin Chicken genomes with novelty `phylum` where the Oct 20 table had none.
- Most `phylum` calls are not novelty: 32 of 44 Bin Chicken calls (floor 0.402) join reference lineages whose references have NO phylum label in the database (Cryptophyceae, Bigyra, ...), 11 are deeper than any established phylum but their joining node has support < 0.7, 1 joins a single reference. No lineage passes depth + support + >= 3 references. `bin-chicken-euks/scripts/phylum_candidates.py` writes `data/phylum_candidates.csv`.
- Open: treat a blank database phylum as "unplaced" instead of a placeholder phylum (changes how novelty_of reads placeholders); decide whether `phylum` novelty is reported at all. A sticky MIXED node can be caused by one mislabelled reference (e.g. 1 Oomycota among 1,605 Ascomycota).

## 26. BUSCO predictor head-to-head: stage 0 (Nov 10; branch `annotation`; TODO P1)
- Built the subworkflow of the annotation workflow that decides the BUSCO gene predictor (miniprot / MetaEuk / Augustus) before phase 2: `rules/busco_compare.smk` (checkpoint `bc_panel`, `bc_run`, `bc_collect`, `bc_compare`, ceiling rules, `bc_phase2_sizes`, notebook rule), `scripts/busco_panel.py` (one random genome per family by seeded hash + the 640 Bin Chicken genomes; `--test` = spread-out subset of the same panel), `busco_compare_run.py` (BUSCO in scratch, private writable Augustus config, condensed result, `cost.json`), `busco_compare.py` (tables, agreement, ceiling, cost projection, `decide()`, `report`), `notebooks/build_busco_predictor.py`; config block `busco_compare:`, pixi env `busco`, `--config run_busco_compare=true`. 58 unittest tests on synthetic data and a fake `busco`; the pilot DAG dry-runs (18 genomes x 3 arms = 54 `bc_run`, 58 jobs with notebook).
- Verified on a 9 Mb Theileria genome with BUSCO 6.1.0 (offline lineage): miniprot 72 Complete of 129 (16 with internal stop codons), MetaEuk 58, Augustus 28 with a Cryptosporidium model and 11 with BUSCO's default `fly`; `--augustus --long` was still optimising after 21 min. So BUSCO's own miniprot is not weak on that genome; the "12 of 33" trial figure came from the annotation workflow's placement. Augustus needs a clade-appropriate starting model and a writable config; its protein headers carry no BUSCO id (TODO P1 note for P2).
- Plan corrections: 2,728 families (not 3,122) with N50 >= 20 kb; the 129 markers are the whole lineage; genome sizes make Augustus on the full panel unaffordable and even miniprot costs tens of thousands of CPU-h for phase 2 (3,765 existing jobs: ~1.5k CPU-h); budget left unset until the pilot. Details: `PLAN_busco_predictor.md` section 8.
- Next: the user runs `pixi install --all` and the pilot (RUNBOOK 3h); the agent then projects the cost, asks the batched question (rule, budget, Augustus limit, Bin Chicken size, unresolved P10K, fragmented families) and later executes the notebook for the verdict.
- Nov 10 (later): unannotated ranks and kingdom (code + tests; the user reruns the workflow steps below).
  - `fetch_ncbi_taxonomy.py` adds `kingdom` (kingdom-level group: the NCBI kingdom Fungi / Metazoa / Viridiplantae, else the highest named group under Eukaryota: Sar, Amoebozoa, Metamonada, ...; `kingdom_source`) and `ncbi_lineage` (every named ancestor below Eukaryota incl. clades, `name:rank|...`). `parsed_taxon_string`, `tax_status` and the metapackage are untouched (test: still exactly seven ranks). Datasets gives ancestor IDs under `parents`; their names come from one extra Entrez pass over the distinct ancestor IDs. Full query of the 39,365 genomes via Entrez alone took 5 min (30,098 tax IDs): kingdom source ncbi_kingdom 35,831, ncbi_clade 3,384, ncbi_lineage 150.
  - `prepare_taxonomy` writes `output/taxonomy/lineage_info.tsv` (genome_id, kingdom, kingdom_source, ncbi_lineage; blank for a mapping from before these columns). PhyloRank still gets the seven-rank files.
  - `assign_taxonomy_v5`: (1) `fill_reference_gaps` names blank reference ranks (phylum..genus) at database level, so targets near them are not new there: each maximal clade of references that all lack the rank (and is young enough to be one taxon of it) gets an existing NCBI clade that unites it and is clean (no reference in it has a name at that rank; no `unclassified` / `incertae sedis` buckets), else `<Subclade>_p` when it has one named lower taxon, else a generic `<Parent|kingdom>_p<N>` numbered by the clade's first genome (stable). Outputs `database_gaps.tsv`. (2) `assign_kingdom`: annotation only (no RED cutoff, no placeholder, no novelty): references take their group, targets the group of the references under their nearest ancestor if >= 95% agree, else blank; `kingdom.tsv`, joined into `tree_metadata` (columns kingdom, kingdom_source). (3) `mixed_purity` (config, default null): a clade whose >= 20 references agree at that share keeps the majority label. (4) config `taxonomy.phylum_floor_quantile: 0.0` is now on.
  - Effect on the 637 Bin Chicken representatives (Oct 27 RED tree): phylum-novel 44 -> 20; new at class 89 -> 110, family 194 -> 208, order 68 -> 57. 249 reference clades were named (phylum 20, class 32, order 53, family 87, genus 57; 13 by an existing clade, 200 after a sub-clade, 36 generic). `mixed_purity` 0.99 changed nothing on this tree. Of the 20 remaining phylum calls none is clear: 14 join with support < 0.7, 4 are within 0.03 RED of the floor, 2 join a single reference.
  - To pick this up: rerun `rebuild_taxonomy_mapping` (tree, external genomes) and the metapackage taxonomy query (new columns), then `prepare_taxonomy`, `assign_taxonomy`, `generate_metadata` (and `label_masking`, which does not use the new options yet).

- Nov 10 (evening): confidence for novelty claims (`tree_workflow/scripts/novelty_confidence_lib.py`, 19 tests). A claim = the target genomes with the same placeholder at the rank they are new at; metrics: depth (share of established taxa of that rank whose crown is shallower than the join), support (lower of join and stem), references joined, references inside the lineage (not a clade), best marker occupancy, co-assemblies, relative terminal branch, stability under +-0.03 RED cutoff shifts, band position; tiers high / moderate / low / unsupported with the failed checks listed; logistic model for P(claim true) and P(within one rank). `assign_taxonomy` now returns `stats["explicit"]` (database names before gap filling). Also removed a `harmonise_higher_ranks` call inside `fill_reference_gaps`: with shifted cutoffs it changed a database class name (caught by the reference-name check).
  - Calibration (bin-chicken-euks/scripts/novelty_confidence.py): hide every genome of a random 10-20% of the established taxa at a rank (40 experiments, species..class), re-run, judge the claims for the hidden genomes (true = real novelty >= claimed rank). Result: 17,342 claims, 73% true; family claims only 63% true, order 69%, class 75% (over-calling is common: RED cutoffs are medians); 95% are within one rank. Marker occupancy of the hidden genome is the strongest predictor (>= 0.96: 85% true; < 0.9: ~50%); long terminal branches also over-call. Tier HIGH 94% true (99% within one rank), MODERATE 77%, LOW 68%. Model out-of-fold AUC 0.71, calibrated at the top (0.9-0.97 predicted -> 0.93 observed).
  - Bin Chicken (575 genomes in 404 lineages): median best occupancy 0.36, so 334 of 404 lineages lie outside the training range of the model (hidden reference genomes had occupancy >= 0.6 for 95%); their P(true) is an upper bound. Only 3 class-level lineages reach HIGH; 79 genomes MODERATE.
- Nov 10 (night): novelty calling optimisation and occupancy test (bin-chicken-euks `scripts/optimise_novelty_calling.py`, `occupancy_degradation.py`, `analyse_occupancy_degradation.py`; RUNBOOK step 6). Tuning the RED cutoffs on leave-clade-out experiments (train seeds 100-103, independent test seeds 200-203) barely helps overall (loss 0.815 -> 0.782) and makes family calls worse (exact 39% -> 18%), so the PhyloRank medians stay. The structure that matters is occupancy: hidden genomes with occupancy >= 0.96 are under-called (42%) and tuned cutoffs for them go up (+0.02 for species..family), while those below 0.9 are over-called (33%) and want lower cutoffs (-0.02 genus, -0.08 family, -0.04 class). That is within the reference range; whether it holds at Bin Chicken occupancy (median 0.36) is what the degradation run tests. A reporting rule (report the claimed rank if P(true) >= 0.9, else one rank lower) cuts over-calling from 30% to 15% at thresholds 0.7 but loses exact calls, so the rank is reported as is with its confidence, and "at least one rank below" is the safe wording.

## 27. BUSCO predictor head-to-head: pilot (Nov 10-11; branch `annotation`; TODO P1b)
- The user ran the pilot (`2026-11-10T160153`: 56/56 steps, 2 h 17 min, 18 genomes x 3 arms). 53 of 54 BUSCO runs succeeded; the Augustus run on the Cnidaria genome failed because the config had `Nematostella_vectensis` (the env's model is lowercase): the runner recorded the failure as designed. Fixed, and a test now checks every configured Augustus model against the busco env (my Stage-0 check of the names had silently not run).
- Measured: miniprot 922 CPU-s + 4.4 CPU-s/Mb, MetaEuk 333 + 37, Augustus 213 + 3.5 (17 genomes, up to 657 Mb). BUSCO's Augustus costs ~25x less per Mb than the genome-wide Augustus assumed in the plan; MetaEuk is the expensive predictor. Marker counts (n = 11 reference, 6 Bin Chicken genomes, no verdict): miniprot >= Augustus ~ MetaEuk on the reference genomes, miniprot ahead on the small MAGs. Details in MEMORY.
- Nov 11: the user's answers to the batched question narrowed the test to micro-eukaryotes, protists and fungi (no animals and land plants, i.e. the config's `skip_phyla`; green algae stay), included the families with only fragmented assemblies (`min_contig_n50: 0`) and the 263 unresolved P10K genomes, kept the decision-rule thresholds, and set no fixed compute budget. The panel is now 719 families (51 Gb, max 2.3 Gb) + 903 Bin Chicken genomes = 4,866 BUSCO jobs, ~1.5k CPU-h by the pilot fits (the all-phyla panel would have been ~38k, almost all MetaEuk). Resource requests of `bc_run` refitted to the pilot (about 3x the fits); the phase-2 projection in the notebook is made for the in-scope genomes and, separately, for all genomes. No second pilot: the full panel run follows directly.
- Nov 11: phylum rule back to the PhyloRank median cutoff (`phylum_floor_quantile: null` in `tree_workflow/config.yaml`; the floor code stays, off). Test (bin-chicken-euks `scripts/phylum_threshold.py`): hiding whole established taxa and recording the RED of the node where they join the references gives phyla 0.32-0.59 (median 0.44, SD 0.09, n=16), classes 0.35-0.82 (median 0.58), orders 0.41-0.95 (median 0.74). The crown-based floor (0.402) compared a join with other taxa's crowns (a join is always older than the crown) and found only 44% of hidden phyla; the PhyloRank cutoff (0.543, ~ median + 1 SD of the phylum joins) finds 88% but also calls 35% of hidden classes and 11% of orders phyla, so phylum calls stay low confidence. Bin Chicken: 37 genomes (was 20) are called novel phylum; reported as "low-confidence novel phylum" (not "candidate", which has a formal meaning).

## 28. Annotator benchmark for the DB-annotation decision (Nov 11; branch `annotation-bench`; TODO E1-E8)
- Task (plan `annotation_workflow/PLAN_db_annotation_by_dec2.md`): choose by ~Nov 25 the tool for tier A (fungi + P10K + algae) and the size cap of tier B, from accuracy AND measured cost. State read first: no scored benchmark run existed; the user's BUSCO full-panel run was queued on branch `annotation`, so all work was done in a git worktree (`~/phd/euk-singlem-bench`, branch `annotation-bench`) and nothing was edited in the live checkout (a queued job re-reads the snakefile and rules).
- Built (small commits): `predicted_proteome.py` (CDS of any tool's GFF -> proteins; checked against miniprot's own proteins: 40 of 44 identical to within a codon, the 4 others are frameshift / stop models; Augustus 80 of 80 identical; MetaEuk identical); `rules/benchmark_v2.smk` (`bm_proteome`, `bm_busco` = `busco_compare_run.py --mode proteins`, `bm_scaling`); `benchmark_cost.py` (cost fits, tiers, projection, `max_genome_mb`, `recommend`); `collect_benchmark.py` (`n_refs`, `busco_proteins.tsv`); `score_rna_only.py`; `benchmark_genomes.py select --panel` and `fix-contigs`; judge-only RNA truth with a verdict that needs no published annotation; notebook sections 0b, 5-9 (genome table with the reason each genome is or is not used, cost fits and projection, BUSCO on proteomes, scaling, decision memo); config block entries (`rna_exclude`, `panel_a_*`, `scaling_*`, `decision`); RUNBOOK 3i.
- Findings on the way: Tier A of the plan is a download-group definition (6,674 genomes, 0.388 Tbp), not a taxonomic one (20.4k genomes / 0.95 Tbp); the benchmark's homology tools only place marker references (see MEMORY); the `benchmark_genomes` rule had no `--refseq`; the notebook read the truth reports from the wrong folder; only 20 of 60 panel A genomes have a public GFF + protein file (28-genome list: 10 RefSeq, 5 P10K, 13 without annotation, 849 Mb); the full marker references need the 35 GB OrthoDB sequence file, which is not on disk yet.
- Tests: new `test_predicted_proteome` (5), `test_benchmark_cost` (13), `test_score_rna_only` (1), `test_subsample_fasta` (1); extended `test_benchmark_genomes` (17), `test_benchmark_notebook` (5, executes the notebook on synthetic results incl. the memo), `test_rnaseq_truth`. DAG dry runs: test-subset path 225 jobs in the worktree (102 on the live code), panel A mode 558 jobs (scratch overlay with fake run plans).
- Not done: Helixer (optional, dropped first); the scored runs (user); the memo numbers (need those runs).

## 29. Tree workflow: one tree per external set, rumen-euks added (Nov 19; branch `tree-multiset`, not merged)
- Task: REFACTOR_PLAN session 1. Done in worktree `~/phd/euk-singlem-tree` (the user was running derep from the main checkout).
- `external:` became `external_sets: {bc-euks, rumen-euks}`; every set rule has `{set}`, outputs in `output/<set>/`. BUSCO keeps a `{group}` folder instead
  of a set, so a genome in several sets runs once: the 263 unresolved references and the outgroup are in group `external` with the 640 Bin
  Chicken results (no BUSCO file moves). The taxid manifest and rebuilt taxonomy are shared (`output/taxonomy/`), so all trees have the same
  reference labels and no set re-queries NCBI.
- rumen-euks (1,930 bins of the share from Hongyu): galah 95% ANI on whole genomes (first built before BUSCO, ranked by EukCC; reordered 2026-11-20, see below); same BUSCO QC (>= 20 markers); EukCC completeness, contamination, taxid and lineage joined
  to `tree_metadata.tsv`. The EukCC lineage is NOT a reference label (the bins stay novelty targets; open question to the user).
- `run_external_busco` requests per genome size (30 min + 0.05 min/Mb, 4 GB + 16 MB/Mb, 4 threads), from the 1,622 miniprot runs of the head-to-head
  (2.3 Gb: 39 min, <= 30 GB).
- bc-euks without reruns: `scripts/move_to_external_sets.sh` moves the metadata, aggregation and taxonomy files (mtimes kept) and leaves time-matched
  symlinks at the three paths the annotation workflow reads. Proven in the worktree with symlinks to the real outputs and a copy of
  `.snakemake/metadata`: `--rerun-triggers mtime` and `input mtime` plan the same 1,585 tree jobs as the unchanged code (0 BUSCO / QC / aggregation);
  default triggers rerun 903 BUSCO jobs for a code change from before this branch. Gotcha: Snakemake uses a symlink's own mtime.
- Tests: `tests/test_external_sets.py` (3); the tree suites pass apart from the known cross-env import errors. Trial of the two galah rules on 5 small
  bins + a planted duplicate (4 clusters, the cleaner copy chosen) and a dry run past the checkpoint (4 BUSCO jobs, sized).

### 29b. rumen-euks: BUSCO before galah (2026-11-20)
- User decision: rank by BUSCO marker occupancy, as the metapackage does (its galah reads the checkm2-style report, completeness = complete markers / total,
  contamination 0). Chain: `run_external_busco` on every bin -> `external_busco_candidates_quality_control` (same QC, > 20 markers) ->
  `external_candidates_checkm2_quality_report` -> `galah_genome_info` (bins that passed + occupancy; galah's `completeness-5contamination` formula, genome =
  name without extension) -> `galah_dereplicate` -> the final QC/report/aggregation on the representatives (unchanged). A rep failing QC no longer takes its
  cluster with it. The BUSCO targets no longer wait on a checkpoint. EukCC columns stay metadata only.
- `build_checkm2_quality_report.py` read the short summaries from a fixed `outputs/busco/`, so in tree_workflow every completeness was 0 (bc-euks report).
  It now follows the manifest's own path (test in `tests/test_external_sets.py`). The existing bc-euks report is not regenerated (mtime triggers).
- Tree variants: `derep` only (`tree.derep_modes`).

## 30. Benchmark publication figures and the per-phylum run (Nov 20; branch `benchmark-figures`, merged into `annotation`)
- Figures (plan `phd/BENCHMARK_FIGURES_PLAN.md`): main figure (a design with a schematic phylum tree, major groups, size and contig N50; b accuracy; c cost + projection; d trade-off; e BUSCO on proteomes) and S1-S7, one script and one rule each
  (`figure_benchmark_*.py`, shared `figure_benchmark_lib.py`), colour (`print`) and two-colour (`duotone`), png + pdf, to `figures/benchmark/`. Group colours come from `taxonomy_analysis/taxa/style.py`. Checked on the test subset (9 genomes, 2026-11-19 outputs).
- Hollow dots = a tool found none of the markers (contig names that do not match; Augustus on Bathycoccus), left out of the medians. Intronless genomes (published markers with < 0.1 introns per gene) and `benchmark.rna_exclude` genomes are left out of the intron panels.
- `benchmark_genomes.py select --per-phylum`: highest and lowest contig N50 genome of every phylum (user's idea: tools and intron accuracy across assembly quality; no N50 floor, size not the axis). Trial on the test-subset candidates: 41 genomes, 21 phyla.
  In this mode the RNA-seq truth is judge-set only and skipped for the `panel_a_exclude_phyla`. The `benchmark_genomes` shell and params of the two older modes are unchanged, so no existing output is flagged for a rerun.
- Findings: the test-subset miniprot / BUSCO numbers are small-reference artefacts (58-1,469 references; a tool that places 40-100 proteins cannot reach BUSCO > ~7%); ENA scan: only 13 of the 41 selected genomes have a usable RNA-seq run (17 species are not in the scan).
- Selection with RNA-seq (`select --per-phylum --rna-seq`, on when `benchmark_rnaseq_truth` is): high / low contig N50 among genomes with a usable judge set, asking ENA live (`rnaseq_truth.split_runs`, the `rt_plan` logic); trial 2026-11-20: 28 of 41 genomes have RNA-seq (the old ENA scan said 13: it misses species).
  The first version could pick the same species twice in a phylum (two assemblies of Entamoeba histolytica, Giardia, Plasmodiophora, Perkinsus olseni: no extra taxa, one RNA-seq set); now the two picks are different species (same species taxid or same binomial name = same species; an `sp.` name only equals itself), a different species without RNA-seq being preferred to a same-species one with it. Trial: 41 distinct species.
- NOT run: the per-phylum run (RUNBOOK 3i step 5b), nothing of it has real results. Open: the missing OrthoDB sequence file makes any non-test `run_benchmark` rebuild it (~35 GB).

## 31. Draft metapackage build failed: domain spelling (Nov 26)

- `create_draft_metapackage` (log `2026-11-25T171237`) failed 3 times: every package had 0 sequences "in the target domain", so `diamond
  makedb` got an empty FASTA. `target_domains` was `Eukaryota`, the taxonomy strings are `d__Eukarya`.
- Decision (user): `Eukarya` everywhere. Config changed; SingleM patched by `scripts/patch_singlem_domain.py` (domain spelling, plus condense
  skipping the domain-only bacterial decoys, which gave an IndexError in `singlem pipe`). The 258 built packages (initial and regenerated,
  corrected) had `target_domains` relabelled in `CONTENTS.json` in place, a one-off (the package checksum does not cover the field).
- `benchmarking_workflow_b1`: `--assignment-method diamond` when profiling the draft (no nucleotide SDB).
- Trial (4 genes, 2M read lines of simulated `euk0`): metapackage builds, `singlem pipe` writes a `d__Eukarya` profile. The full build was not run.

## 32. Marker selection removed (Nov 26; branch `excise-orthodb-markers`, from `annotation`)

OrthoDB v13's eukaryote-level OGs are split by kingdom, so OG-based coverage is meaningless; the marker-selection path was cut out.
- Removed: `rules/discover.smk`, `scripts/discover_markers.py`, `select_markers.py`, `build_marker_hmms.py` (+ their tests), rules `orthodb_place`, `place_list`, `select_markers`, `export_markers`, `export_hmms`, `annotation_qc_notebook`, `orthodb_diamond_index`, the `discovery` subcommand of `benchmark_panel.py`, the QC notebook (`build_annotation_qc.py`, template, test, `synthetic_run.py`), config keys `discovery:`, `markers.{candidate_source,target_per_genome,max_markers,alpha,presence_statuses,export_markers,hmm_min_sequences,threads}`, and in `metapackage_workflow` the `marker_source: orthodb` option (`MARKER_*` in `generate_metapackage.smk`, `singlem.orthodb`, the `markers` / `marker_list` filters of `aggregate_busco_sequences.py` and `extract_busco_transcripts.py`).
- Slimmed: `annotation_qc.py` reads only BUSCO (writes `qc/genome_stats.tsv`, `qc/marker_stats_busco.tsv`), `check_run.py`, `rule all`.
- Kept because the annotator benchmark needs them: OrthoDB download / subset / `orthodb_fasta`, `og_stats`, `og_candidates`, `og_references`, `og_refsets` (the reference proteins), `orthodb_place.py` (miniprot wrapper of `bm_miniprot` / `bm_scaling`), `placement_mem_mb` / `placement_hours`.

## 33. Marker-discovery retry escalation (Dec 4)

- Added two retries to marker-discovery rules with explicit memory/runtime resources. Each attempt doubles both resources from the previous attempt; runtime is capped at the aqua queue's 48-hour limit.
- The latest homology-trial log (`marker_discovery/.snakemake/log/2026-12-04T140940.048317.snakemake.log`) showed repeated `homology_mmseqs` failures (`align2clust` died); the user terminated the run at 5/18 completed steps. The retry-enabled run has not yet been tested.
- Documented the policy in `marker_discovery/README.md`; the user can rerun the homology trial to exercise it.


## 34. Homology trial fine level on deigo; memory cap (Dec 7)

- First runs on deigo (OIST) with `phd/machines/oist` (deigo jobs + saion GPU jobs). MMseqs2 20 failed every
  `--cluster-mode 1` setting (Linclust2's `align2clust`); the aqua-side pin to MMseqs2 17 (982da4a) fixed it once the
  `homology` env was reinstalled. A Ctrl-C did not cancel the submitted jobs (profile bug, fixed in phd `3c26b91`), so
  two old jobs clashed with a rerun's and deleted two outputs; rerun recovered them.
- Result (`outputs/homology_trial/summary.tsv`, 15 OrthoDB species, 173,514 labelled genes, 227 USC OGs in OrthoDB):
  no setting is close to OrthoDB. Best USC recovery 76 of 227 (m0_c0.5_id0.0_s7.5, 59,742 groups, pair precision
  0.18, recall 0.48); Plover's own setting (m1_c0.8_id0.0_s4) 33 of 227, precision 0.12, recall 0.36. Connected
  component at coverage 0.5 builds a 24,846-gene cluster (precision 0.002). Fine clusters split cross-eukaryote
  orthologs, which is what the deep level is for; it is off since the giant supercluster on aqua.
- Retry memory capped at 500 GB (`MAX_MEM_MB`): deigo compute nodes have 512 GB.

## 35. Deep level without superclusters (Dec 7, aqua)

- Stage 1 on aqua (log `2026-12-07T142817`): Foldseek with ProstT5 on H100s (`--set-resources homology_foldseek:gpu_type=H100`:
  aqua's `snakemake_mqsub` reads `gpus`/`gpu_type`, not Slurm's `gpu`), 1.5 h / 55 min, ~3.2 GB peak.
- Plover's superclusters (single linkage over Foldseek links, e <= 1e-8, bits >= 200) put 27,580 of 60,229 clusters,
  104,961 of 173,514 proteins (60%) and 35,574 OrthoDB Eukaryota OGs into one component (`_cm1`: 44%). Hubs are long
  multi-domain proteins (665-991 aa, ~1,700-2,000 links). Requiring coverage of both proteins helps but does not fix it
  (>= 0.5: 50%; >= 0.8: 24%). The HMM step inside the giant is quadratic and single-threaded (8 h walltime on Dec 4).
- Replaced (user): `homology_pairs` (Foldseek pairs covering >= min(`pair_coverage`) of both), `homology_hmm` (an HMM per
  paired cluster, searched only against its partners' consensus; `hmm_pairs.sh`, resumable, xargs over 16 cores), and
  `homology_families` writing 8 variants per setting: {linkage, merge} x {foldseek, hmm evidence} x coverage {0.5, 0.8}.
  `merge` = `merge_cores` (cores that are reciprocal best hits and share <= `merge_max_shared_species` species merge,
  rounds until none; then satellites attach to their best core's family). Known limit: a paralog core in disjoint species
  can still merge in a later round (test documents it).
- Trial on 3,000 Foldseek lines: 89 pairs, 92 clusters, HMM build + search 43 s (~1.2 CPU-s per cluster); only 2 of 89
  pairs passed Plover's HMM filter (score > 10, e < 1e-6, one domain covering >= 0.35 of both): the hmm-evidence
  variants may be sparse. Dry run: 15 mmseqs (_cm1) + 2 pairs + 2 hmm + 2 families + evaluate.
- Stage 2 command (marker_discovery/): `~/.pixi/bin/pixi run --frozen snakemake homology_trial --profile
  ~/git/hpc_scripts/snakemake_configs/aqua --use-conda --rerun-triggers mtime`.

## 36. Why OrthoDB's USC OGs are missed; satellites may not add a second copy (Dec 8, aqua)

- Stage 2 scored (summary.tsv, 12-08): merge beat fine and linkage; best `deep_merge_hmm_c0.5` 190 USC groups / 78 of
  227 OrthoDB USC OGs (`_cm1`: 182 / 93). Single linkage: 100 / 45, precision 0.0002.
- Where the 227 went (merge hmm c0.5): 78 recovered, 20 whose largest piece is USC but < 90% of the OG, 77 intact but
  in a multi-copy cluster (~60 old paralog families lumped by the fine level: 3+ OGs, 4+ species multi-copy; ~25 one
  or two stray genes), 52 split by lineage (33 of fine's 73 splits had no Foldseek pair between the two largest pieces).
  The deep step broke 17 (recovered or split -> multi-copy): satellites attached even when adding a second copy.
- Fix: `attach` skips a satellite that shares a species with its best core's family (best scores first);
  `summary.tsv` gains `usc_orthodb_main_piece`. Rerun from the stage-2 inputs (scratch): merge foldseek c0.5
  280 USC / 101 recovered / 122 main piece, precision 0.180 (fine 0.182); `_cm1` 236 / 101 / 112. Foldseek evidence
  now beats HMM (hmm c0.5: 216 / 89): the species check does the filtering the HMM did. Largest family = fine's.
- Not done: splitting the lumped paralog families (gene trees / OrthoFinder, or a stricter recluster of multi-copy
  clusters), now the largest loss.
- OrthoFinder on the trial proteomes for comparison (user, 12-08; goal restated: gene sets that maximise phylogenetic
  resolution, not true orthologs; lumped paralogs may be a useful flag for profiling): `homology_orthofinder`
  (snakefile's settings: dendroblast, -y; 16 threads, 32 GB) and `orthofinder_og` in summary.tsv. OrthoFinder 3.2
  writes the root HOGs as Orthogroups.tsv (no N0.tsv) and OrthoDB's ':' as '_'. Checked on 15 x 300 proteins.

## 37. OrthoFinder beats the Plover-style route; USC copy cap; paralog risk (Dec 9, aqua)

- Trial run 12-08 (log `2026-12-08T164653`, 6 h, no errors; OrthoFinder 16 min, 1.3 GB). Before the cap: OrthoFinder
  337 USC groups / 144 of 227 OrthoDB USC OGs recovered (149 main piece), precision 0.15, OGs intact 0.72; best deep
  (merge foldseek c0.5) 280 / 101 / 122, precision 0.18. OrthoFinder splits only 7 OGs (deep: 46); both lump ~60-70
  (OrthoFinder 3.2's Orthogroups.tsv = root HOGs, splitting only pre-root duplications). Usable in both 99, only
  OrthoFinder 50, only deep 23. Recommended: OrthoFinder as the main route, Plover-style code kept as optional.
- Goal restated (user): gene sets that maximise phylogenetic resolution, not true orthologs; lumped paralogs are a
  useful flag, since paralogs confound profiling.
- USC rule: `usc` moved to the top of config.yaml, with `max_copies: 2` (a trial group passed with 41 Arabidopsis
  copies, as the 10% multi-copy allowance had no cap). Rescored (scratch, summary.tsv not rerun): OrthoDB's own USC
  OGs 227 -> 208; OrthoFinder 301 / 130 / 133; deep merge foldseek 250 / 93 / 107; fine 151 / 73 / 86.
- Paralog risk (`paralog_risk` rule after `orthofinder`, in `all`; scripts/paralog_risk.py, homology_lib.group_risk):
  per USC member, its closest outsider's DIAMOND bits vs its orthologs', as shares of its self bits, from OrthoFinder's
  own Blast files. Trial: 55 of 301 groups have a member whose closest outsider beats its median ortholog; typical
  median ortholog ~0.24 of self, closest outsider ~0.10. Whole-protein scores; the read window needs a simulation
  once windows are chosen. One trial USC member was a 108 aa fragment contained in an 824 aa paralog (no CD-HIT in
  the trial; the real run has it).

## 38. Core-and-assign test; picker per order for all eukaryotes; download rules (Dec 9)

- Core-and-assign on the 15-species trial (8 core + 7 assigned; `--assign` needs MSA trees in the core too, so all
  three runs use `-M msa`): 15 + 27 min = 42 min, 4.6 CPU-h, ~4 GB; the full MSA run 40 min, 4.6 CPU-h. No CPU saving
  at 15 species (assign rebuilds every gene tree). Agreement with the full MSA run: core-core precision 0.80 / recall
  0.72, assigned-core 0.68 / 0.50, assigned-assigned 0.62 / 0.39; 17.8k genes of the assigned species stay unassigned
  (full run 12.9k). OrthoDB USC OGs recovered (of 208): dendroblast 130, full MSA 133, core-and-assign 138
  (precision 0.17, recall 0.48, OGs intact 0.66). MSA trees do not change the clustering much; dendroblast is the route.
- Why 62-64% of OrthoDB's USC OGs are recovered: 70 of 75 misses are whole OGs inside a cluster that also holds
  paralogous OGs (48-54 with > 2 copies in a species); only 8-10 are split. OrthoFinder's root HOGs only split
  pre-root duplications. Not pursued (the paralog_risk table flags these).
- Scope is all eukaryotes, so `pick_species` now groups by order (else class, phylum or the clade below Eukaryota),
  2-5 per order growing with its families, spread over families then genera; groups with no NCBI order (unclassified
  protists) get 5. Proposal: 1,501 species (1,092 OrthoDB, 409 EukProt; Metazoa 529, Fungi 367, plants 157, 657 order
  groups) is now `discovery_species.tsv`. Search estimate ~17k CPU-h; the single OrthoFinder job is unmeasured beyond
  15 species, so `species_scaling/n{50,150,300}.tsv` (every k-th row) go first, each with its own `out_dir`.
- Not done: our own genomes (unclassified protists with BUSCO-tree taxonomy) as candidates (they need proteomes, see
  inputs/README.md); novelty weights beyond the "no order = 5" rule; completeness/contamination filters for MAG-like
  EukProt sets.
- OrthoDB and EukProt downloads are rules (`fetch_orthodb`, `fetch_eukprot`, datacp partition) so deigo fetches its own.

## 39. Outputs to /bucket on deigo (Dec 9, deigo)

- Every job's /flash outputs move to /bucket (same path under /bucket/SzollosiU/joshua-mitchell) when it succeeds and
  are left as links (phd `machines/deigo/to_bucket.sh`, run by the `serpent` profile); `bucket_sweep` in
  config.deigo.yaml moves the rest of `out_dir` (OrthoFinder's search results) in a datacp job after a successful run.
- Tested with a toy workflow through the profile (copy, links read on compute nodes, failed copy fails and retries the
  job, forced rerun overwrites bucket, sweep) and OrthoFinder -op / search / -b on 5 x 150 proteins with
  prepare_search's outputs as links. n50 dry run: 67 jobs.
- A rule that rewrites an undeclared file in place after the sweep needs `rm -f` first (bucket is read-only on
  compute nodes): `search` if it reruns without `prepare_search`.

## 40. n150, taxonomy-blind markers, protist-rich species set, foreign proteins (Dec 10-17, deigo)

- **n150 failures:** "Too many open files" in dendroblast (Slurm copies tmux's soft limit of 1,024; peak need 8,984), fixed
  with `ulimit -n $(ulimit -Hn)`. Then finished: OrthoFinder 6.3 h, 217 GB, search 645 CPU-h, 122,778 orthogroups.
- **`select_markers`:** greedy cover with a target of 100 per species, tree-based species weights, an over-coverage penalty
  and a clade-fill check. n150: 196 markers. Stricter clade fill for large clades lowers protists (85 -> 75 at 80%).
- **Genes in 2-3 species** are not markers (no branching signal) but listed in `private.tsv` (n150: 2,327 in 49 clades,
  not cleaned of contamination). Counting them as markers: 320 markers, protist median 90.
- **`species_scaling/protist_rich.tsv`:** rarest lineages first, <= 45,000 proteins per set; expected ~1,300 CPU-h search,
  ~14 h and ~340 GB for OrthoFinder.
- **Foreign proteins** (`contamination/`): 87,577 of 3.92M in the 212 species. Worst: *Lenisia* 32%, *Ancoracysta* 22%,
  *Fabomonas* 21%, *Pigoraptor* 20%, *Lapot* 18% (*Bodo*). Dropped: *Alexandrium tamarense* EP00970 (two thirds diatom),
  *Sorites* EP00490 (a third dinoflagellate), so Foraminifera have 3 species.
- **Symbiodinium KB8** replaces *Alexandrium*; 10% foreign (*Cafeteria*), 103 of its 105 broad markers left after cleaning.
  *Amphidinium massartii* EP00403 is cleaner (12 foreign proteins, 103 markers) but has 49,756 proteins.
- **Cutoff test:** gene trees of 126 broad markers (175 EukProt species). Nearest reference is the source for 38-53% of
  copies at >= 85% identity without a hit in their own group, against 52% for genuine genes and their own group; 10% at
  50-60%. Weak for copies that also match their own group (12-29%). Not confirmed: *Pigoraptor*, *Mantamonas*-*Fabomonas*.
  The test scripts are not in the repo (deigo /flash `tmp/contam/trees.py`, `near.py`).
- **Our genomes** (`inputs/our_genomes_priority.tsv`, upper limits): protist/algal lineages with >= 4 species 31 -> 34 of 69,
  subgroups 50 -> 61 of 179; 367 have proteins already, 869 need gene prediction. Bin Chicken and unresolved P10K genomes
  are not counted.

## 41. Species screen, swaps, read-level mis-hits, trials list (Dec 17-18, deigo)

- **Screen of 877 candidates** (<= 60,000 proteins, `contamination/check.sh` on all, 7 h on 64 cores): 1.8% of 17.7M
  proteins foreign. Ranked by broad markers left after cleaning, then foreign share, then extra copies; the current
  list was near the best (median 104 broad markers either way). Swaps (user): *Symbiodinium* KB8 -> *Amphidinium
  massartii* EP00403 (103 markers, 0.02% foreign vs 10%), *Ulva* -> *Chloropicon primus* EP00738 (120 vs 107),
  *Vannellida* EP00011 -> *Lingulamoeba* EP01095 (106 vs 102, 1.1% vs 2.3%), *Monocercomonoides* EP00770 -> OrthoDB
  2049356_0 (94 vs 89).
- **Foreign list** is the union of the 212-species run and the screen (84,830 proteins). The screen turned 2,736 calls
  around, as more datasets show which side is contaminated: 1,471 *Capitella* proteins are in its parasite *Ancora*,
  435 *Perkinsela* proteins are shared with its host *Paramoeba*.
- **Mis-hits** (`mis_hits` rule, a report): 50-residue pieces against the 191 n150 markers (1 h, 48 cores). Without
  decoys: paralogs 46 and look-alikes 12 wrong pieces per 100 right ones; prokaryote genera hit 2.4% (> 95% for the
  worst markers). With 379k decoys: 1.7, 1.9, 0%; right pieces 76% -> 72%. Whole-protein paralog risk predicts this
  weakly (rank correlation 0.2-0.38), so read-level mis-hits should become a selection criterion (TODO).
- User: genes with few or no paralogs are the aim; off-target sequences will be added too. For the genome database,
  leave out a species from a marker if it has more than one copy or a removed copy.
- **Trials** listed in `marker_discovery/trials/README.md` (17 tests, scripts copied from scratch), to formalise as
  benchmarks.
