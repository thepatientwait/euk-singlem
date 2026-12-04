# PLAN: SingleM fork for eukaryotes (assessment 2026-11-27)

**Status 2026-11-27:** steps 1 and 2 are applied (uncommitted), not yet run. Equal weight
per phylum, phyla with >= 4 mapped genomes for a gene; genomes without a phylum and transcriptomes do not weigh. Steps 3-5 not started.
- Step 1 check: three ciliates, own table (6) vs default (4), against the corrected draft of 2026-11-26: markers found 9 -> 28, 24 -> 64, 18 -> 42 of 129.
  The trial table in section A was run against the September draft (`metapackages/draft.smpkg`); its direction holds, the exact numbers are from that older set.
- Step 2 check on the 2026-11-23 survey, 129 genes: 86 windows move; mean usable over 37 phyla 0.962 -> 0.977, worst 0.825 -> 0.889;
  counted per genome instead it drops 0.986 -> 0.979.
- orfm lacks tables 26-31 and DIAMOND 27-31: `scripts/translation_table.py` maps 26 -> 1 and 27, 28, 29, 31 -> 6.

Line numbers refer to the local checkout `singlem/` (`thepatientwait/singlem`, main). The pipeline env runs a DIFFERENT build (conda,
patched by `patch_singlem_domain.py`), so the fork has to be installed into the env. The fork can spell `Eukarya` itself and drop the patch.

## A. Genetic codes

Genomes by NCBI code (`taxonomy_mapping.tsv` + `nodes.dmp`): 1: 38,462; 12: 988 (yeasts); 6: 119; 10: 28; 26: 19; 4: 5; 31: 4; 28: 2; 29: 1.

Trial (scratch, 2026-11-27): 150 bp reads every 30 bp from the marker CDS of 5 genomes per code, `singlem pipe` against the draft
metapackage (the genomes may be in it, so this isolates translation; no introns, no bacteria, no non-coding reads).

| genomes | table | reads past prefilter | reads giving a window OTU |
|---|---|---|---|
| code 6 | 4 (default) | 2,188 | 567 |
| code 6 | 6 | 3,105 | 1,021 |
| code 10 | 1 / 10 | 4,200 / 4,264 | 1,218 / 1,278 |
| code 1 | 1 / 4 / 6 | 6,144 / 6,149 / 6,147 | 1,787 / 1,789 / 1,798 |
| code 12 | 1 / 12 | 5,857 / 5,860 | 1,662 / 1,664 |

So code 6 loses 44 % of window hits; code 10 is covered by table 4; code 12 does not matter. Running tables 4 and 6 covers nearly all.

### Everything the table touches

| step | where | effect | change |
|---|---|---|---|
| DIAMOND prefilter | `pipe.py:316`, `diamond_spkg_searcher.py` | one `--query-gencode` per run | run once per table, keep the best bitscore per (read, marker), remember the table |
| HMM filter | `pipe_sequence_extractor.py:187` (`orfm -c`) | stops split the ORF | group reads by their table |
| HMM align + window | `pipe_sequence_extractor.py:307` | same | group by table; the window step already works per chunk |
| nucleotide window extraction | `sequence_classes.py` `orfm_nucleotides` | coordinates only | none |
| query assignment (smafa, nucleotide) | `pipe_taxonomy_assigner_by_query.py` | code-independent | none |
| DIAMOND taxonomy assignment | `pipe.py:1450-1459` | one `--query-gencode` | use the read's table |
| renew | `renew.py:161` | sets one table | accept the list |
| protein-space query, `makedb` protein table, translated OTU summary | `sequence_database.py:975`, `summariser.py:322` | standard code only: `X` / `*` | leave (not on the default path) |
| `--no-diamond-prefilter`, pplacer | `pipe.py` `_search`, `_separate_searches` | graftM `--translation_table` | unsupported in the fork |
| supplement | `supplement.py` (prodigal 4/11) | prokaryote only | not used |
| **nucleotide SDB build** | `generate_metapackage.smk` `eukaryotic_transcripts` | default table 4: reference windows of code-6 genomes are lost | pass `--translation-table` per genome (`run_busco.genetic_code`). No fork needed; do before the SDB is built |
| BUSCO on TSA (MetaEuk) | `run_busco.py` | only the miniprot wrapper adds the code (read from the code, not tested) | check TSA ciliates |
| package proteins | `run_busco.py` | fixed 2026-11-20 | check the reruns of RUNBOOK 1b finished |

### Encoding in the metapackage
The code of a read is unknown before it is classified, and DIAMOND translates the query, not the database. So store only the list to try
(`CONTENTS.json`: `translation_tables: [4, 6]`), used when `--translation-table` is not given. A per-taxon code is not needed.
Open: cost (the prefilter runs twice) and false positives on real metagenomes under table 6.

## B. Marker occupancy (from lyrebird)

Lyrebird: the metapackage stores marker counts per species (`metapackage.py:331`); `condense.py:130` uses them as the denominator when
`viral_mode` is set. `singlem pipe` sets it False (`main.py:813`, `:1373`), although `create_final_metapackage` already passes
`--calculate-average-num-genes-per-species`.

To take, with fixes:
1. Count per genome, then average per species. Now it counts sequences per taxonomy string, so a species with n genomes gets about n times
   the count (353 species in the current gene input have >1 genome, max 20). Blank species strings are pooled the same way.
2. Count only markers the reads can recover: window covered and not crossed by an intron (`outputs/singlem/introns/*.genomes.tsv`).
3. Store means for every rank. Lyrebird uses per-taxon counts only at species level; genus EM and higher ranks use one global average.
4. Switch it on from the metapackage in `pipe`, `condense`, `renew`.

## C. Intron-aware windows weighted by phylum

Now: `intron_utils.choose_window` maximises genome-summed coverage with at most 5 % spanning genomes (Ascomycota: 5,988 genomes).
Trial on the full survey of 2026-11-23 (129 genes; usable = window covered and no intron; mean over 37 phyla):

| windows per gene | mean usable | worst phylum | phyla < 0.9 |
|---|---|---|---|
| current | 0.962 | 0.825 | 5 |
| 1, phylum-weighted (86 genes move) | 0.977 | 0.889 | 1 |
| 2, phylum-weighted (greedy) | 0.998 | 0.986 | 0 |

Plan: replace the objective by `argmax mean over phyla of P(covered and not spanned)` (replaces `max_span_fraction` and `score_tolerance`);
report the per-phylum table in `window_intron_summary` and the notebook; snapshot before and after.
Open: minimum genomes per phylum (trial: 4), where genomes without a phylum go (224).
Two windows per gene is NOT free: the prefilter keeps one target per read and marker packages would compete for the same reads
(`diamond_spkg_searcher.py`). Later, if one window is not enough.
Intron calls are miniprot's and are not validated against RNA-seq at the window level.

## Order
1. SDB translation table (snakemake only).
2. Phylum-weighted windows (before the final metapackage: packages, off-target, draft, transcripts and SDB depend on them).
3. Fork: two-table search.
4. Fork: occupancy correction.
5. Acceptance test for 2-4: simulated genomic reads (introns included, held-out genomes) -> recovery and abundance error per phylum.

## Run order for steps 1-2 (dry runs 2026-12-02)
The transcript steps now use the dereplicated representatives (12,508 genomes, 37.5k jobs; was all 21,985 QC genomes, 66k jobs) when
`singlem.derep.enabled` is true, which needs `--configfile config/derep_all_species.yaml` (default is false: without it everything runs on all genomes).
Per-genome jobs must not go through the queue one by one (2026-11-27 run: 18 done in 2.7 h). Snakemake `--groups` was tried: it plans linearly
(~30 ms per genome on a toy) but the real DAG did not finish planning in 34 min (cold cache), so it is not used. Instead:
A. cluster profile, target `outputs/singlem/metapackages/corrected/draft.smpkg`, `--forcerun intron_window` (390 jobs).
B. ONE `mqsub` job (32 cpus) runs the per-genome rules locally: target `outputs/transcripts/corrected/aggregate/transcripts.otu_table.tsv`, `--cores 32`.
C. cluster profile again for `final.smpkg` (SDB, final metapackage).
Target FIRST, `--configfile` LAST: `--forcerun` and `--configfile` swallow every word after them. A dry run on a cold cache takes ~12 min, later ones ~3.

## Marker counts per genome (done 2026-12-02, uncommitted)
`Metapackage.markers_per_genome` in the fork (`singlem/singlem/metapackage.py`, test `singlem/test/test_marker_counts.py`) replaces the per-sequence count: a taxon's
sequences over its number of genomes (largest count in one package). On the 129 packages of `metapackages/corrected/draft.smpkg` (2026-11-26; 11,847 taxa) the old count reached 2,328 for one taxon
(only 129 markers exist) and changed for 400 taxa (mean 122.9 -> 116.7); the new maximum is 129. (`metapackages/draft.smpkg` without `corrected/` is an old
September build with a smaller genome set: do not use it.) Applied to the pipeline env by `scripts/patch_singlem_domain.py` (copies the fork's `metapackage.py`, keeps
`metapackage.py.orig`; rerun the script after every reinstall of the env). Limit: assumes a genome gives a package at most one sequence. Still open for step 4: count only
markers the reads can recover (intron survey), means at every rank, switch the correction on in `pipe` / `condense` / `renew`.



## Result (2026-12-04)
The run of 2026-12-03 built `final.smpkg` with steps 1-2 and the per-genome marker counts: 130/130 steps, no errors. `generate_metapackage.smk` now has ONE rule for the
per-genome work, `transcripts_batch` (100 genomes per job, `scripts/transcripts_batch.py`; replaces extract_transcripts / eukaryotic_transcripts / assign_eukaryotic_taxonomy).
Snakemake `group:` was tried first and its planning did not finish in 20 h; a batch rule must NOT call `checkpoints...get()` in `params` (it fails when the job starts on the
cluster, not in a dry run): the manifest is an input and the batch list is read from it. Planning the 130-job DAG still takes ~30 min (75k metadata reads for the ~23k BUSCO
jobs the QC manifest pulls in), twice per run. Not run on reads yet.

## Translation tables: one table, 6 (decided 2026-12-04, supersedes the two-table plan in section A)
Simulated 150 bp reads against the final metapackage, whole `singlem pipe` runs (windows): ciliates (code 6) table 4 = 97, table 6 = 240; standard code 293 (4) /
296 (6) / 292 (1); Euplotes (code 10) 278 (4) / 271 (6) / 280 (10); 60,000 non-coding fungal-genome reads and 60,000 archaeal reads give identical windows and runtime under
4, 6 and 11. Code 10 loses 2.5% under 6, almost all after the prefilter (reads past the prefilter 2,525 under 6 vs 2,534 under 10), so a tier-2 rerun of the ORF/HMM step
on the prefiltered reads under {4, 10} would bring it back (~+1% windows overall); not built. Not tested: a real diverse metagenome (spurious ORFs from reading TAA/TAG as Gln).
Implemented in the fork: `CONTENTS.json` key `translation_table` (`singlem metapackage --translation-table`), used by `pipe` and `renew` when `--translation-table` is not
given (default table 4 when the metapackage has none). The workflow sets 6 with `scripts/set_metapackage_translation_table.py` (the installed 0.20.2 has no such option);
`final.smpkg` of 2026-12-03 got the key in place. Per-rank marker counts: the fork writes them, `final.smpkg` still has species rows only until create_final_metapackage is rerun.

