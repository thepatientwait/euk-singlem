# annotation_workflow

The annotator benchmark, the BUSCO predictor head-to-head and the BUSCO QC of the genome list. BUSCO runs in `metapackage_workflow`.
The OrthoDB tables are used only to supply the benchmark's reference proteins. The marker selection that was built on them (OG-based
placement, greedy selection, export, `discover.smk`) was dropped: OrthoDB v13's eukaryote-level OGs are split by kingdom, so OG-based
coverage means nothing. A replacement (clustered OrthoDB v12 + EukProt proteomes, miniprot + HMM placement) is to be built fresh.

```bash
cd annotation_workflow
pixi install --all
pixi run snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua --use-conda --keep-going                    # everything
pixi run snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua --use-conda --keep-going --config test_subset=true   # quick check
```

## What it does

1. **Fetch** (`fetch_orthodb_file`, `scripts/fetch_file.py`): the OrthoDB **v13** data dump files listed in
   `config/config.yaml` (`odb13v0_*`, MD5-checked, resumable, atomic, retried, at most `orthodb_conn` at a time).
   The files are in `https://data.orthodb.org/v13/download/odb_data_dump/` (the directory above, `.../download`, answers 403).
   Set `orthodb.local_dir` to use a copy you downloaded yourself (nothing is fetched; the files are linked).
2. **Eukaryote subset** (`orthodb_subset`): `OGs` and `OG2genes` reduced to the OGs of `level_taxid` (2759, ids `<n>at2759`).
3. **Sequences** (`orthodb_fasta`, `orthodb_tables.py join-fasta`): `og_aa_fasta` (35 GB, header `>gene<TAB>organism`, no OG id)
   is joined with the subset `OG2genes` into `>gene|og` records of the eukaryote OGs.

Memory of step 3: about 12 bytes per eukaryote gene (sorted 64-bit gene hashes + OG index), so a few GB; `mem_mb` is 24000.

## The pipeline (rules/annotate.smk)

1. **genome_list** (`build_genome_list.py`): every genome of the metapackage (fungi, algae, p10k, ncbi, tsa) and the tree's own genomes
   (`external`, tree-only), minus animal/plant phyla (`skip_phyla`). Each genome gets a **refset** (clade group) from its phylum.
2. **og_stats / og_candidates** (`og_candidates.py`): for each OG, in how many species of each clade (`config/clades.tsv`) it occurs and
   how often single-copy. Whole Eukaryota has almost no universal OG (3 of 1.28 M in half the species), so candidates are **widespread
   and single-copy within a clade** (>= `min_presence` and `min_single` of the clade's species, best `per_clade` per clade).
3. **og_references / og_refsets**: 2 reference proteins per candidate OG and clade; the references of a refset's clades are what the benchmark
   searches a genome of that refset with (so a fungus is not searched for Euglenozoa-specific markers).
4. **annotation_qc** (`annotation_qc.py`): BUSCO counts per genome of the list (`qc/genome_stats.tsv`) and per marker (`qc/marker_stats_busco.tsv`).

`python scripts/check_run.py [--test-subset]` prints a report of a finished run and exits non-zero if something is wrong.

## Annotator benchmark (`--config run_benchmark=true`, rules/benchmark.smk)

> **Read the numbers as agreement with a published annotation, not accuracy.** A published annotation is another pipeline's output (for
> the trial genome a Funannotate/EvidenceModeler consensus of four ab initio predictors, RNA-seq and protein evidence, curated by hand),
> often with closer evidence than the tools under test, and one of the tools (Augustus) may be among its inputs. Known weaknesses of this
> first version, and the planned fixes, are the section "Annotator benchmark: make the yardstick defensible" (B1-B9) in the root `TODO.md`.

Which annotator recovers the most marker genes, with the right exons? Genomes with a **published annotation** (P10K metadata: GFF + protein
URLs, or a RefSeq annotation: fungi, green algae and more protists; `benchmark.genomes_per_refset` per refset, size limits in the config) are annotated by `miniprot` (the pipeline's placement),
`miniprot_sensitive` (`-k 5 -M 0`), `metaeuk` and `augustus` (ab initio with the closest species model, `benchmark.augustus_species`).
The homology-based tools get the same reference proteins with the **genome's own species and genus removed** (otherwise a published
genome finds its own proteins). Truth = the marker OGs that the published proteome contains (`reference_truth.py`: DIAMOND of the references
against it, union of HSPs >= `truth_min_coverage` of a reference protein; each OG gets an evidence tier, `strong` = full-length reciprocal best hit,
and `benchmark.truth_tier: strong` scores only those). `compare_models.py` then matches each predicted model to the
reference gene (same strand, >= `min_overlap` of the reference CDS) and scores introns (sensitivity, precision, same count), internal
exons and CDS overlap, and says where every predicted gene sits in the published annotation (gene precision, locus precision, `per_model.tsv`); `runtime.tsv` has seconds and peak memory (Snakemake `benchmark:`). The notebook
`notebooks/annotator_benchmark.ipynb` shows recall per genome and clade, structure, which markers only one tool finds, and the cost, with
generated key findings. First real trial (one Theileria genome, 9 Mb; 33 reference markers; BUSCO refseq proteins as evidence, 6 per OG):
recall miniprot 36%, miniprot_sensitive 61%, metaeuk 42%, augustus 91%; intron sensitivity 0.52 / 0.47 / 0.07 / 0.32 (Augustus used the
Cryptosporidium model); time 15 s / 40 s / 8 s / 6.6 min. One genome says little, but it already shows that the default miniprot setting
misses many markers and that recall alone hides structure quality.

### RNA-seq intron truth (`rules/rnaseq_truth.smk`, `scripts/rnaseq_truth.py`)

For each benchmark genome, public RNA-seq of its species is split by study (else sample, else run) into an *evidence* set (what a tool may use as evidence) and a *judge* set; the
judge reads are aligned (HISAT2), reduced to splice junctions, and the junctions with enough uniquely mapped reads are the truth. Scoring (`compare_models.py --junctions`,
switch `benchmark.rnaseq_truth` / `--config benchmark_rnaseq_truth=true`): **marker loci** (`rna_*`: introns of the found loci) and **genome-wide** (`gw_*`, and `ref_gw_*` for the published
annotation): intron precision over all predicted introns, junction recall over all truth junctions, recall inside predicted genes (the fair sensitivity), and that recall by junction
depth. `rt_report` rates the truth itself: size, depth, splice motifs, **reproducibility** (evidence junctions confirmed by the judge runs) and agreement with the published annotation.

### Benchmark v2 for the DB-annotation decision (RUNBOOK 3i)

Four more things per tool, to choose the tool for tier A (fungi, P10K protists, algae) and the genome-size cap of tier B: **cost per Mb** (CPU seconds and peak memory from the `benchmark:` files, fitted `a + b x Mb`, projected to the database with
`genome_assembly_stats.tsv`), **BUSCO in protein mode** on the proteome each tool predicted (`bm_proteome` -> `bm_busco`; reference-free; the published proteome is the ceiling), **RNA-seq scoring for genomes with no published annotation**
(panel A mode, `--config benchmark_panel_a=true`: 28 genomes, small first, spread over the phyla), and a **decision memo** (notebook section 8: tool x clade group, `benchmark_cost.recommend`, CPU-hours per tier, proposed `max_genome_mb`).
Genomes whose RNA-seq truth cannot judge introns are listed in `benchmark.rna_exclude` (nothing is aligned for them) or fail the checks of `rt_report`; the notebook's section 0b lists every genome with what it is used for. Caveat to keep in mind: miniprot and MetaEuk
are given the marker references of the refset (hundreds to thousands of proteins), so they annotate the marker genes, not the genome; Augustus is the only genome-wide tool of the four. Section 7 of the notebook (`bm_scaling`) measures how their cost grows with the number of reference proteins.

## BUSCO predictor head-to-head (`--config run_busco_compare=true`, rules/busco_compare.smk)

Which gene predictor should BUSCO use for the ~29k genomes still to run: miniprot (BUSCO 6's default), MetaEuk or Augustus? Not the annotator benchmark: this is a direct BUSCO test, decided before phase 2 so
that nothing has to be rerun. **Panel**: one random genome per family (seeded hash; `busco_panel.py`) plus the Bin Chicken genomes; **arms**: BUSCO 6.1.0 `--miniprot` / `--metaeuk` / `--augustus` (Augustus with the
closest species model per clade, `busco_compare.augustus_species`), same lineage and options; **metrics**: complete single-copy markers, pass rates at 20 and 40, Duplicated share, per-marker occupancy, agreement between
predictors (same locus, similar protein), cost (wall, CPU, peak memory, projected for phase 2), and a ceiling (BUSCO on the published proteome of genomes that have one); **decision rule**: `busco_compare.decide()`,
thresholds in the config block `decision:`, proposed in the plan and confirmed by the user before the full run. Commands and expectations: `../RUNBOOK.md` step 3h; the executed notebook with its tables and figures is
`notebooks/rendered/busco_predictor/`. Pilot: `serpent outputs/annotation/busco_compare/test_subset/summary.tsv --config test_subset=true run_busco_compare=true busco_retries=1`.
Results of stage 0 (what was verified, what differed from the plan): section 8 of `PLAN_busco_predictor.md`.

## Test subset

`--config test_subset=true` (or `test_subset: true` in the config) runs the same rules on a small input: the small tables and
`OG2genes` (4.6 GB) whole, but only the first `test_subset_fasta_head_mb` (300) MB of the sequence file, by an HTTP range request
(`fetch_orthodb_sequence_head`; with `local_dir`: `head -c`). The head holds ~1,200 organisms (~1,100 eukaryotes), so the joined
FASTA and the index contain only those organisms' genes. Its outputs live in `.../test_subset/` and the truncated file is read with
`--allow-truncated`, so a later full run is unaffected. The exit summary says when the test subset was used.

## Things to know

* **BUSCO ids are not OrthoDB v13 ids.** `eukaryota_odb12` uses OrthoDB v12 OG ids, and OG ids are not stable between releases
  (the dump's README says so). Map the 129 BUSCO genes onto v13 OGs by sequence (DIAMOND of the lineage's `refseq_db.faa` against
  the index), not by id. A v12 dump (`odb12v2_*`, same directory layout under `/v12/`) exists if id-level matching is ever needed.
* `OG2genes` has no level column; the level comes from the OG id suffix. A gene in several OGs of the level keeps the first.
* All tables are header-less. Column meanings are in `config/config.yaml`.

## Tests

`python -m unittest discover -s tests` in a Python with `numpy` and `pyyaml` (the pixi default env has them).
