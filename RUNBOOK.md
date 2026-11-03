# RUNBOOK: what to run, in order

Everything here is run by you from your login shell (the assistant's sandbox only does dry runs, unit tests and
small trials). Each step says what to expect and what to paste back if something looks wrong.
`P="pixi run snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua --use-conda --keep-going"`.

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
$P -s subworkflows/download_data.smk            # expect 4 jobs: download_tsa GDKK00000000.1, cleanup, manifest, all
$P -s subworkflows/generate_metapackage.smk --rerun-triggers mtime     # ~29k BUSCO jobs + TSA in transcriptome mode
```
Afterwards, check that the TSA genomes are in the manifest: `grep -c /tsa/ outputs/metadata/manifests/genomes_to_process.paths` (expect 377).

## 2. Annotation workflow, test subset (a few genomes per group, ~10-20 min plus ~5 GB of downloads)

```bash
cd annotation_workflow
pixi install --all                                              # once: miniprot, diamond, notebook tools
$P --config test_subset=true
pixi run python scripts/check_run.py --test-subset              # prints a report; paste it back if it says "PROBLEM"
```
The test subset downloads `OG2genes` (4.6 GB) and the first 300 MB of the 35 GB sequence file; it uses 4 genomes per
group (`test_genomes_per_group`) and 60 candidate OGs per clade (`test_per_clade`). Outputs: `outputs/annotation/test_subset/`.

## 3. Annotation workflow, everything

```bash
cd annotation_workflow
$P                                                              # ~40 GB download; placement is one job per genome (21k genomes)
pixi run python scripts/check_run.py
```
Needs phase 2 (step 1) done first: it compares against the BUSCO results. Think about resources before submitting 21k miniprot
jobs: each needs ~4 GB and a few CPU-minutes per 100 reference OGs; `markers.threads`, `refsets` and `per_clade` set the cost.

## 4. Tree workflow (after phase 2)

```bash
cd tree_workflow
$P -n --rerun-triggers input mtime              # dry run first: expect 263 run_external_busco jobs (unresolved genomes)
$P --rerun-triggers mtime                       # raise build_tree memory to ~24 GB in config first
```

## What to paste back
* the output of `check_run.py` (it is short and lists problems);
* for a failed job: the last 30 lines of its `logs/<rule>/...log`.
