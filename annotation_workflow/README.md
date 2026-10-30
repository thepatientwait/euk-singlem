# annotation_workflow

Gene families (orthologous groups, OGs) beyond the 129 BUSCO genes, to test a marker set of our own. BUSCO stays in
`metapackage_workflow`; this workflow adds the OG route. Status: the OrthoDB download, eukaryote subset and DIAMOND index are
implemented; gene calling, the pilot and the marker analysis are not (see the root `TODO.md`).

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
4. **Index** (`orthodb_diamond_index`): a DIAMOND database of those sequences; a hit names the gene and its OG.

Memory of step 3: about 12 bytes per eukaryote gene (sorted 64-bit gene hashes + OG index), so a few GB; `mem_mb` is 24000.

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
