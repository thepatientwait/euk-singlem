# Marker funnel trial

Questions for the marker strategy (PROJECTS.md, "Next metapackage build"):
1. Is OrthoDB's own table as good as our search, for the species it has? (then the covered clades need no search)
2. What does a search of all of OrthoDB (1.28 million OGs) cost per genome?
3. How much is lost when the genome's relatives are missing from OrthoDB (references of its family / class left out)?
4. Does a cheap second pass with more references recover what one reference per OG misses?

15 genomes whose species is in OrthoDB (fungi, algae, protists, Drosophila, Arabidopsis; *Tetrahymena* with genetic code 6). References are
dealt one phylum at a time. The raw miniprot output is kept (`outputs/raw/`); calls are made from it (`call_ogs.py`, also with locus
competition), so changing a threshold never needs another search.

```bash
cd /mnt/hpccs01/work/microbiome/msingle/josh/euk-singlem-marker-funnel/annotation_workflow/marker_trial
pixi run --manifest-path ../../../euk-singlem/annotation_workflow/pixi.toml --frozen \
  snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua --use-conda --keep-going
```

Output: `outputs/summary.tsv`, one row per genome and search.
