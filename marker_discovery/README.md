# Marker discovery

**Current route (2026-12-17): OrthoFinder on a protist-rich species set, then a taxonomy-blind marker choice (target
`all`).** The homology trial (`rules/homology.smk`, target `homology_trial`) and the OrthoDB mapping (`map_all`) below
are kept but not used.

Clusters the proteomes of species spread over the eukaryote tree with OrthoFinder 3 and picks near-single-copy
orthogroups as markers: broad ones first, then smaller ones where species are still short. The workflow ends at the
marker list; our own genomes and the profiler's marker package are not part of it yet.

Why not OrthoDB OGs: OrthoDB v13's eukaryote-level OGs are split by kingdom (yeast and human share 0 of 1,436
reciprocal best hits in an OG). v12 is joined, but its species set is thin in rare protist lineages, so EukProt v3
fills those (euk-singlem `MEMORY.md`, 2026-11-26).

## Steps

| Step | What | Jobs (212 species) |
|---|---|---|
| species table | `species_scaling/protist_rich.tsv` (by hand, rarest lineages first); `pick_species` writes other proposals | - |
| `contamination/check.sh` | by hand, once per species table: proteins that belong to another group (contamination, sample mix-ups, recent gene transfer), from a DIAMOND search against EukProt, OrthoDB's protists and one prokaryote per genus | 1 |
| `fetch_orthodb`, `fetch_eukprot` | the public inputs, checked against their md5 | 7 |
| `orthodb_proteomes` | the OrthoDB v12 organisms, one pass over `odb12v2_og_aa_fasta.gz`, without the foreign proteins | 1 |
| `eukprot_proteome` | one EukProt set without the foreign proteins, then CD-HIT 95% (isoforms, fragments) | 173 |
| `prepare_search` | `orthofinder -op`: DIAMOND databases + the all-vs-all command list | 1 |
| `search` | one query species against all databases (OrthoFinder's commands, `-p` raised to `search.threads`) | 212 |
| `orthofinder` | `orthofinder -b ... -M dendroblast -y`: orthogroups, gene trees, species tree, HOGs | 1 |
| `paralog_risk` | per near-single-copy orthogroup, the share of members that a gene outside it hits better than their median ortholog does (from the same search) | 1 |
| `foreign_copies` | the closest clustered protein of each foreign protein that was left out | 1 |
| `select_markers` | the marker set, and a side list of genes private to clades of 2-3 species | 1 |
| `mis_hits` | a report: read-sized pieces of other genes that would be taken for a marker, with and without decoys | 1 |
| `onsuccess` (deigo) | moves the rest of `out_dir` to /bucket; declared outputs already moved job by job | - |

### Foreign proteins

A protein is foreign if its best hit is in another group at >= 70% identity with >= 1.15 times the bits of its best hit
in its own group (`contamination/foreign_proteins.py`: the exceptions, and how the cutoff was tested with gene trees).
They go out before the search: left in, they make single-copy genes look multi-copy, pull the species tree towards the
source and look like private genes. *Alexandrium tamarense* (EP00970, two thirds diatom) and *Sorites* (EP00490, a third
dinoflagellate) were taken off the species table. The list only covers the species in `contamination/summary.tsv`.

### Marker choice (`markers` in config.yaml, `scripts/marker_lib.py`)

1. Filter: >= 4 species, one copy in >= 90% of them, > 2 copies in <= 5%, paralog risk < 0.25, and in >= 50% of its clade
   in OrthoFinder's species tree.
2. Greedy cover: next comes the group that helps the most species still short of 100 markers. Close relatives share
   weight and species that have enough count against a group, so well-sampled clades are not over-covered.
3. Two groups that are confused with each other are not both markers.
4. The foreign proteins are counted again (one extra copy per species, in the family of their closest clustered protein):
   a real transfer is a second copy in the genome. A family that is then no longer single-copy is not a marker. n150:
   catches 14 of the 19 families in >= 75 species that looked single-copy only because proteins were left out.
5. Genes in every species of a 2-3 species clade and nowhere else go to `private.tsv`: they carry no branching signal
   (fewer than 4 tips), but can show that the clade is there.

`pick_species` is not part of `all`: the run reads `discovery_species.tsv` (copied from
`outputs/species/discovery_species.proposed.tsv`), so species can be added or removed by hand.

## Mapping (rules/mapping.smk, target `map_all`)

OrthoDB v12 OGs at its eukaryote clade levels are the backbone; extra proteomes are mapped onto them.

| Rule | What | Jobs |
|---|---|---|
| `extra_proteomes` | proposal: EukProt sets of species OrthoDB lacks + our genomes with an NCBI annotation (`inputs/`), each with the OrthoDB levels it falls under | 1 |
| `extra_eukprot` / `extra_ncbi` | the proteome, CD-HIT 95% | 673 / 150 |
| `mapping_references` | up to 3 OrthoDB genes per OG (spread over phyla) at Eukaryota and every level an extra proteome falls under; headers carry the gene's OGs (`>gene|level:og,...`) | 1 |
| `mapping_db` | DIAMOND database | 1 |
| `map_proteome` | DIAMOND `--more-sensitive`, top 50 hits per protein | 823 |
| `assign_ogs` | at each of the species' levels, the OG of the best hit that has one at that level | 823 |
| `mapped_copies` | copies per (proteome, level, OG) | 1 |

The run reads `extra_proteomes.tsv` (copied from `outputs/species/extra_proteomes.proposed.tsv`). Still to add:
JGI gene models, TSA transcriptomes (ORF calling) and P10K's own assemblies (GWH refused connections from aqua on
2026-11-27).

## Run

```bash
cd marker_discovery
pixi install --all
# the marker set (deigo, 2026-12-17; `serpent` = snakemake with the machines/oist profile and --use-conda):
serpent all --configfile config.yaml config.deigo.yaml --config species_table=species_scaling/protist_rich.tsv \
    out_dir=/flash/SzollosiU/joshua-mitchell/euk-singlem/marker_discovery/outputs_protist_rich
# aqua, the older targets:
# proposal (only if the inputs change):
pixi run --frozen snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua --use-conda outputs/species/discovery_species.proposed.tsv
# the clustering:
pixi run --frozen snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua --use-conda --keep-going
# the mapping:
pixi run --frozen snakemake --profile ~/git/hpc_scripts/snakemake_configs/aqua --use-conda --keep-going map_all
```

Rules with explicit memory and runtime requests retry twice. Each retry doubles both requests from the previous
attempt; runtime is capped at the aqua queue limit of 48 hours.

Tests: `pixi run python -m unittest discover -s tests`.

## Cost (measured 2026-11-26)

- Search: 3,475 CPU-s for 10 EukProt proteomes (214,299 proteins) = 7.6e-8 CPU-s per protein pair. For the 297
  species (~6M proteins after CD-HIT) about 800 CPU-h, spread over 297 jobs.
- Gene trees (10 species): msa 12,991 CPU-s, dendroblast 344 CPU-s (`config.yaml`, `orthofinder.tree_method`).

## Outputs

`outputs/markers/`: `markers.tsv` (the set, in the order picked), `coverage.tsv` (markers per species), `private.tsv`,
`paralog_risk.tsv`.

`outputs/orthofinder/Results_discovery/`: `Orthogroups/`, `Phylogenetic_Hierarchical_Orthogroups/N*.tsv` (one file per
species-tree node), `Species_Tree/SpeciesTree_rooted_node_labels.txt`, `Resolved_Gene_Trees/`.
