# Marker discovery

**Current route (user, 2026-12-07): Plover-style homology clustering (`rules/homology.smk`, so far only the trial
target `homology_trial`), not OrthoFinder.** The OrthoFinder clustering (`all`) and the OrthoDB mapping (`map_all`)
below are kept but not used.

Clusters the proteomes of species spread over the eukaryote tree with OrthoFinder 3 (full mode: gene trees, species
tree and hierarchical orthogroups, HOGs). Markers are then chosen per clade from the HOGs (not built yet), and placed
in our genomes with miniprot + an HMM check.

Why not OrthoDB OGs: OrthoDB v13's eukaryote-level OGs are split by kingdom (yeast and human share 0 of 1,436
reciprocal best hits in an OG). v12 is joined, but its species set is thin in rare protist lineages, so EukProt v3
fills those (euk-singlem `MEMORY.md`, 2026-11-26).

## Steps

| Rule | What | Jobs |
|---|---|---|
| `pick_species` | proposal: 2-5 species per phylum (class/order/clade where NCBI has no phylum), one unused class first, then one unused order, best proteome first | 1 |
| `orthodb_proteomes` | the picked OrthoDB v12 organisms, one pass over `odb12v2_og_aa_fasta.gz` | 1 |
| `eukprot_proteome` | one EukProt set, CD-HIT 95% (isoforms, fragments) | 129 |
| `prepare_search` | `orthofinder -op`: DIAMOND databases + the all-vs-all command list | 1 |
| `search` | one query species against all databases (OrthoFinder's commands, `-p` raised to `search.threads`) | 297 |
| `orthofinder` | `orthofinder -b ... -M <tree_method> -y`: orthogroups, gene trees, species tree, HOGs | 1 |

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

`outputs/orthofinder/Results_discovery/`: `Orthogroups/`, `Phylogenetic_Hierarchical_Orthogroups/N*.tsv` (one file per
species-tree node), `Species_Tree/SpeciesTree_rooted_node_labels.txt`, `Resolved_Gene_Trees/`.
