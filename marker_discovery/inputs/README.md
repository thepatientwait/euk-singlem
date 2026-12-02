# Inputs made outside the workflow

`our_genomes_priority.tsv` (2026-11-26): our genomes (annotation_workflow `genomes.tsv`) of species with no
OrthoDB v12 or EukProt proteome, keeping all non-fungal species and fungi in orders with no proteome (one genome per
species). `reason`: `new_order` (order has no OrthoDB/EukProt proteome) or `protist_density`. `status`: where proteins
can come from: `ncbi_annotated` (NCBI `datasets summary genome` reports >= 1,000 protein-coding genes for the
assembly or another version of it), `jgi_portal` (JGI gene models, see `outputs/species/jgi_priority_proteins.tsv`),
`tsa_transcriptome`, `ncbi_unannotated` / `ncbi_few_genes` (needs gene prediction).
