#!/usr/bin/env bash
# One-off (2026-11): move the single-set external outputs to the per-set layout (output/bc-euks/, shared output/taxonomy/).
# mv keeps every time stamp, so `--rerun-triggers mtime` plans no rerun. The BUSCO results (output/external/busco/) stay put.
# Run from tree_workflow/ once, with no tree or annotation run going.
set -euo pipefail

test -d output/external/metadata -a ! -L output/external/metadata
test ! -e output/bc-euks

mkdir output/bc-euks
mv output/external/metadata/taxid_manifest.tsv output/external/metadata/taxonomy_mapping_rebuilt.tsv output/taxonomy/
mv output/external/metadata/.busco_lineage_eukaryota_odb12.ready output/external/busco/
mv output/external/metadata output/external/singlem_input output/external/singlem_genome_input output/bc-euks/

# the checkpoint's marker lists absolute paths of the folder just moved; nothing reads them, but keep them true (and the time stamp)
proteins=output/bc-euks/singlem_genome_input/genome_protein_files.txt
sed -i.bak 's#/output/external/singlem_genome_input/#/output/bc-euks/singlem_genome_input/#' "$proteins"
touch -r "$proteins.bak" "$proteins"
rm "$proteins.bak"

# the annotation workflow reads three of these files at their old paths: symlinks there, with the files' own time stamps
# (Snakemake reads a symlink's own time, so a fresh link would look newer and rerun the BUSCO head-to-head panel)
mkdir output/external/metadata
for moved in bc-euks/metadata/external_genomes.tsv bc-euks/metadata/busco_quality_control_results.tsv taxonomy/taxonomy_mapping_rebuilt.tsv; do
    link="output/external/metadata/$(basename "$moved")"
    ln -s "../../$moved" "$link"
    touch -h -r "output/$moved" "$link"
done
echo "moved; check with: serpent output/bc-euks/published_to.txt -n --rerun-triggers mtime"
