#!/bin/bash
# One-off: move the genome data (download, BUSCO, QC, derep) from metapackage_workflow/ to annotation_workflow/,
# the data root of annotation-main since the workflow split (branch refactor-annotation).
#
#   bash annotation_workflow/scripts/move_genome_data.sh            # print what would happen
#   bash annotation_workflow/scripts/move_genome_data.sh --apply    # do it
#
# Run from the repo root, with NO metapackage, annotation or tree job running or queued. Everything is `mv` on one file
# system, so it is instant and keeps every mtime: with --rerun-triggers mtime nothing reruns. The manifests hold paths relative
# to the data root (outputs/busco/..., outputs/genomes/...), so they stay valid as they are. Tables that hold ABSOLUTE genome
# paths (annotation genome lists and panels, tree external metadata) are rewritten in place with their mtime kept.
set -euo pipefail

APPLY=false
[ "${1:-}" = "--apply" ] && APPLY=true

M=metapackage_workflow
A=annotation_workflow
[ -d $M/outputs ] && [ -d $A ] || { echo "run from the euk-singlem repo root"; exit 1; }

run() {
    echo "+ $*"
    if $APPLY; then "$@"; fi
}

# move one path; never overwrite (a second run skips what is already moved)
move() {
    local source=$1 target=$2
    if [ ! -e "$source" ] && [ ! -L "$source" ]; then echo "  (skip, not there: $source)"; return; fi
    if [ -e "$target" ]; then echo "STOP: $target exists already"; exit 1; fi
    run mkdir -p "$(dirname "$target")"
    run mv "$source" "$target"
}

# directories
# -----------
run mkdir -p $A/outputs/metadata/qc $A/outputs/metadata/reports
for d in genomes busco derep; do move $M/outputs/$d $A/outputs/$d; done
for d in source manifests taxonomy; do move $M/outputs/metadata/$d $A/outputs/metadata/$d; done
move $M/busco_downloads $A/busco_downloads
move $M/config/secrets.yaml $A/config/secrets.yaml

# single files (the rest of metadata/qc and metadata/reports is the metapackage's own)
# ------------
for f in $M/outputs/metadata/.busco_lineage_*.ready; do move "$f" $A/outputs/metadata/$(basename "$f"); done
for f in busco_quality_control_results.tsv checkm2_quality_report.tsv busco_quality_control_dereplicated.tsv \
         genome_clusters.tsv genome_clusters.galah.tsv genome_clusters.species_added.tsv dereplicated_genome_representatives.txt; do
    move $M/outputs/metadata/qc/$f $A/outputs/metadata/qc/$f
done
for f in $M/outputs/metadata/reports/{download_summary.tsv,cleanup_failed_genomes.done,failed_genome_cleanup_report.tsv,deleted_orphan_genomes.tsv} \
         $M/outputs/metadata/reports/jgi_*.tsv; do
    move "$f" $A/outputs/metadata/reports/$(basename "$f")
done

# absolute genome paths in tables (every spelling of the repo path), mtime kept
# -----------------------------------------------------------------------------
OLD_PATTERN='/metapackage_workflow/outputs/genomes/'
NEW_PATTERN='/annotation_workflow/outputs/genomes/'
# tree tables are in output/<set>/metadata/ and output/taxonomy/; -type f skips the symlinks left in output/external/metadata/
# (sed -i on a link would replace it with a file)
tables=$(find $A/outputs/annotation $A/outputs/benchmark_panel tree_workflow/output/*/metadata tree_workflow/output/taxonomy \
             -maxdepth 3 -type f -name '*.tsv' -size -500M -exec grep -l "$OLD_PATTERN" {} + 2>/dev/null || true)
for table in $tables; do
    echo "+ rewrite genome paths in $table (mtime kept)"
    if $APPLY; then
        mtime=$(stat -c %Y "$table")
        sed -i "s#$OLD_PATTERN#$NEW_PATTERN#g" "$table"
        touch -d "@$mtime" "$table"
    fi
done

$APPLY || echo "dry run only; rerun with --apply"
