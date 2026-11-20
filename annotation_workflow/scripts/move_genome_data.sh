#!/bin/bash
# One-off: move the genome data (download, BUSCO, QC, derep) from metapackage_workflow/ and the external genome sets' data (BUSCO,
# QC, galah, taxonomy, aggregation) from tree_workflow/output/ to annotation_workflow/, the data root of annotation-main since the
# workflow split (branch refactor-annotation).
#
#   bash annotation_workflow/scripts/move_genome_data.sh            # print what would happen
#   bash annotation_workflow/scripts/move_genome_data.sh --apply    # do it
#
# Run from the repo root, with NO metapackage, annotation or tree job running or queued. Everything is `mv` on one file
# system, so it is instant and keeps every mtime: with --rerun-triggers mtime nothing reruns. The manifests hold paths relative
# to the data root (outputs/busco/..., outputs/genomes/...), so they stay valid as they are. Tables that hold ABSOLUTE genome
# paths (annotation genome lists and panels, external-set metadata) are rewritten in place with their mtime kept.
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

# external genome sets (tree_workflow/output/ -> annotation_workflow/outputs/external_sets/, same layout below that)
# ------------------------------------------------------------------------------------------------------------------
T=tree_workflow/output
X=$A/outputs/external_sets
move $T/external/busco $X/external/busco
# the sets of config/external_sets.yaml
for set_name in bc-euks rumen-euks; do
    for d in metadata singlem_input singlem_genome_input; do move $T/$set_name/$d $X/$set_name/$d; done
done
for f in taxid_manifest.tsv taxonomy_mapping_rebuilt.tsv; do move $T/taxonomy/$f $X/taxonomy/$f; done
# the links tree-multiset left for the annotation workflow (it now reads the new paths); only links are removed
for f in $T/external/metadata/*; do [ -L "$f" ] && run rm "$f"; done

# paths in tables, mtime kept
# ---------------------------
# absolute genome paths (metapackage -> annotation), absolute external-set paths (tree -> annotation), and the relative BUSCO rows
# of the external QC manifests ("output/external/busco/..." from tree_workflow/ -> "../annotation_workflow/outputs/external_sets/
# external/busco/...", which resolves from either workflow folder, as the new config's paths do)
SED_SCRIPT='s#/metapackage_workflow/outputs/genomes/#/annotation_workflow/outputs/genomes/#g
s#/tree_workflow/output/external/busco/#/annotation_workflow/outputs/external_sets/external/busco/#g
s#/tree_workflow/output/([^/]+)/(metadata|singlem_input|singlem_genome_input)/#/annotation_workflow/outputs/external_sets/\1/\2/#g
s#/tree_workflow/output/taxonomy/(taxid_manifest|taxonomy_mapping_rebuilt)[.]tsv#/annotation_workflow/outputs/external_sets/taxonomy/\1.tsv#g
s#(^|\t)output/external/busco/#\1../annotation_workflow/outputs/external_sets/external/busco/#g'
FIND_PATTERN='metapackage_workflow/outputs/genomes/\|tree_workflow/output/\|output/external/busco/'
# -type f skips links (sed -i on a link would replace it with a file); in a dry run the tables are still at their old place
table_dirs="$A/outputs/annotation $A/outputs/benchmark_panel $X tree_workflow/output/taxonomy"
$APPLY || table_dirs="$table_dirs $T"
tables=$(find $table_dirs -maxdepth 3 -type f \( -name '*.tsv' -o -name '*.txt' \) -size -500M \
             -exec grep -l "$FIND_PATTERN" {} + 2>/dev/null || true)
for table in $tables; do
    echo "+ rewrite paths in $table (mtime kept)"
    if $APPLY; then
        mtime=$(stat -c %Y "$table")
        sed -i -E "$SED_SCRIPT" "$table"
        touch -d "@$mtime" "$table"
    fi
done

$APPLY || echo "dry run only; rerun with --apply"
