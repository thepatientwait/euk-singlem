# Marker discovery from predicted genes (disc_*), RUNBOOK 3e, 3f. Run from annotation_workflow/:
#   serpent -s benchmarks/discovery.smk
# Its candidates replace OrthoDB's in annotation-main with `markers.candidate_source: discovery` (og_candidates_from_discovery reads them).
# The annotator benchmark's rule files are included for its genome list (benchmark/all_genomes.tsv) and panel settings.

include: "../rules/common.smk"
include: "../rules/annotate.smk"
include: "../rules/benchmark.smk"
include: "../rules/rnaseq_truth.smk"
include: "../rules/discover.smk"
include: "../rules/benchmark_v2.smk"


rule all:
    input:
        f"{DISC_DIR}/candidates.tsv"


include: "../rules/orthodb.smk"
