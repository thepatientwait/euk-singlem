# Annotator benchmark (bm_*) with its RNA-seq intron truth (rt_*), RUNBOOK 3a, 3b, 3d, 3g, 3i. Run from annotation_workflow/:
#   serpent -s benchmarks/annotator.smk --config test_subset=true benchmark_rnaseq_truth=true
# rt_* builds the truth for the genomes of bm's checkpoints and bm_compare reads it, so the two stay one workflow.
# annotation-main's rules are included because the benchmark reads its refsets (built on demand, never duplicated).

include: "../rules/common.smk"
include: "../rules/annotate.smk"
include: "../rules/benchmark.smk"
include: "../rules/rnaseq_truth.smk"
include: "../rules/benchmark_v2.smk"

ENVS_USED.append("busco")


rule all:
    input:
        f"{BM_DIR}/summary.tsv",
        f"{NOTEBOOK_DIR}/{BM_NB}.ipynb",
        FIG_TARGETS


include: "../rules/orthodb.smk"
