# BUSCO gene-predictor head-to-head (bc_*), RUNBOOK 3h. Run from annotation_workflow/:
#   serpent -s benchmarks/busco_predictor.smk --config busco_retries=1 --keep-going --rerun-triggers mtime

include: "../rules/common.smk"
include: "../rules/annotate.smk"
include: "../rules/busco_compare.smk"

ENVS_USED.append("busco")


rule all:
    input:
        f"{BC_DIR}/summary.tsv",
        f"{BC_NOTEBOOK_DIR}/busco_predictor.ipynb"


include: "../rules/orthodb.smk"
