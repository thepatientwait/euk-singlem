"""annotation-main, stage 1b: BUSCO (gene prediction with miniprot), QC, marker CDS and dereplication of every genome.

Run from annotation_workflow/ (the data root: every path here and in the manifests is relative to it), after stage 1a (download):
    serpent -s subworkflows/genomes.smk --rerun-triggers mtime --keep-going
    serpent -s subworkflows/genomes.smk external_sets --rerun-triggers mtime --keep-going   # the external genome sets
The metapackage and the tree read these outputs by path. Scripts, helpers and pixi envs are still metapackage_workflow's.
"""
import sys
from pathlib import Path

ROOT             = Path(workflow.basedir).resolve().parent
METAPACKAGE_ROOT = ROOT.parent / "metapackage_workflow"
sys.path.insert(0, str(METAPACKAGE_ROOT))

# config
# ------
SCRIPTS_DIR         = METAPACKAGE_ROOT / "scripts"
CONFIG_DIR          = ROOT / "config"
CONFIG_PATH         = CONFIG_DIR / "genomes.yaml"
PATHS_CONFIG_PATH   = CONFIG_DIR / "genomes_paths.yaml"

from helpers import (
    build_busco_targets_from_manifest,
    create_resource_profile_factory,
    get_genomes_with_transcripts_factory,
    log_path,
    pixi_env,
)


configfile: str(CONFIG_PATH)
configfile: str(PATHS_CONFIG_PATH)

# workflow
GROUPS       = config["groups"]
BUSCO_GROUPS = GROUPS + ["p10k", "ncbi", "tsa"]
# Groups that are transcriptomes: BUSCO runs in transcriptome mode (MetaEuk)
TRANSCRIPTOME_GROUPS = {"tsa"}
DOWNLOAD     = config["download"]
BUSCO        = config["genomes"]["busco"]

# the pixi environments are metapackage_workflow's (busco, galah); override the location with `--config pixi_envs_dir=/path`
PIXI_ENVS_USED = {}


def env(name):
    PIXI_ENVS_USED[name] = pixi_env(METAPACKAGE_ROOT, name, config.get("pixi_envs_dir"), check=False)
    return PIXI_ENVS_USED[name]


onstart:
    # a missing env directory would otherwise be mistaken for an env *name* by snakemake
    if not workflow.dryrun:
        for _name in PIXI_ENVS_USED:
            pixi_env(METAPACKAGE_ROOT, _name, config.get("pixi_envs_dir"))


# resources
BASE_MEM_MB    = config["resources"]["base_mem_mb"]
BASE_RUNTIME   = config["resources"]["base_runtime"]
TOTAL_ATTEMPTS = config["resources"]["total_attempts"]

RESOURCE_PROFILE   = create_resource_profile_factory(BASE_MEM_MB, BASE_RUNTIME, TOTAL_ATTEMPTS)
DEFAULT_RESOURCES  = RESOURCE_PROFILE()
BUSCO_RESOURCES    = RESOURCE_PROFILE(busco=True)
BUSCO_DOWNLOAD_PATH = str((ROOT / "busco_downloads").resolve())
BUSCO_LINEAGE_READY = str((ROOT / "outputs" / "metadata" / f".busco_lineage_{config['busco']['lineage']}.ready").resolve())

BUSCO_RESULTS_FROM_MANIFEST = build_busco_targets_from_manifest(DOWNLOAD["manifest"]["genome"], config["busco"].get("selection_file") or "")
MARKER_CDS = config["genomes"]["derep"]["marker_cds"]
# marker CDS of every genome in the QC manifest, for dereplicate_genomes
MARKER_CDS_FROM_MANIFEST = get_genomes_with_transcripts_factory(
    BUSCO["quality_control_results"], MARKER_CDS, genome_manifest=DOWNLOAD["manifest"]["genome"])


# the derep outputs are built on request (RUNBOOK 1B), as before the split
rule all:
    input:
        BUSCO_RESULTS_FROM_MANIFEST,
        BUSCO["quality_control_results"],
        config["genomes"]["quality_report"]["checkm2_style"]


rule init_busco_lineage_cache:
    output:
        ready_marker = BUSCO_LINEAGE_READY
    params:
        lineage = config["busco"]["lineage"],
        download_path = BUSCO_DOWNLOAD_PATH
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    log:
        log_path("init_busco_lineage_cache")
    conda:
        env("busco")
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.download_path}
        mkdir -p $(dirname {output.ready_marker})
        if [ ! -s {params.download_path}/file_versions.tsv ] || [ ! -d {params.download_path}/lineages/{params.lineage} ]; then
            busco --download {params.lineage} --download_path {params.download_path}
        fi
        test -s {params.download_path}/file_versions.tsv
        test -d {params.download_path}/lineages/{params.lineage}
        touch {output.ready_marker}
        """


rule run_busco:
    input:
        # ancient: the genome files were rewritten after most existing results (2026-10-20), which would rerun all 9.8k finished genomes
        genome = ancient(DOWNLOAD["genomes"]["by_group"]),
        lineage_ready = ancient(BUSCO_LINEAGE_READY)
    output:
        full_table = BUSCO["full_table"]
    params:
        lineage      = config["busco"]["lineage"],
        mode         = lambda wildcards: "transcriptome" if wildcards.group in TRANSCRIPTOME_GROUPS else config["busco"]["mode"],
        out_path_dir = lambda wildcards: BUSCO["output_dir"].format(group=wildcards.group),
        download_path = BUSCO_DOWNLOAD_PATH,
        offline       = True,
        condense      = bool(config["busco"].get("condense", True)),
    threads: config["resources"]["busco_threads"]
    retries: TOTAL_ATTEMPTS
    resources: **BUSCO_RESOURCES
    wildcard_constraints:
        group = "|".join(BUSCO_GROUPS)
    log:
        log_path("run_busco", "group", "genome_acc")
    conda:
        env("busco")
    script:
        str(SCRIPTS_DIR / "run_busco.py")


# Local: ~23k inputs overflow the cluster submit command line (Errno 7).
localrules: busco_results_quality_control

rule busco_results_quality_control:
    """Create a quality-controlled BUSCO manifest for downstream processing."""
    input:
        busco_results = BUSCO_RESULTS_FROM_MANIFEST
    output:
        manifest = BUSCO["quality_control_results"]
    params:
        min_complete_markers = config["busco"]["quality_control"]["min_complete_markers"],
        use_multi_copy = config["busco"]["quality_control"].get("use_multi_copy", False)
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    log:
        log_path("busco_results_quality_control")
    script:
        str(SCRIPTS_DIR / "busco_results_quality_control.py")


def get_mem_mb(base_mem_mb: int) -> Callable:
    def _get_mem_mb(wildcards, attempt):
        return base_mem_mb * (2 ** (attempt - 1))

    return _get_mem_mb


def get_runtime(base_runtime: str) -> Callable:
    """Double runtime on each retry."""

    def _get_runtime(wildcards, attempt):
        time = int("".join([char for char in base_runtime if char.isdigit()]))
        unit = "".join([char for char in base_runtime if not char.isdigit()])
        return f"{int(time * attempt)}{unit}"

    return _get_runtime

rule build_checkm2_quality_report:
    """Build a checkm2-compatible quality report from BUSCO results."""
    input:
        busco_manifest = BUSCO["quality_control_results"]
    output:
        report = config["genomes"]["quality_report"]["checkm2_style"]
    params:
        tsa_penalty = config["derep"].get("tsa_quality_penalty", 0)
    retries: TOTAL_ATTEMPTS
    # resources: **DEFAULT_RESOURCES
    resources:
        mem_mb = get_mem_mb(BASE_MEM_MB),
        runtime = get_runtime(BASE_RUNTIME),
    log:
        log_path("build_checkm2_quality_report")
    script:
        str(SCRIPTS_DIR / "build_checkm2_quality_report.py")


rule extract_marker_cds:
    """Spliced CDS of a genome's (or transcriptome's) BUSCO marker genes: the sequence it is dereplicated on."""
    input:
        genome     = DOWNLOAD["genomes"]["by_group"],
        full_table = BUSCO["full_table"]
    output:
        cds = MARKER_CDS
    threads: 1
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    wildcard_constraints:
        group = "|".join(BUSCO_GROUPS)
    log:
        log_path("extract_marker_cds", "group", "genome_acc")
    script:
        str(SCRIPTS_DIR / "extract_marker_cds.py")


# Local and trivial: waits for the ~23k marker CDS and lists them in one file, so dereplicate_genomes can go to the cluster
# (a 23k-path input list overflows the cluster submit command: Errno 7).
localrules: marker_cds_list

rule marker_cds_list:
    """List the marker CDS of every genome in the QC manifest, once they all exist."""
    input:
        MARKER_CDS_FROM_MANIFEST
    output:
        config["genomes"]["derep"]["marker_cds_list"]
    run:
        with open(output[0], "w") as handle:
            handle.write("\n".join(input) + "\n")


checkpoint dereplicate_genomes:
    """Dereplicate genomes and transcriptomes with galah on marker CDS and emit a filtered BUSCO manifest."""
    input:
        quality_report = config["genomes"]["quality_report"]["checkm2_style"],
        busco_manifest = BUSCO["quality_control_results"],
        # the script rebuilds the CDS paths from the manifest; this input only orders the jobs
        marker_cds = config["genomes"]["derep"]["marker_cds_list"],
        taxonomy = DOWNLOAD["metadata"]["taxonomy"]["mapping"]
    output:
        clusters = config["genomes"]["derep"]["cluster_definitions"],
        representatives = config["genomes"]["derep"]["representatives"],
        filtered_manifest = config["genomes"]["derep_manifest"]["busco_filtered"]
    params:
        precluster_ani = config["derep"]["precluster_ani"],
        ani = config["derep"]["ani"],
        min_aligned_fraction = config["derep"]["min_aligned_fraction"],
        precluster_method = config["derep"]["precluster_method"],
        cluster_method = config["derep"]["cluster_method"],
        preserve_all_species = config["derep"].get("preserve_all_species", True),
        cds_template = lambda wildcards: MARKER_CDS
    threads: config["resources"]["coverm_cluster_threads"]
    retries: TOTAL_ATTEMPTS
    resources: **RESOURCE_PROFILE(mem_scale=50, runtime="4h")
    log:
        log_path("dereplicate_genomes")
    conda:
        env("galah")
    script:
        str(SCRIPTS_DIR / "dereplicate_genomes.py")

# The external genome sets (bc-euks, rumen-euks), per set; the tree includes the same rules. Included last, so its
# globals cannot shadow the ones above.
include: "../rules/external_sets.smk"

rule external_sets:
    input:
        EXTERNAL_SET_TARGETS
