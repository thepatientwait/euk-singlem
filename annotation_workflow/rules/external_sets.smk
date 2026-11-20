"""annotation-main, external genome sets (bc-euks, rumen-euks): BUSCO, QC, checkm2-style report, galah, taxonomy, aggregation.

Included by subworkflows/genomes.smk (stage 1b; target `external_sets`) and by tree_workflow/snakefile, which needs the
checkpoints (`galah_dereplicate`, `aggregate_external_busco_sequences`) in its own DAG. The includer defines `env`, `log_path`,
`DEFAULT_RESOURCES`, `RESOURCE_PROFILE` and `TOTAL_ATTEMPTS`. Config: config/external_sets.yaml (key `external:`); its paths
start with "../" so they mean the same files from annotation_workflow/ and tree_workflow/.
Scripts are metapackage_workflow's, the set helpers tree_workflow's (both workflows already shared them).
"""
import importlib.util
from pathlib import Path

import polars as pl

EXTERNAL_ROOT        = Path(workflow.current_basedir).resolve().parent   # annotation_workflow/
EXTERNAL_REPO_ROOT   = EXTERNAL_ROOT.parent
METAPACKAGE_ROOT     = EXTERNAL_REPO_ROOT / "metapackage_workflow"
METAPACKAGE_SCRIPTS  = METAPACKAGE_ROOT / "scripts"

configfile: str(EXTERNAL_ROOT / "config" / "external_sets.yaml")

# the tree's helpers, loaded by path: genomes.smk has metapackage_workflow/helpers.py on sys.path under the same name
_spec        = importlib.util.spec_from_file_location("tree_helpers", EXTERNAL_REPO_ROOT / "tree_workflow" / "helpers.py")
tree_helpers = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(tree_helpers)


# config
# ------
EXTERNAL_CONFIG         = config["external"]
EXTERNAL_SETS           = EXTERNAL_CONFIG["sets"]
OUTGROUP_CONFIG         = EXTERNAL_CONFIG["outgroup"]
REFERENCE_CONFIG        = EXTERNAL_CONFIG["references"]
BUSCO_CONFIG            = EXTERNAL_CONFIG["busco"]
AGGREGATION_CONFIG      = EXTERNAL_CONFIG["aggregation"]
NCBI_CONFIG             = EXTERNAL_CONFIG["ncbi"]
EXTERNAL_RESOURCES      = EXTERNAL_CONFIG["resources"]
EXTERNAL_PATHS          = EXTERNAL_CONFIG["paths"]
EXTERNAL_TAXONOMY_PATHS = EXTERNAL_PATHS["taxonomy"]

EXTERNAL_BUSCO_DOWNLOAD_PATH = str((EXTERNAL_ROOT / "busco_downloads").resolve())
EXTERNAL_BUSCO_LINEAGE_READY = str((EXTERNAL_ROOT / "outputs" / "external_sets" / "external" / "busco" / f".busco_lineage_{BUSCO_CONFIG['lineage']}.ready").resolve())

EXTERNAL_TAXID_MAPS = [str(path) for path in (Path(s["ncbi_taxid_map"]) for s in EXTERNAL_SETS.values() if s.get("ncbi_taxid_map"))
                       if path.exists()]

wildcard_constraints:
    set = "|".join(EXTERNAL_SETS)


# genomes
# -------
OUTGROUP_ENABLED    = bool(OUTGROUP_CONFIG.get("enabled", False))
OUTGROUP_GENOME_MAP = {}
if OUTGROUP_ENABLED:
    OUTGROUP_MANIFEST = Path(OUTGROUP_CONFIG["genome_manifest"])
    OUTGROUP_GENOME_MAP = (
        dict(
            pl.read_csv(OUTGROUP_MANIFEST)
            .select(
                pl.col("acc").cast(pl.Utf8),
                pl.col("path").cast(pl.Utf8),
            )
            .iter_rows()
        )
    )

# Metapackage genomes without a usable taxonomy (tax_status unresolved, e.g. p10k "Eukaryota sp.") never reach the
# per-gene FASTAs the tree reads (the metapackage aggregation drops them), so they go through the external route and
# enter the tree as targets (sets with include_unresolved). A path already listed in a set wins.
UNRESOLVED_GENOMES = tree_helpers.unresolved_genome_paths(
    Path(REFERENCE_CONFIG["taxonomy_mapping"]), Path(REFERENCE_CONFIG["genome_manifest"]), EXTERNAL_ROOT)

# SET_GENOMES[set]: the set's own genomes (a galah set: every candidate; set_accessions() gives its representatives).
# GROUP_GENOMES[group]: the genomes run_external_busco can run, by BUSCO folder. Genomes shared by the sets (unresolved
# references, outgroup) are run once, in SHARED_GROUP, the folder their results were written to before sets existed.
SHARED_GROUP  = "external"
SET_GENOMES   = {name: tree_helpers.load_external_genome_map(set_config) for name, set_config in EXTERNAL_SETS.items()}
GROUP_GENOMES = {SHARED_GROUP: {**UNRESOLVED_GENOMES, **OUTGROUP_GENOME_MAP}}
for _name, _set_config in EXTERNAL_SETS.items():
    GROUP_GENOMES.setdefault(_set_config["group_name"], {}).update(SET_GENOMES[_name])


def set_accessions(set_name):
    """The set's own genomes in its tree: the galah representatives when the set is dereplicated here."""
    if "derep_ani" not in EXTERNAL_SETS[set_name]:
        return sorted(SET_GENOMES[set_name])
    clusters = checkpoints.galah_dereplicate.get(set=set_name).output.clusters
    return sorted({tree_helpers.genome_acc_from_path(path) for path in tree_helpers.paths_from_cluster_table(Path(clusters), "")})


GALAH_SETS = [name for name, set_config in EXTERNAL_SETS.items() if "derep_ani" in set_config]


def set_min_complete_markers(wildcards):
    """BUSCO QC threshold of a set (a genome passes with more Complete markers): the set's own, else busco.min_complete_markers."""
    return int(EXTERNAL_SETS[wildcards.set].get("min_complete_markers", BUSCO_CONFIG["min_complete_markers"]))


def candidate_busco_tables(wildcards):
    """BUSCO full tables of every candidate bin of a galah set: all are run, then ranked by marker occupancy."""
    full_table = EXTERNAL_PATHS["busco"]["full_table"]
    group      = EXTERNAL_SETS[wildcards.set]["group_name"]
    return [full_table.format(group=group, genome_acc=acc) for acc in sorted(SET_GENOMES[wildcards.set])]


def set_busco_tables(wildcards):
    """BUSCO full tables of a set: its own genomes, then the shared ones (outgroup, unresolved if asked for)."""
    set_config = EXTERNAL_SETS[wildcards.set]
    own        = set_accessions(wildcards.set)
    shared     = {**(UNRESOLVED_GENOMES if set_config.get("include_unresolved", False) else {}), **OUTGROUP_GENOME_MAP}
    full_table = EXTERNAL_PATHS["busco"]["full_table"]
    return ([full_table.format(group=set_config["group_name"], genome_acc=acc) for acc in own]
            + [full_table.format(group=SHARED_GROUP, genome_acc=acc) for acc in sorted(set(shared) - set(own))])


# every set (stage 1b target `external_sets`; the tree asks for the same files through its checkpoints)
EXTERNAL_SET_TARGETS = (
    expand(EXTERNAL_PATHS["metadata"]["manifest_table"], set=EXTERNAL_SETS)
    + expand(EXTERNAL_PATHS["aggregate"]["genome_protein_files"], set=EXTERNAL_SETS)
)


localrules: build_external_manifest_table, galah_genome_info, external_busco_candidates_quality_control, external_candidates_checkm2_quality_report, init_external_busco_lineage_cache, external_busco_results_quality_control, external_build_checkm2_quality_report, build_external_taxid_manifest, rebuild_taxonomy_mapping, aggregate_external_busco_sequences


# read by the BUSCO head-to-head panel (config.yaml busco_compare), not by the tree
rule build_external_manifest_table:
    """The set's own genomes (a galah set: every candidate) with their BUSCO group and path."""
    output:
        table = EXTERNAL_PATHS["metadata"]["manifest_table"]
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    log:
        log_path("build_external_manifest_table", "set")
    run:
        with tree_helpers.redirect_to_log(log[0]):
            group = EXTERNAL_SETS[wildcards.set]["group_name"]
            rows  = [{"group": group, "genome_acc": acc, "genome_path": path} for acc, path in SET_GENOMES[wildcards.set].items()]
            pl.DataFrame(rows, schema={"group": pl.Utf8, "genome_acc": pl.Utf8, "genome_path": pl.Utf8}).write_csv(output.table, separator="\t")


rule init_external_busco_lineage_cache:
    output:
        ready_marker = EXTERNAL_BUSCO_LINEAGE_READY
    params:
        lineage = BUSCO_CONFIG["lineage"],
        download_path = EXTERNAL_BUSCO_DOWNLOAD_PATH
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    log:
        log_path("init_external_busco_lineage_cache")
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


def external_busco_mem_mb(wildcards, attempt, input):
    """base + per_mb x genome size, x attempt (resources.busco_mem_mb_per_mb)."""
    size_mb = input.size_mb
    return int((float(EXTERNAL_RESOURCES["busco_base_mem_mb"]) + float(EXTERNAL_RESOURCES["busco_mem_mb_per_mb"]) * size_mb) * attempt)


def external_busco_runtime(wildcards, attempt, input):
    """Minutes: base + per_mb x genome size, x attempt, capped at the 48 h queue limit."""
    minutes = (float(EXTERNAL_RESOURCES["busco_base_minutes"]) + float(EXTERNAL_RESOURCES["busco_minutes_per_mb"]) * input.size_mb) * attempt
    return int(min(minutes, 48 * 60))


rule run_external_busco:
    input:
        genome        = lambda wildcards: GROUP_GENOMES[wildcards.group][wildcards.genome_acc],
        # ancient(): editing the lineage-cache rule (or its environment) must not re-run BUSCO
        # on hundreds of genomes; the results do not depend on it
        lineage_ready = ancient(EXTERNAL_BUSCO_LINEAGE_READY)
    output:
        full_table = EXTERNAL_PATHS["busco"]["full_table"]
    params:
        lineage      = BUSCO_CONFIG["lineage"],
        mode         = BUSCO_CONFIG["mode"],
        out_path_dir = lambda wildcards: EXTERNAL_PATHS["busco"]["outdir"].format(group=wildcards.group),
        download_path = EXTERNAL_BUSCO_DOWNLOAD_PATH,
        offline       = True,
        condense      = bool(BUSCO_CONFIG.get("condense", True)),
    threads: int(EXTERNAL_RESOURCES.get("busco_threads", 4))
    retries: TOTAL_ATTEMPTS
    resources:
        mem_mb  = external_busco_mem_mb,
        runtime = external_busco_runtime
    log:
        log_path("run_external_busco", "group", "genome_acc")
    conda:
        env("busco")
    wildcard_constraints:
        group = "|".join(GROUP_GENOMES)
    script:
        str(METAPACKAGE_SCRIPTS / "run_busco.py")





rule external_busco_results_quality_control:
    input:
        busco_results = set_busco_tables
    output:
        manifest = EXTERNAL_PATHS["metadata"]["busco_qc"]
    params:
        min_complete_markers = set_min_complete_markers,
        use_multi_copy = bool(BUSCO_CONFIG.get("use_multi_copy", False)),
        multi_copy_selection = str(BUSCO_CONFIG.get("multi_copy_selection", "top_score")),
        multi_copy_min_gain = float(BUSCO_CONFIG.get("multi_copy_min_gain", 0.02))
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    log:
        log_path("external_busco_results_quality_control", "set")
    script:
        str(METAPACKAGE_SCRIPTS / "busco_results_quality_control.py")


rule external_build_checkm2_quality_report:
    input:
        busco_manifest = EXTERNAL_PATHS["metadata"]["busco_qc"]
    output:
        report = EXTERNAL_PATHS["metadata"]["checkm2"]
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    log:
        log_path("external_build_checkm2_quality_report", "set")
    script:
        str(METAPACKAGE_SCRIPTS / "build_checkm2_quality_report.py")


rule build_external_taxid_manifest:
    """(genome_acc, tax_id) for every genome with a known NCBI tax ID: metapackage genomes first, then those of the
    sets' ncbi_taxid_map files. One for all sets, so every set's tree has the same reference taxonomy."""
    input:
        base_taxonomy       = REFERENCE_CONFIG["taxonomy_mapping"],
        external_taxid_maps = EXTERNAL_TAXID_MAPS
    output:
        manifest = EXTERNAL_TAXONOMY_PATHS["taxid_manifest"]
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    log:
        log_path("build_external_taxid_manifest")
    run:
        with tree_helpers.redirect_to_log(log[0]):
            sources = [pl.read_csv(input.base_taxonomy, separator="\t", infer_schema_length=0)]
            for taxid_map in input.external_taxid_maps:
                sources.append(pl.read_csv(taxid_map, separator="\t", infer_schema_length=0))
            manifest = (
                pl.concat([df.select("acc", "ncbi_id") for df in sources])
                .filter(pl.col("ncbi_id").is_not_null() & (pl.col("ncbi_id") != ""))
                .unique(subset=["acc"], keep="first", maintain_order=True)
                .rename({"acc": "genome_acc", "ncbi_id": "tax_id"})
            )
            Path(output.manifest).parent.mkdir(parents=True, exist_ok=True)
            manifest.write_csv(output.manifest, separator="\t")


rule rebuild_taxonomy_mapping:
    """Query NCBI for the manifest's tax IDs with the same script the metapackage workflow uses."""
    input:
        unified_manifest = EXTERNAL_TAXONOMY_PATHS["taxid_manifest"]
    output:
        taxonomy = EXTERNAL_TAXONOMY_PATHS["ncbi_rebuilt_taxonomy"]
    params:
        email  = NCBI_CONFIG["email"],
        strict = bool(NCBI_CONFIG.get("strict_requery", False))
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    log:
        log_path("rebuild_taxonomy_mapping")
    script:
        str(METAPACKAGE_SCRIPTS / "fetch_ncbi_taxonomy.py")


rule external_busco_candidates_quality_control:
    """The same BUSCO QC as for the tree, on every candidate bin of a galah set (bins under the marker threshold drop out)."""
    input:
        busco_results = candidate_busco_tables
    output:
        manifest = EXTERNAL_PATHS["metadata"]["busco_qc_candidates"]
    params:
        min_complete_markers = set_min_complete_markers,
        use_multi_copy = bool(BUSCO_CONFIG.get("use_multi_copy", False)),
        multi_copy_selection = str(BUSCO_CONFIG.get("multi_copy_selection", "top_score")),
        multi_copy_min_gain = float(BUSCO_CONFIG.get("multi_copy_min_gain", 0.02))
    wildcard_constraints:
        set = "|".join(GALAH_SETS)
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    log:
        log_path("external_busco_candidates_quality_control", "set")
    script:
        str(METAPACKAGE_SCRIPTS / "busco_results_quality_control.py")


rule external_candidates_checkm2_quality_report:
    """Marker occupancy (complete markers / total, contamination 0) of the candidates, as the metapackage gives galah."""
    input:
        busco_manifest = EXTERNAL_PATHS["metadata"]["busco_qc_candidates"]
    output:
        report = EXTERNAL_PATHS["metadata"]["checkm2_candidates"]
    wildcard_constraints:
        set = "|".join(GALAH_SETS)
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    log:
        log_path("external_candidates_checkm2_quality_report", "set")
    script:
        str(METAPACKAGE_SCRIPTS / "build_checkm2_quality_report.py")


rule galah_genome_info:
    """Genome list (bins that passed the BUSCO QC) and quality table for galah: the marker occupancy of each."""
    input:
        quality_report = EXTERNAL_PATHS["metadata"]["checkm2_candidates"]
    output:
        genome_list = EXTERNAL_PATHS["metadata"]["galah_genomes"],
        genome_info = EXTERNAL_PATHS["metadata"]["galah_genome_info"]
    params:
        genome_paths = lambda wildcards: SET_GENOMES[wildcards.set]
    log:
        log_path("galah_genome_info", "set")
    run:
        with tree_helpers.redirect_to_log(log[0]):
            # the report lists each genome twice (<acc> and <acc>.fasta); galah matches the name without extension
            quality = (
                pl.read_csv(input.quality_report, separator="\t")
                .filter(~pl.col("Name").str.ends_with(".fasta"))
                .select(
                    pl.col("Name").alias("genome"),
                    pl.col("Completeness_General").alias("completeness"),
                    pl.col("Contamination").alias("contamination"),
                )
            )
            passed = set(quality["genome"])
            genome_paths = sorted(path for acc, path in params.genome_paths.items() if acc in passed)
            if not genome_paths:
                raise ValueError(f"no bin of set {wildcards.set} passed the BUSCO QC")
            quality.write_csv(output.genome_info)
            Path(output.genome_list).write_text("\n".join(genome_paths) + "\n", encoding="utf-8")


checkpoint galah_dereplicate:
    """Whole-genome ANI clusters of the bins that passed QC; the representative is the member with the highest marker occupancy."""
    input:
        genome_list = EXTERNAL_PATHS["metadata"]["galah_genomes"],
        genome_info = EXTERNAL_PATHS["metadata"]["galah_genome_info"]
    output:
        clusters = EXTERNAL_PATHS["metadata"]["galah_clusters"]
    params:
        ani = lambda wildcards: EXTERNAL_SETS[wildcards.set]["derep_ani"]
    threads: int(EXTERNAL_RESOURCES.get("galah_threads", 32))
    retries: TOTAL_ATTEMPTS
    resources: **RESOURCE_PROFILE(mem_scale=12, runtime="6h")
    log:
        log_path("galah_dereplicate", "set")
    conda:
        # the metapackage's galah env (galah 0.4.2 + skani)
        str(METAPACKAGE_ROOT / ".pixi" / "envs" / "galah")
    shell:
        # completeness is the BUSCO marker occupancy (contamination is 0, as in the metapackage): the default formula
        # (Parks2020_reduced) also subtracts 5 per 100 contigs, which ranks any fragmented eukaryotic bin last (the
        # biggest bins have ~850k contigs)
        """
        exec > {log} 2>&1
        galah cluster \
            --genome-fasta-list {input.genome_list} \
            --genome-info {input.genome_info} \
            --quality-formula completeness-5contamination \
            --ani {params.ani} \
            --output-cluster-definition {output.clusters} \
            --threads {threads}
        """


checkpoint aggregate_external_busco_sequences:
    input:
        quality_report = EXTERNAL_PATHS["metadata"]["checkm2"],
        metadata_files = [],
        busco_manifest = EXTERNAL_PATHS["metadata"]["busco_qc"],
        taxonomy      = EXTERNAL_TAXONOMY_PATHS["ncbi_rebuilt_taxonomy"]
    output:
        sequences_dir        = directory(EXTERNAL_PATHS["aggregate"]["sequences_dir"]),
        genome_input_genomes = EXTERNAL_PATHS["aggregate"]["genome_protein_files"],
        genome_input_hmms    = EXTERNAL_PATHS["aggregate"]["hmms_and_names"]
    params:
        min_sequences_per_gene = int(AGGREGATION_CONFIG.get("min_sequences_per_gene", 1)),
        allow_missing_taxonomy = bool(AGGREGATION_CONFIG.get("allow_missing_taxonomy", True)),
        # same switch as the QC rule above, so the marker count and the aggregated genes agree
        use_multi_copy = bool(BUSCO_CONFIG.get("use_multi_copy", False)),
        multi_copy_selection = str(BUSCO_CONFIG.get("multi_copy_selection", "top_score")),
        multi_copy_min_gain = float(BUSCO_CONFIG.get("multi_copy_min_gain", 0.02))
    threads: 8
    retries: TOTAL_ATTEMPTS
    resources: **DEFAULT_RESOURCES
    log:
        log_path("aggregate_external_busco_sequences", "set")
    script:
        str(METAPACKAGE_SCRIPTS / "aggregate_busco_sequences.py")
