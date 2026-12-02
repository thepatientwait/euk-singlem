# Annotation stages after the OrthoDB download (included by ../snakefile):
#   genome list -> candidate OGs from OrthoDB's tables -> reference proteins per clade group (refset): the reference proteins of the annotator
#   benchmark (rules/benchmark.smk) -> BUSCO QC tables of the genome list.
# The BUSCO set is produced by metapackage_workflow / tree_workflow (run_busco); here it is only read.

import csv
import os

ANN = PATHS["annotation"] + ("/test_subset" if TEST else "")
MARKERS = config["markers"]
CLADES_FILE = str(ROOT / "config" / "clades.tsv")
GENOME_CFG = config["genomes"]
MINIPROT = env("annotate") + "/bin/miniprot"
REFSETS = config["refsets"]


def placement_mem_mb(path, attempt=1):
    """Memory for miniprot on a genome file: 3 GB + 150 MB per Mb of sequence (measured peak: 3.0 GB at 9 Mb and 5.0 GB at 33 Mb, i.e.
    about 2.2 GB + 85 MB per Mb; the rule is deliberately generous, and a retry multiplies it).

    A .gz file holds ~3.2x fewer bytes than the sequence; the size is read from the file system (0 if it cannot be read).
    """
    try:
        size_mb = os.path.getsize(path) / 1e6
    except OSError:
        size_mb = 0
    sequence_mb = size_mb * (3.2 if str(path).endswith(".gz") else 1.0)
    return int((3000 + 150 * sequence_mb) * attempt)


def placement_hours(path, refs_path, attempt=1):
    """Wall hours for placement: measured ~0.09 CPU-s per reference protein plus ~3 CPU-s per Mb of sequence, 4 threads, x2 safety."""
    try:
        size_mb = os.path.getsize(path) / 1e6 * (3.2 if str(path).endswith(".gz") else 1.0)
        n_refs = sum(1 for _ in open(refs_path) if _.startswith(">"))
    except OSError:
        size_mb, n_refs = 100, 20000
    cpu_seconds = 0.09 * n_refs + 3 * size_mb
    return max(1, int(2 * cpu_seconds / 4 / 3600) + 1) * attempt


def _per_clade():
    return int(config.get("test_per_clade", 60)) if TEST else int(MARKERS["per_clade"])


# --- genomes ------------------------------------------------------------------------------------------------------------
checkpoint genome_list:
    """Every genome to annotate: metapackage genomes (fungi, algae, p10k, ncbi, tsa) and the tree's own (external)."""
    output:
        table = f"{ANN}/genomes.tsv"
    params:
        script = str(SCRIPTS_DIR / "build_genome_list.py"),
        config = str(ROOT / "config" / "config.yaml"),
        limit = f"--limit-per-group {int(config.get('test_genomes_per_group', 4))}" if TEST else "",
        root = str(ROOT)
    localrule: True
    log:
        log_path("genome_list")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {params.config} {output.table} --root {params.root} {params.limit}"


# --- candidate markers from OrthoDB's tables ----------------------------------------------------------------------------
rule og_stats:
    """Per OG: in how many species of each clade it occurs, and in how many of those as a single copy."""
    input:
        og_genes = f"{EUK}/{FILE_NAME[GENES_KEY]}",
        level2species = f"{RAW}/{FILE_NAME['level2species']}",
        clades = CLADES_FILE
    output:
        f"{ANN}/markers/og_stats.tsv"
    params:
        script = str(SCRIPTS_DIR / "og_candidates.py")
    retries: ATTEMPTS - 1
    resources:
        mem_mb = 4000,
        runtime = "6h"
    log:
        log_path("og_stats")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} stats {input.og_genes} {input.level2species} {input.clades} {output}"


rule og_candidates:
    """OGs that are widespread and single-copy within a clade (Eukaryota as a whole has almost none)."""
    input:
        f"{ANN}/markers/og_stats.tsv"
    output:
        f"{ANN}/markers/candidates.tsv"
    params:
        script = str(SCRIPTS_DIR / "og_candidates.py"),
        presence = MARKERS["min_presence"],
        single = MARKERS["min_single"],
        species = MARKERS["min_species"],
        per_clade = _per_clade()
    localrule: True
    log:
        log_path("og_candidates")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} select {input} {output} --min-presence {params.presence} "
        "--min-single {params.single} --min-species {params.species} --per-clade {params.per_clade}"


rule og_references:
    """A few reference proteins per candidate OG, spread over the clades."""
    input:
        candidates = f"{ANN}/markers/candidates.tsv",
        sequences = f"{INDEX_DIR}/orthodb_{LEVEL}.faa",
        level2species = f"{RAW}/{FILE_NAME['level2species']}",
        clades = CLADES_FILE
    output:
        f"{ANN}/markers/references.faa"
    params:
        script = str(SCRIPTS_DIR / "og_candidates.py"),
        per_clade = MARKERS["refs_per_clade"],
        max_per_og = MARKERS["max_refs_per_og"]
    retries: ATTEMPTS - 1
    resources:
        mem_mb = 4000,
        runtime = "12h"
    log:
        log_path("og_references")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} references {input.candidates} {input.sequences} "
        "{input.level2species} {input.clades} {output} --per-clade {params.per_clade} --max-per-og {params.max_per_og}"


rule og_refsets:
    """The reference proteins of each refset (the candidate OGs of its clades): what a genome of that clade is searched with."""
    input:
        refs = f"{ANN}/markers/references.faa",
        candidates = f"{ANN}/markers/candidates.tsv"
    output:
        expand(f"{ANN}/markers/refsets/{{refset}}.faa", refset=sorted(REFSETS))
    params:
        script = str(SCRIPTS_DIR / "og_candidates.py"),
        out_dir = f"{ANN}/markers/refsets",
        refsets = " ".join(f"--refset {name}={','.join(clades)}" for name, clades in sorted(REFSETS.items()))
    localrule: True
    log:
        log_path("og_refsets")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} split {input.refs} {input.candidates} {params.out_dir} {params.refsets}"


# --- BUSCO QC --------------------------------------------------------------------------------------------------------------------
rule annotation_qc:
    """BUSCO counts per genome of the genome list and per marker (the BUSCO set is read from the QC manifests of the metapackage and tree workflows)."""
    input:
        genomes = f"{ANN}/genomes.tsv"
    output:
        stats = f"{ANN}/qc/genome_stats.tsv",
        marker_stats = f"{ANN}/qc/marker_stats_busco.tsv"
    params:
        script = str(SCRIPTS_DIR / "annotation_qc.py"),
        outdir = f"{ANN}/qc",
        busco = " ".join(f"--busco-qc {(ROOT / e['manifest']).resolve()}@{(ROOT / e['base']).resolve()}" for e in GENOME_CFG["busco_qc"])
    threads: 4
    retries: ATTEMPTS - 1
    resources:
        # OOM-killed at 8 GB on 2026-11-24 (when it also held the OrthoDB tables)
        mem_mb = lambda wildcards, attempt: 64000 * 2 ** (attempt - 1)
    log:
        log_path("annotation_qc")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {input.genomes} {params.outdir} {params.busco} --threads {threads}"


# --- notebooks ----------------------------------------------------------------------------------------------------------------------
NOTEBOOK_DIR = "notebooks/rendered" + ("/test_subset" if TEST else "")
TREE_SCRIPTS = (ROOT.parent / "tree_workflow" / "scripts").resolve()
