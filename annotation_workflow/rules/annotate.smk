# Annotation stages after the OrthoDB download (included by ../snakefile and ../benchmarks/*.smk):
#   genome list -> candidate OGs from OrthoDB's tables -> reference proteins per clade group (refset)
#   -> place them in every genome (miniprot) -> QC tables for BUSCO and OrthoDB -> greedy marker selection -> export.
# The BUSCO set is produced by metapackage_workflow / tree_workflow (run_busco); here it is only read, for the comparison.

import csv
import os

ANN = PATHS["annotation"] + ("/test_subset" if TEST else "")
MARKERS = config["markers"]
CLADES_FILE = str(ROOT / "config" / "clades.tsv")
GENOME_CFG = config["genomes"]
MINIPROT = env("annotate") + "/bin/miniprot"
REFSETS = config["refsets"]

_ROWS = {}


def genome_rows():
    """{genome_acc: row} of the genome list (a checkpoint output, read once)."""
    path = checkpoints.genome_list.get().output.table
    if path not in _ROWS:
        with open(path, newline="", encoding="utf-8") as handle:
            _ROWS[path] = {r["genome_acc"]: r for r in csv.DictReader(handle, delimiter="\t")}
    return _ROWS[path]


def place_targets(wildcards):
    return [f"{ANN}/orthodb/{r['group']}/{acc}/run_orthodb/full_table.tsv" for acc, r in sorted(genome_rows().items())]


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


# --- placement in every genome --------------------------------------------------------------------------------------------
rule orthodb_place:
    """Find the reference OGs of the genome's refset in the genome (miniprot); BUSCO-compatible run directory."""
    input:
        genome = lambda w: genome_rows()[w.acc]["genome_path"],
        refs = lambda w: f"{ANN}/markers/refsets/{genome_rows()[w.acc]['refset']}.faa"
    output:
        table = f"{ANN}/orthodb/{{group}}/{{acc}}/run_orthodb/full_table.tsv",
        models = f"{ANN}/orthodb/{{group}}/{{acc}}/run_orthodb/models.gff.gz",
        proteins = f"{ANN}/orthodb/{{group}}/{{acc}}/run_orthodb/proteins.faa.gz"
    wildcard_constraints:
        group = "[^/]+", acc = "[^/]+"
    params:
        script = str(SCRIPTS_DIR / "orthodb_place.py"),
        outdir = lambda w: f"{ANN}/orthodb/{w.group}/{w.acc}",
        cov = MARKERS["min_coverage"],
        frag = MARKERS["min_fragment"],
        miniprot = MINIPROT
    threads: int(MARKERS["threads"])
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, input, attempt: placement_mem_mb(input.genome, attempt),
        runtime = lambda w, input, attempt: f"{placement_hours(input.genome, input.refs, attempt)}h"
    log:
        log_path("orthodb_place", "group", "acc")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {input.genome} {input.refs} {params.outdir} --threads {threads} "
        "--min-coverage {params.cov} --min-fragment {params.frag} --miniprot {params.miniprot}"


# --- QC and selection ---------------------------------------------------------------------------------------------------------
rule annotation_qc:
    """Counts per genome and presence tables for the BUSCO and the OrthoDB set, plus the OrthoDB QC manifests for export."""
    input:
        genomes = f"{ANN}/genomes.tsv",
        runs = place_targets
    output:
        stats = f"{ANN}/qc/genome_stats.tsv",
        presence_busco = f"{ANN}/qc/presence_busco.tsv.gz",
        presence_orthodb = f"{ANN}/qc/presence_orthodb.tsv.gz",
        clades = f"{ANN}/qc/clades.tsv",
        marker_stats = expand(f"{ANN}/qc/marker_stats_{{kind}}.tsv", kind=["busco", "orthodb"]),
        manifest_all = f"{ANN}/export/orthodb_qc_manifest.tsv",
        manifest_metapackage = f"{ANN}/export/orthodb_qc_manifest.metapackage.tsv"
    params:
        script = str(SCRIPTS_DIR / "annotation_qc.py"),
        outdir = f"{ANN}/qc",
        orthodb_dir = f"{ANN}/orthodb",
        busco = " ".join(f"--busco-qc {(ROOT / e['manifest']).resolve()}@{(ROOT / e['base']).resolve()}" for e in GENOME_CFG["busco_qc"]),
        statuses = MARKERS["presence_statuses"],
        # the metapackage uses every group except the tree-only external genomes
        meta_groups = ",".join(["fungi", "algae", "p10k", "ncbi", "tsa"])
    threads: 4
    retries: ATTEMPTS - 1
    resources:
        mem_mb = 8000
    log:
        log_path("annotation_qc")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {input.genomes} {params.outdir} {params.busco} "
        "--orthodb-dir {params.orthodb_dir} --statuses {params.statuses} --threads {threads} "
        "--manifest-out {output.manifest_all} && "
        "{PYTHON} {params.script} {input.genomes} {params.outdir}/_unused {params.busco} "
        "--orthodb-dir {params.orthodb_dir} --threads {threads} --manifest-out {output.manifest_metapackage} "
        "--manifest-groups {params.meta_groups} && rm -rf {params.outdir}/_unused"


rule select_markers:
    """Greedy order of markers so that as many genomes as possible carry the target number of them (per marker set)."""
    input:
        presence = f"{ANN}/qc/presence_{{kind}}.tsv.gz",
        clades = f"{ANN}/qc/clades.tsv",
        genomes = f"{ANN}/genomes.tsv"
    output:
        f"{ANN}/selection/{{kind}}_order.tsv"
    wildcard_constraints:
        kind = "busco|orthodb"
    params:
        script = str(SCRIPTS_DIR / "select_markers.py"),
        target = lambda w: MARKERS["target_per_genome"] if w.kind == "orthodb" else min(int(MARKERS["target_per_genome"]), 100),
        max_markers = MARKERS["max_markers"],
        alpha = MARKERS["alpha"]
    retries: ATTEMPTS - 1
    resources:
        mem_mb = 8000,
        runtime = "2h"
    log:
        log_path("select_markers", "kind")
    shell:
        "exec > {log} 2>&1; cut -f2 {input.genomes} | tail -n +2 > {output}.genomes; "
        "{PYTHON} {params.script} {input.presence} --target {params.target} --max-markers {params.max_markers} "
        "--clades {input.clades} --alpha {params.alpha} --genomes {output}.genomes --out {output}; rm -f {output}.genomes"


rule export_markers:
    """Marker lists to hand to the aggregation (param marker_list): the first N of the greedy OrthoDB order, and all BUSCO genes."""
    input:
        orthodb = f"{ANN}/selection/orthodb_order.tsv",
        busco = f"{ANN}/selection/busco_order.tsv"
    output:
        orthodb = f"{ANN}/export/orthodb_markers.txt",
        busco = f"{ANN}/export/busco_markers.txt"
    params:
        n = int(MARKERS["export_markers"])
    localrule: True
    log:
        log_path("export_markers")
    shell:
        "exec > {log} 2>&1; tail -n +2 {input.orthodb} | head -n {params.n} | cut -f2 > {output.orthodb}; "
        "tail -n +2 {input.busco} | cut -f2 > {output.busco}; wc -l {output.orthodb} {output.busco}"


rule export_hmms:
    """HMMs (MAFFT + hmmbuild of the reference proteins) and a gene-name table for the exported markers: what the metapackage needs
    in place of the BUSCO lineage's HMMs (marker_source: orthodb)."""
    input:
        markers = f"{ANN}/export/orthodb_markers.txt",
        refs = f"{ANN}/markers/references.faa",
        ogs = f"{EUK}/{FILE_NAME['ogs']}"
    output:
        markers = f"{ANN}/export/hmm/markers_with_hmm.txt",
        names = f"{ANN}/export/hmm/gene_names.tsv",
        skipped = f"{ANN}/export/hmm/skipped.tsv"
    params:
        script = str(SCRIPTS_DIR / "build_marker_hmms.py"),
        outdir = f"{ANN}/export/hmm",
        bindir = env("annotate") + "/bin",
        min_seqs = int(MARKERS.get("hmm_min_sequences", 5))
    threads: 8
    retries: ATTEMPTS - 1
    resources:
        mem_mb = 8000,
        runtime = "4h"
    log:
        log_path("export_hmms")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {input.markers} {input.refs} {input.ogs} {params.outdir} --min-seqs {params.min_seqs} "
        "--threads {threads} --mafft {params.bindir}/mafft --hmmbuild {params.bindir}/hmmbuild"


# --- QC notebook ----------------------------------------------------------------------------------------------------------------
NOTEBOOK_DIR = "notebooks/rendered" + ("/test_subset" if TEST else "")
TREE_SCRIPTS = (ROOT.parent / "tree_workflow" / "scripts").resolve()


rule annotation_qc_notebook:
    """Executed QC notebook: BUSCO set vs OrthoDB set, marker prevalence, greedy curves (template: notebooks/annotation_qc.ipynb)."""
    input:
        template = str(ROOT / "notebooks" / "annotation_qc.ipynb"),
        stats = f"{ANN}/qc/genome_stats.tsv",
        marker_stats = expand(f"{ANN}/qc/marker_stats_{{kind}}.tsv", kind=["busco", "orthodb"]),
        orders = expand(f"{ANN}/selection/{{kind}}_order.tsv", kind=["busco", "orthodb"])
    output:
        notebook = f"{NOTEBOOK_DIR}/annotation_qc.ipynb"
    params:
        notebook = str(ROOT / "notebooks" / "annotation_qc.ipynb"),
        nb_params = lambda w: {
            "label": "test subset" if TEST else "all genomes",
            "annotation_dir": str((ROOT / ANN).resolve()),
            "out_dir": str((ROOT / NOTEBOOK_DIR / "tables" / "annotation_qc").resolve()),
            "narrative_dir": str(TREE_SCRIPTS),
            "target_per_genome": int(MARKERS["target_per_genome"]),
            "export_markers": int(MARKERS["export_markers"]),
        }
    threads: 1
    retries: ATTEMPTS - 1
    resources:
        mem_mb = 8000,
        runtime = "1h"
    log:
        log_path("annotation_qc_notebook")
    conda:
        env("notebook")
    script:
        str(TREE_SCRIPTS / "run_notebook.py")


# --- candidates from marker discovery (benchmarks/discovery.smk writes them) ---------------------------------------------
DISC_DIR = f"{ANN}/discovery"
DISCOVERY = MARKERS.get("candidate_source", "orthodb") == "discovery"
if DISCOVERY:
    ruleorder: og_candidates_from_discovery > og_candidates

    rule og_candidates_from_discovery:
        """`markers.candidate_source: discovery`: the candidate OGs are the ones found in the discovery genomes (instead of OrthoDB's tables alone)."""
        input:
            f"{DISC_DIR}/candidates.tsv"
        output:
            f"{ANN}/markers/candidates.tsv"
        localrule: True
        shell:
            "cp {input} {output}"
