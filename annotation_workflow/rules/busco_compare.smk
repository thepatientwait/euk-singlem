# BUSCO gene-predictor head-to-head (config `busco_compare:`; run with --config run_busco_compare=true). Included by ../snakefile.
# Plan and decision rule: PLAN_busco_predictor.md. One random genome per family + the Bin Chicken genomes, each run with BUSCO + miniprot / MetaEuk / Augustus,
# collected into tables, compared, and shown in an executed notebook (notebooks/rendered/busco_predictor/). Commands and expectations: RUNBOOK.md step 3h.
#   serpent outputs/annotation/busco_compare/test_subset/summary.tsv --config test_subset=true run_busco_compare=true     # the pilot (targets BEFORE --config)

BC = config["busco_compare"]
BCOMP = _flag("run_busco_compare", False)
BC_CEILING = _flag("busco_ceiling", False)
BC_ROOT = BC["out_dir"]
BC_DIR = BC_ROOT + ("/test_subset" if TEST else "")      # panel and tables; the runs are shared by the test subset and the full panel (the subset is part of the panel)
BC_RUNS = f"{BC_ROOT}/runs"
BC_CEIL_RUNS = f"{BC_ROOT}/ceiling/runs"
BC_NOTEBOOK_DIR = "notebooks/rendered/busco_predictor" + ("/test_subset" if TEST else "")
BC_LINEAGE = BC["lineage"]
BC_RUN = f"run_{BC_LINEAGE}"
BC_ARMS = {name: dict(arm, predictor=arm.get("predictor", name)) for name, arm in BC["arms"].items()}
BC_CEIL = BC["ceiling"]
BC_RETRIES = int(config.get("busco_retries", BC.get("retries", ATTEMPTS - 1)))      # `--config busco_retries=1` for the pilot: a job that dies at the walltime must not be repeated at full length
BC_DOWNLOADS = str((ROOT / BC["busco_downloads"]).resolve())
BC_MANIFEST_ROOT = str((ROOT / GENOME_CFG["metapackage_root"]).resolve())

_BC_ROWS = {}


def bc_rows():
    """{genome_acc: row} of the panel (a checkpoint output, read once)."""
    path = checkpoints.bc_panel.get().output.panel
    if path not in _BC_ROWS:
        with open(path, newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        for r in rows:
            r["genome_mb"] = float(r["genome_mb"] or 0)
        _BC_ROWS[path] = {r["genome_acc"]: r for r in rows}
    return _BC_ROWS[path]


def bc_covers(arm, row):
    """Does the arm run on this genome? (`max_genome_mb` 0 = every genome)"""
    limit = float(BC_ARMS[arm].get("max_genome_mb", 0) or 0)
    return limit <= 0 or row["genome_mb"] <= limit


def bc_targets(wildcards):
    return [f"{BC_RUNS}/{arm}/{acc}/{BC_RUN}/full_table.tsv" for acc, row in sorted(bc_rows().items()) for arm in BC_ARMS if bc_covers(arm, row)]


def bc_minutes(arm, acc, attempt=1):
    """Runtime request in minutes: (base + per_mb x genome size) x attempt, capped at the queue limit. A GUESS until the pilot has measured it (RUNBOOK 3h)."""
    a, mb = BC_ARMS[arm], bc_rows()[acc]["genome_mb"]
    return int(min((float(a["base_minutes"]) + float(a["minutes_per_mb"]) * mb) * attempt, float(BC["max_hours"]) * 60))


def bc_mem_mb(arm, acc, attempt=1):
    a, mb = BC_ARMS[arm], bc_rows()[acc]["genome_mb"]
    return int((float(a["base_mem_mb"]) + float(a["mem_mb_per_mb"]) * mb) * attempt)


def bc_species(arm, acc):
    """Augustus species model of the arm for this genome: a fixed model, or by clade (phylum, else major group, else default)."""
    a = BC_ARMS[arm]
    if a["predictor"] != "augustus":
        return ""
    choice = str(a.get("species", "") or "")
    if choice and choice != "by_clade":
        return choice
    row, table = bc_rows()[acc], BC["augustus_species"]
    return table.get(row.get("phylum", ""), table.get(row.get("major_group", ""), table["default"]))


checkpoint bc_panel:
    """The genome panel: one random genome per family (reference stratum) + the Bin Chicken genomes; a test subset keeps a spread-out part of it."""
    input:
        taxonomy = str((ROOT / GENOME_CFG["taxonomy_mapping"]).resolve()),
        stats = str((ROOT / config["benchmark_panel"]["assembly_stats"]).resolve()),
        manifest = str((ROOT / GENOME_CFG["metapackage_manifest"]).resolve()),
        external = str((ROOT / BC["external_genomes"]).resolve())
    output:
        panel = f"{BC_DIR}/panel.tsv",
        summary = f"{BC_DIR}/panel_summary.txt"
    params:
        script = str(SCRIPTS_DIR / "busco_panel.py"),
        root = BC_MANIFEST_ROOT,
        args = (f"--seed {BC['seed']} --min-mb {BC['min_genome_mb']} --max-mb {BC['max_genome_mb']} --min-n50 {BC['min_contig_n50']} --external-n {BC['external_n']}"
                + (" --include-unresolved" if str(BC["include_unresolved"]).lower() not in ("false", "0", "no", "") else "")
                + (" --skip-phyla " + " ".join(config["skip_phyla"]) if str(BC.get("skip_animals_and_land_plants", False)).lower() not in ("false", "0", "no", "") else "")
                + (f" --test --test-families {BC['test_families']} --test-external {BC['test_external']} --test-max-mb {BC['test_max_genome_mb']}" if TEST else ""))
    localrule: True
    log:
        log_path("bc_panel")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} select --taxonomy {input.taxonomy} --stats {input.stats} --manifest {input.manifest} --root {params.root} "
        "--external {input.external} --out {output.panel} --summary {output.summary} {params.args}"


rule bc_run:
    """BUSCO on one genome with one predictor (scratch dir, condensed result, cost.json with wall / CPU / memory)."""
    input:
        table = lambda w: checkpoints.bc_panel.get().output.panel,      # the params and resources below read it: a cluster job re-parses the workflow for this rule only, so it must be an input
        genome = lambda w: bc_rows()[w.acc]["genome_path"],
        lineage = ancient(f"{BC_DOWNLOADS}/lineages/{BC_LINEAGE}/dataset.cfg")
    output:
        table = f"{BC_RUNS}/{{arm}}/{{acc}}/{BC_RUN}/full_table.tsv",
        cost = f"{BC_RUNS}/{{arm}}/{{acc}}/cost.json"
    wildcard_constraints:
        arm = "|".join(map(re.escape, BC_ARMS)),
        acc = "[^/]+"
    params:
        script = str(SCRIPTS_DIR / "busco_compare_run.py"),
        predictor = lambda w: BC_ARMS[w.arm]["predictor"],
        species = lambda w: ("--augustus-species " + bc_species(w.arm, w.acc)) if bc_species(w.arm, w.acc) else "",
        out_dir = lambda w: f"{BC_RUNS}/{w.arm}/{w.acc}",
        lineage = BC_LINEAGE,
        downloads = BC_DOWNLOADS,
        version = BC["busco_version"]
    threads: lambda w: int(BC_ARMS[w.arm]["threads"])
    retries: BC_RETRIES
    resources:
        mem_mb = lambda w, attempt: bc_mem_mb(w.arm, w.acc, attempt),
        runtime = lambda w, attempt: bc_minutes(w.arm, w.acc, attempt),
        last_attempt = lambda w, attempt: int(attempt > BC_RETRIES)          # 1 on the final attempt: a failure is then recorded instead of raised
    log:
        log_path("bc_run", "arm", "acc")
    conda:
        env("busco")
    shell:
        "exec > {log} 2>&1; python {params.script} --input {input.genome} --acc {wildcards.acc} --predictor {params.predictor} --out-dir {params.out_dir} "
        "--lineage {params.lineage} --download-path {params.downloads} --threads {threads} --expect-version {params.version} "
        "{params.species} $([ {resources.last_attempt} = 1 ] && echo --record-failure || true)"


rule bc_collect:
    """All results in long tables: summary (one row per genome x predictor, with cost), markers_long (one row per gene), cost."""
    input:
        panel = f"{BC_DIR}/panel.tsv",
        runs = bc_targets
    output:
        summary = f"{BC_DIR}/summary.tsv",
        markers = f"{BC_DIR}/markers_long.tsv",
        cost = f"{BC_DIR}/cost.tsv"
    params:
        script = str(SCRIPTS_DIR / "busco_compare.py"),
        runs = f"{BC_RUNS}",
        out_dir = BC_DIR,
        predictors = " ".join(BC_ARMS),
        lineage = BC_LINEAGE
    localrule: True
    log:
        log_path("bc_collect")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} collect --panel {input.panel} --runs {params.runs} --out-dir {params.out_dir} --predictors {params.predictors} --lineage {params.lineage}"


# --- ceiling: BUSCO on the published proteome of panel genomes that have one (network; run by name, see RUNBOOK 3h) ---------------------------------
rule bc_refseq_summary:
    """NCBI RefSeq assembly summary of a group: which assemblies have a published annotation, and where its proteins are."""
    output:
        f"{BC_ROOT}/ceiling/refseq/assembly_summary_{{group}}.txt"
    wildcard_constraints:
        group = "[a-z_]+"
    params:
        url = lambda w: BC_CEIL["refseq_summary_url"].format(group=w.group),
        script = str(SCRIPTS_DIR / "fetch_file.py")
    retries: ATTEMPTS - 1
    localrule: True
    log:
        log_path("bc_refseq_summary", "group")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {params.url} {output} --min-bytes 10000"


checkpoint bc_ceiling_list:
    """Panel genomes that have a published proteome (P10K protein URL, or a RefSeq assembly whose GenBank twin is the genome), with the URL."""
    input:
        panel = f"{BC_DIR}/panel.tsv",
        refseq = expand(f"{BC_ROOT}/ceiling/refseq/assembly_summary_{{group}}.txt", group=BC_CEIL["refseq_groups"])
    output:
        table = f"{BC_DIR}/ceiling_list.tsv"
    params:
        script = str(SCRIPTS_DIR / "busco_panel.py"),
        p10k = str((ROOT / BC_CEIL["p10k_meta"]).resolve())
    localrule: True
    log:
        log_path("bc_ceiling_list")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} ceiling --panel {input.panel} --p10k {params.p10k} --refseq {input.refseq} --out {output.table}"


_BC_CEIL_ROWS = {}


def bc_ceiling_rows():
    path = checkpoints.bc_ceiling_list.get().output.table
    if path not in _BC_CEIL_ROWS:
        with open(path, newline="", encoding="utf-8") as handle:
            _BC_CEIL_ROWS[path] = {r["genome_acc"]: r for r in csv.DictReader(handle, delimiter="\t")}
    return _BC_CEIL_ROWS[path]


def bc_ceiling_targets(wildcards):
    return [f"{BC_CEIL_RUNS}/{acc}/{BC_RUN}/full_table.tsv" for acc in sorted(bc_ceiling_rows())]


rule bc_proteome:
    """Download the published proteome of a panel genome."""
    input:
        table = lambda w: checkpoints.bc_ceiling_list.get().output.table
    output:
        f"{BC_ROOT}/ceiling/proteomes/{{acc}}.faa.gz"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        url = lambda w: bc_ceiling_rows()[w.acc]["protein_url"],
        script = str(SCRIPTS_DIR / "fetch_file.py"),
        min_bytes = int(config.get("min_download_bytes", 1))
    retries: ATTEMPTS - 1
    resources:
        orthodb_conn = 1,
        mem_mb = 1000,
        runtime = "1h"
    log:
        log_path("bc_proteome", "acc")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {params.url} {output} --min-bytes {params.min_bytes}"


rule bc_ceiling_run:
    """BUSCO -m proteins on the published proteome: the markers that can be found at all."""
    input:
        proteome = f"{BC_ROOT}/ceiling/proteomes/{{acc}}.faa.gz",
        lineage = ancient(f"{BC_DOWNLOADS}/lineages/{BC_LINEAGE}/dataset.cfg")
    output:
        table = f"{BC_CEIL_RUNS}/{{acc}}/{BC_RUN}/full_table.tsv",
        cost = f"{BC_CEIL_RUNS}/{{acc}}/cost.json"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        script = str(SCRIPTS_DIR / "busco_compare_run.py"),
        out_dir = lambda w: f"{BC_CEIL_RUNS}/{w.acc}",
        lineage = BC_LINEAGE,
        downloads = BC_DOWNLOADS,
        version = BC["busco_version"]
    threads: int(BC_CEIL["threads"])
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, attempt: int(BC_CEIL["mem_mb"]) * attempt,
        runtime = lambda w, attempt: int(BC_CEIL["base_minutes"]) * attempt,
        last_attempt = lambda w, attempt: int(attempt >= ATTEMPTS)
    log:
        log_path("bc_ceiling_run", "acc")
    conda:
        env("busco")
    shell:
        "exec > {log} 2>&1; python {params.script} --input {input.proteome} --acc {wildcards.acc} --mode proteins --out-dir {params.out_dir} "
        "--lineage {params.lineage} --download-path {params.downloads} --threads {threads} --expect-version {params.version} "
        "$([ {resources.last_attempt} = 1 ] && echo --record-failure || true)"


rule bc_compare:
    """Per-marker occupancy and the agreement between predictors (same locus, similar protein); with the ceiling switch, each predictor against the proteome result."""
    input:
        panel = f"{BC_DIR}/panel.tsv",
        markers = f"{BC_DIR}/markers_long.tsv",
        ceiling = lambda w: bc_ceiling_targets(w) if BC_CEILING else []
    output:
        occupancy = f"{BC_DIR}/occupancy.tsv",
        agreement = f"{BC_DIR}/agreement.tsv"
    params:
        script = str(SCRIPTS_DIR / "busco_compare.py"),
        runs = BC_RUNS,
        out_dir = BC_DIR,
        predictors = " ".join(BC_ARMS),
        lineage = BC_LINEAGE,
        ceiling = f"--ceiling-dir {BC_CEIL_RUNS}" if BC_CEILING else "",
        similarity = BC_CEIL["min_similarity"]
    threads: 1
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, attempt: 8000 * attempt,
        runtime = lambda w, attempt: "2h"
    log:
        log_path("bc_compare")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} compare --panel {input.panel} --runs {params.runs} --markers {input.markers} --out-dir {params.out_dir} "
        "--predictors {params.predictors} --lineage {params.lineage} --min-similarity {params.similarity} {params.ceiling}"


rule bc_phase2_sizes:
    """Sizes of the genomes phase 2 still has to run (manifest without TSA, minus the genomes that already have a BUSCO result): the cost projection is made for them."""
    input:
        manifest = ancient(str((ROOT / GENOME_CFG["metapackage_manifest"]).resolve())),
        stats = ancient(str((ROOT / config["benchmark_panel"]["assembly_stats"]).resolve())),
        taxonomy = ancient(str((ROOT / GENOME_CFG["taxonomy_mapping"]).resolve()))
    output:
        f"{BC_ROOT}/phase2_genomes.tsv"
    params:
        script = str(SCRIPTS_DIR / "busco_compare.py"),
        root = BC_MANIFEST_ROOT,
        lineage = BC_LINEAGE
    localrule: True
    log:
        log_path("bc_phase2_sizes")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} phase2 --manifest {input.manifest} --root {params.root} --stats {input.stats} --taxonomy {input.taxonomy} --out {output} --lineage {params.lineage}"


rule busco_predictor_notebook:
    """Executed notebook (template: notebooks/busco_predictor.ipynb): tables and figures are saved next to it, so the result stays readable without rerunning."""
    input:
        template = str(ROOT / "notebooks" / "busco_predictor.ipynb"),
        panel = f"{BC_DIR}/panel.tsv",
        summary = f"{BC_DIR}/summary.tsv",
        cost = f"{BC_DIR}/cost.tsv",
        occupancy = f"{BC_DIR}/occupancy.tsv",
        agreement = f"{BC_DIR}/agreement.tsv",
        phase2 = f"{BC_ROOT}/phase2_genomes.tsv",
        ceiling = lambda w: bc_ceiling_targets(w) if BC_CEILING else []
    output:
        notebook = f"{BC_NOTEBOOK_DIR}/busco_predictor.ipynb"
    params:
        notebook = str(ROOT / "notebooks" / "busco_predictor.ipynb"),
        nb_params = lambda w: {
            "label": "test subset (pilot)" if TEST else "full panel",
            "bc_dir": str((ROOT / BC_DIR).resolve()),
            "phase2": str((ROOT / BC_ROOT / "phase2_genomes.tsv").resolve()),
            "out_dir": str((ROOT / BC_NOTEBOOK_DIR / "tables").resolve()),
            "narrative_dir": str(TREE_SCRIPTS),
            "scripts_dir": str(SCRIPTS_DIR),
            "has_ceiling": bool(BC_CEILING),
            "baseline": "miniprot",
            "skip_phyla": list(config["skip_phyla"]) if str(BC.get("skip_animals_and_land_plants", False)).lower() not in ("false", "0", "no", "") else [],
            "config": {k: BC[k] for k in ("pass_thresholds", "decision", "bootstrap", "max_hours", "seed", "busco_version", "lineage")} | {"arms": BC_ARMS},
        }
    threads: 1
    retries: ATTEMPTS - 1
    resources:
        mem_mb = 8000,
        runtime = "2h"
    log:
        log_path("busco_predictor_notebook")
    conda:
        env("notebook")
    script:
        str(TREE_SCRIPTS / "run_notebook.py")
