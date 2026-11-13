# Annotator benchmark (config `benchmark:`; run with --config run_benchmark=true). Included by ../snakefile.
# For genomes with a published annotation: annotate with each tool, compare with the published gene models at the marker genes.

BM = config["benchmark"]
BM_DIR = f"{ANN}/benchmark"


def _flag_bm(name):
    """Boolean setting of the `benchmark:` block, or the command-line switch `--config benchmark_<name>=true` (a `--config` value arrives as a string)."""
    off = ("false", "0", "no", "n", "")
    return str(BM.get(name, False)).strip().lower() not in off or str(config.get(f"benchmark_{name}", False)).strip().lower() not in off
BM_TOOLS = list(BM["tools"])
BENCH = _flag("run_benchmark", False)
AUGUSTUS_ENV = env("annotate")


_BM_ROWS = {}


def bm_rows():
    path = checkpoints.benchmark_genomes.get().output.table
    if path not in _BM_ROWS:
        with open(path, newline="", encoding="utf-8") as handle:
            _BM_ROWS[path] = {r["genome_acc"]: r for r in csv.DictReader(handle, delimiter="\t")}
    return _BM_ROWS[path]


def bm_targets(wildcards):
    return [f"{BM_DIR}/results/{acc}/{tool}.summary.tsv" for acc in sorted(bm_rows()) for tool in BM_TOOLS]


rule benchmark_candidates:
    """The complete genome list (also in a test subset, whose own list keeps only a few genomes per group)."""
    output:
        f"{BM_DIR}/all_genomes.tsv"
    params:
        script = str(SCRIPTS_DIR / "build_genome_list.py"),
        config = str(ROOT / "config" / "config.yaml"),
        root = str(ROOT)
    localrule: True
    log:
        log_path("benchmark_candidates")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {params.config} {output} --root {params.root}"


rule bm_refseq_summary:
    """NCBI RefSeq assembly summary of a group (fungi, protozoa, plant): which genomes have a RefSeq annotation, and where its files are."""
    output:
        f"{BM_DIR}/refseq/assembly_summary_{{group}}.txt"
    wildcard_constraints:
        group = "[a-z]+"
    params:
        url = lambda w: BM["refseq_summary_url"].format(group=w.group),
        script = str(SCRIPTS_DIR / "fetch_file.py")
    retries: ATTEMPTS - 1
    localrule: True
    log:
        log_path("bm_refseq_summary", "group")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {params.url} {output} --min-bytes 10000"


checkpoint benchmark_genomes:
    """Genomes that have a published annotation (P10K, or RefSeq), a few per refset."""
    input:
        genomes = f"{BM_DIR}/all_genomes.tsv",
        refseq = expand(f"{BM_DIR}/refseq/assembly_summary_{{group}}.txt", group=BM.get("refseq_groups", []))
    output:
        table = f"{BM_DIR}/genomes.tsv"
    params:
        script = str(SCRIPTS_DIR / "benchmark_genomes.py"),
        config = str(ROOT / "config" / "config.yaml"),
        p10k = str((ROOT / BM["p10k_meta"]).resolve()),
        per_refset = (int(BM.get("test_genomes_per_refset", 1)) if TEST else int(BM["genomes_per_refset"]))
    localrule: True
    log:
        log_path("benchmark_genomes")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} select {params.config} {input.genomes} {params.p10k} {output.table} --per-refset {params.per_refset}"


BP = config["benchmark_panel"]


checkpoint benchmark_panel:
    """Benchmark v2 genomes: panel A (truth-rich) and panel B (tree-wide), one genome per family. Run by name: `serpent benchmark_panel`."""
    input:
        genomes = f"{BM_DIR}/all_genomes.tsv",
        scan = str(ROOT / BP["scan_dir"] / "scan.tsv"),
        flags = str(ROOT / BP["scan_dir"] / "annotation_flags.tsv"),
        stats = str((ROOT / BP["assembly_stats"]).resolve())
    output:
        panel = str(ROOT / BP["out_dir"] / "panel.tsv"),
        summary = str(ROOT / BP["out_dir"] / "panel_summary.txt")
    params:
        script = str(SCRIPTS_DIR / "benchmark_panel.py"),
        args = (f"--panel-a {BP['panel_a']} --panel-b {BP['panel_b']} --seed {BP['seed']} --min-mb {BP['min_genome_mb']} "
                f"--max-mb {BP['max_genome_mb']} --min-n50 {BP['min_contig_n50']}" + ("" if BP["require_rna"] else " --allow-no-rna"))
    localrule: True
    log:
        log_path("benchmark_panel")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} select --scan {input.scan} --flags {input.flags} --stats {input.stats} --genomes {input.genomes} "
        "--out {output.panel} --summary {output.summary} {params.args}"


rule bm_reference:
    """The published annotation of a benchmark genome: gene models (GFF) and proteins."""
    input:
        table = lambda w: checkpoints.benchmark_genomes.get().output.table          # the params below read it: a cluster job rebuilds only this rule, so it must be an input
    output:
        gff = f"{BM_DIR}/reference/{{acc}}.gff.gz",
        faa = f"{BM_DIR}/reference/{{acc}}.faa.gz",
        contigs = f"{BM_DIR}/reference/{{acc}}.contigs.tsv"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        gff = lambda w: bm_rows()[w.acc]["gff_url"],
        faa = lambda w: bm_rows()[w.acc]["protein_url"],
        genome = lambda w: bm_rows()[w.acc]["genome_path"],
        check = str(SCRIPTS_DIR / "benchmark_genomes.py"),
        script = str(SCRIPTS_DIR / "fetch_file.py"),
        min_bytes = int(config.get("min_download_bytes", 1))
    retries: ATTEMPTS - 1
    resources:
        orthodb_conn = 1,
        runtime = "1h"
    log:
        log_path("bm_reference", "acc")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {params.gff} {output.gff} --min-bytes {params.min_bytes} && "
        "{PYTHON} {params.script} {params.faa} {output.faa} --min-bytes {params.min_bytes} && "
        "{PYTHON} {params.check} contigs {output.gff} {params.genome} {output.contigs}"


rule bm_refs:
    """Reference proteins for the genome's refset, without the genome's own species and genus."""
    input:
        refs = lambda w: f"{ANN}/markers/refsets/{bm_rows()[w.acc]['refset']}.faa",
        species = f"{RAW}/{FILE_NAME['species']}",
        table = lambda w: checkpoints.benchmark_genomes.get().output.table
    output:
        f"{BM_DIR}/refs/{{acc}}.faa"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        script = str(SCRIPTS_DIR / "benchmark_genomes.py"),
        taxid = lambda w: bm_rows()[w.acc]["taxid"] or "0",
        name = lambda w: bm_rows()[w.acc]["name"],
        exclude = BM["exclude"]
    localrule: True
    log:
        log_path("bm_refs", "acc")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} filter-refs {input.refs} {input.species} {output} --taxid {params.taxid} "
        "--name '{params.name}' --exclude {params.exclude}"


rule bm_truth:
    """Marker OGs that the published annotation contains (DIAMOND of the references against the published proteome)."""
    input:
        refs = f"{BM_DIR}/refs/{{acc}}.faa",
        faa = f"{BM_DIR}/reference/{{acc}}.faa.gz",
        gff = f"{BM_DIR}/reference/{{acc}}.gff.gz"
    output:
        f"{BM_DIR}/results/{{acc}}/truth.tsv"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        script = str(SCRIPTS_DIR / "reference_truth.py"),
        coverage = BM["truth_min_coverage"],
        strong = f"--strong-qcov {BM['truth_strong_qcov']} --strong-scov {BM['truth_strong_scov']} --min-score {BM['truth_min_score']} --rbh-ratio {BM['truth_rbh_ratio']}",
        diamond = env("diamond") + "/bin/diamond"
    threads: 4
    retries: ATTEMPTS - 1
    resources:
        mem_mb = 8000,
        runtime = "1h"
    log:
        log_path("bm_truth", "acc")
    shell:
        "exec > {log} 2>&1; d=$(mktemp -d); zcat {input.faa} > $d/proteome.faa; "
        "{PYTHON} {params.script} --diamond {input.refs} $d/proteome.faa {output} --gff {input.gff} --min-coverage {params.coverage} {params.strong} "
        "--threads {threads} --diamond-path {params.diamond}; rm -rf $d"


rule bm_miniprot:
    """miniprot (the placement used by the annotation workflow), default or more sensitive settings."""
    input:
        genome = lambda w: bm_rows()[w.acc]["genome_path"],
        refs = f"{BM_DIR}/refs/{{acc}}.faa"
    output:
        f"{BM_DIR}/results/{{acc}}/{{tool}}.gff.gz"
    wildcard_constraints:
        acc = "[^/]+", tool = "miniprot|miniprot_sensitive"
    params:
        script = str(SCRIPTS_DIR / "orthodb_place.py"),
        extra = lambda w: BM["miniprot_sensitive_args"] if w.tool == "miniprot_sensitive" else "",
        miniprot = MINIPROT,
        cov = MARKERS["min_coverage"], frag = MARKERS["min_fragment"]
    threads: int(BM["threads"])
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, input, attempt: placement_mem_mb(input.genome, attempt),
        runtime = lambda w, input, attempt: f"{placement_hours(input.genome, input.refs, attempt) * (4 if w.tool == 'miniprot_sensitive' else 1)}h"
    benchmark:
        f"{BM_DIR}/results/{{acc}}/{{tool}}.time.tsv"
    log:
        log_path("bm_miniprot", "acc", "tool")
    shell:
        "exec > {log} 2>&1; d=$(mktemp -d); {PYTHON} {params.script} {input.genome} {input.refs} $d/run --threads {threads} "
        "--min-coverage {params.cov} --min-fragment {params.frag} --miniprot {params.miniprot} --miniprot-args '{params.extra}' && "
        "cp $d/run/run_orthodb/models.gff.gz {output}; rm -rf $d"


rule bm_metaeuk:
    """MetaEuk easy-predict against the same reference proteins."""
    input:
        genome = lambda w: bm_rows()[w.acc]["genome_path"],
        refs = f"{BM_DIR}/refs/{{acc}}.faa"
    output:
        f"{BM_DIR}/results/{{acc}}/metaeuk.gff.gz"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        metaeuk = env("annotate") + "/bin/metaeuk"
    threads: int(BM["threads"])
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, attempt: 16000 * attempt,
        runtime = lambda w, attempt: f"{4 * attempt}h"
    benchmark:
        f"{BM_DIR}/results/{{acc}}/metaeuk.time.tsv"
    log:
        log_path("bm_metaeuk", "acc")
    shell:
        "exec > {log} 2>&1; d=$(mktemp -d); zcat -f {input.genome} > $d/genome.fa; "
        "{params.metaeuk} easy-predict $d/genome.fa {input.refs} $d/out $d/tmp --threads {threads} && gzip -c $d/out.gff > {output}; rm -rf $d"


rule bm_augustus:
    """Augustus ab initio (no protein evidence) with the closest available species model."""
    input:
        genome = lambda w: bm_rows()[w.acc]["genome_path"],
        table = lambda w: checkpoints.benchmark_genomes.get().output.table
    output:
        f"{BM_DIR}/results/{{acc}}/augustus.gff.gz"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        species = lambda w: BM["augustus_species"].get(bm_rows()[w.acc]["refset"], BM["augustus_species"]["other"]),
        env = AUGUSTUS_ENV
    threads: 1
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, attempt: 8000 * attempt,
        runtime = lambda w, attempt: f"{12 * attempt}h"
    benchmark:
        f"{BM_DIR}/results/{{acc}}/augustus.time.tsv"
    log:
        log_path("bm_augustus", "acc")
    shell:
        "exec > {log} 2>&1; d=$(mktemp -d); zcat -f {input.genome} > $d/genome.fa; export AUGUSTUS_CONFIG_PATH={params.env}/config; "
        "{params.env}/bin/augustus --species={params.species} --gff3=on $d/genome.fa > $d/out.gff && gzip -c $d/out.gff > {output}; rm -rf $d"


rule bm_compare:
    """Compare one tool's gene models with the published ones at the marker genes."""
    input:
        gff = f"{BM_DIR}/reference/{{acc}}.gff.gz",
        truth = f"{BM_DIR}/results/{{acc}}/truth.tsv",
        pred = f"{BM_DIR}/results/{{acc}}/{{tool}}.gff.gz",
        contigs = f"{BM_DIR}/reference/{{acc}}.contigs.tsv",
        junctions = lambda w: [f"{BP['out_dir']}/truth/{w.acc}/judge_truth.tsv"] if _flag_bm("rnaseq_truth") and rt_has_truth(w.acc) else []
    output:
        per_og = f"{BM_DIR}/results/{{acc}}/{{tool}}.per_og.tsv",
        summary = f"{BM_DIR}/results/{{acc}}/{{tool}}.summary.tsv",
        per_model = f"{BM_DIR}/results/{{acc}}/{{tool}}.per_model.tsv"
    wildcard_constraints:
        acc = "[^/]+", tool = "|".join(BM_TOOLS)
    params:
        script = str(SCRIPTS_DIR / "compare_models.py"),
        overlap = BM["min_overlap"],
        tier = BM["truth_tier"],
        junctions = lambda w, input: f"--junctions {input.junctions}" if input.junctions else ""
    localrule: True
    log:
        log_path("bm_compare", "acc", "tool")
    shell:
        "exec > {log} 2>&1; echo 'junctions: {params.junctions}'; {PYTHON} {params.script} {input.gff} {input.truth} {input.pred} --tool {wildcards.tool} "
        "--min-overlap {params.overlap} --truth-tier {params.tier} --out-per-og {output.per_og} --out-summary {output.summary} "
        "--out-per-model {output.per_model} --contig-check {input.contigs} {params.junctions}"


rule bm_collect:
    """All genomes and tools in four tables: summary, per marker, runtime / memory, and per predicted gene."""
    input:
        genomes = f"{BM_DIR}/genomes.tsv",
        summaries = bm_targets
    output:
        summary = f"{BM_DIR}/summary.tsv",
        per_og = f"{BM_DIR}/per_og.tsv",
        runtime = f"{BM_DIR}/runtime.tsv",
        per_model = f"{BM_DIR}/per_model.tsv"
    params:
        script = str(SCRIPTS_DIR / "collect_benchmark.py"),
        results = f"{BM_DIR}/results"
    localrule: True
    log:
        log_path("bm_collect")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {input.genomes} {params.results} {output.summary} {output.per_og} {output.runtime} {output.per_model}"


rule annotator_benchmark_notebook:
    """Executed benchmark notebook (template: notebooks/annotator_benchmark.ipynb)."""
    input:
        template = str(ROOT / "notebooks" / "annotator_benchmark.ipynb"),
        summary = f"{BM_DIR}/summary.tsv",
        per_og = f"{BM_DIR}/per_og.tsv",
        runtime = f"{BM_DIR}/runtime.tsv"
    output:
        notebook = f"{NOTEBOOK_DIR}/annotator_benchmark.ipynb"
    params:
        notebook = str(ROOT / "notebooks" / "annotator_benchmark.ipynb"),
        nb_params = lambda w: {
            "label": "test subset" if TEST else "all benchmark genomes",
            "benchmark_dir": str((ROOT / BM_DIR).resolve()),
            "out_dir": str((ROOT / NOTEBOOK_DIR / "tables" / "annotator_benchmark").resolve()),
            "narrative_dir": str(TREE_SCRIPTS),
            "pipeline_tool": "miniprot",
        }
    threads: 1
    retries: ATTEMPTS - 1
    resources:
        mem_mb = 4000,
        runtime = "1h"
    log:
        log_path("annotator_benchmark_notebook")
    conda:
        env("notebook")
    script:
        str(TREE_SCRIPTS / "run_notebook.py")
