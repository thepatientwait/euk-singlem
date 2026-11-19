# Annotator benchmark v2, additions for the DB-annotation decision (PLAN_db_annotation_by_dec2.md). Included by ../benchmarks/annotator.smk after rnaseq_truth.smk.
#   bm_proteome   a tool's gene models -> predicted proteome (scripts/predicted_proteome.py)
#   bm_busco      BUSCO in protein mode on that proteome (reference-free completeness) and on the published proteome (ceiling); the same BUSCO env / script as the
#                 BUSCO head-to-head (busco_compare_run.py --mode proteins), nothing of that subworkflow is changed
#   bm_scaling    CPU time and memory of a homology-based tool against the number of reference proteins (one genome, a few sizes of `markers/references.faa`)
# The tables are collected by bm_collect (benchmark.smk) and read by the notebook (annotator_benchmark.ipynb, sections 5-7).

BM_BUSCO_DOWNLOADS = str((ROOT / config["busco_compare"]["busco_downloads"]).resolve())
BM_BUSCO_LINEAGE = config["busco_compare"]["lineage"]
BM_BUSCO_VERSION = config["busco_compare"]["busco_version"]


def _genome_mb(path):
    """Sequence size in Mb of a genome file (a .gz holds ~3.2x fewer bytes than the sequence); 100 if the file cannot be read."""
    try:
        return os.path.getsize(path) / 1e6 * (3.2 if str(path).endswith(".gz") else 1.0)
    except OSError:
        return 100.0


rule bm_proteome:
    """Translate the CDS of a tool's gene models (one per gene, overlapping duplicates reduced): the input of BUSCO's protein mode."""
    input:
        table = lambda w: checkpoints.benchmark_genomes.get().output.table,
        genome = lambda w: bm_rows()[w.acc]["genome_path"],
        gff = f"{BM_DIR}/results/{{acc}}/{{tool}}.gff.gz"
    output:
        faa = f"{BM_DIR}/results/{{acc}}/{{tool}}.faa.gz",
        stats = f"{BM_DIR}/results/{{acc}}/{{tool}}.proteome.json"
    wildcard_constraints:
        acc = "[^/]+", tool = "|".join(BM_TOOLS)
    params:
        script = str(SCRIPTS_DIR / "predicted_proteome.py")
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, input, attempt: int((2000 + 6 * _genome_mb(input.genome)) * attempt),
        runtime = "1h"
    log:
        log_path("bm_proteome", "acc", "tool")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} {input.genome} {input.gff} {output.faa} --stats {output.stats}"


rule bm_busco:
    """BUSCO -m proteins (eukaryota_odb12, offline) on a tool's predicted proteome, or on the published proteome (`published`): how many of the lineage's markers it contains."""
    input:
        proteome = lambda w: f"{BM_DIR}/reference/{w.acc}.faa.gz" if w.tool == "published" else f"{BM_DIR}/results/{w.acc}/{w.tool}.faa.gz",
        lineage = ancient(f"{BM_BUSCO_DOWNLOADS}/lineages/{BM_BUSCO_LINEAGE}/dataset.cfg")
    output:
        table = f"{BM_DIR}/results/{{acc}}/{{tool}}.busco/{BM_BUSCO_RUN}/full_table.tsv",
        cost = f"{BM_DIR}/results/{{acc}}/{{tool}}.busco/cost.json"
    wildcard_constraints:
        acc = "[^/]+", tool = "published|" + "|".join(BM_TOOLS)
    params:
        script = str(SCRIPTS_DIR / "busco_compare_run.py"),
        out_dir = lambda w: f"{BM_DIR}/results/{w.acc}/{w.tool}.busco"
    threads: 2
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, attempt: 4000 * attempt,
        runtime = lambda w, attempt: 60 * attempt,
        last_attempt = lambda w, attempt: int(attempt >= ATTEMPTS)
    log:
        log_path("bm_busco", "acc", "tool")
    conda:
        env("busco")
    shell:
        "exec > {log} 2>&1; python {params.script} --input {input.proteome} --acc {wildcards.acc} --mode proteins --out-dir {params.out_dir} "
        "--lineage {BM_BUSCO_LINEAGE} --download-path {BM_BUSCO_DOWNLOADS} --threads {threads} --expect-version {BM_BUSCO_VERSION} "
        "$([ {resources.last_attempt} = 1 ] && echo --record-failure || true)"


def bm_scaling_targets(wildcards):
    acc = BM["scaling_genome"]
    return [f"{BM_DIR}/scaling/{acc}/{tool}_{n}.n" for tool in BM["scaling_tools"] for n in BM["scaling_n"]]


rule bm_scaling:
    """Cost of a homology-based tool against the number of reference proteins: one genome, a subsample of all marker references of ~N proteins (`serpent <target>`;
    the time and memory are the `benchmark:` file next to the output, the number of proteins actually used is in the output)."""
    input:
        table = lambda w: checkpoints.benchmark_genomes.get().output.table,
        genome = lambda w: bm_rows()[w.acc]["genome_path"],
        refs = f"{ANN}/markers/references.faa"
    output:
        f"{BM_DIR}/scaling/{{acc}}/{{tool}}_{{n}}.n"
    wildcard_constraints:
        acc = "[^/]+", tool = "miniprot|metaeuk", n = "[0-9]+"
    params:
        sub = str(SCRIPTS_DIR / "subsample_fasta.py"),
        place = str(SCRIPTS_DIR / "orthodb_place.py"),
        miniprot = MINIPROT,
        metaeuk = env("annotate") + "/bin/metaeuk",
        cov = MARKERS["min_coverage"], frag = MARKERS["min_fragment"]
    threads: int(BM["threads"])
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, input, attempt: placement_mem_mb(input.genome, attempt) * (3 if w.tool == "metaeuk" else 1),
        runtime = lambda w, input, attempt: f"{(4 if w.tool == 'metaeuk' else 2) * attempt * (1 + int(w.n) // 20000)}h"
    benchmark:
        f"{BM_DIR}/scaling/{{acc}}/{{tool}}_{{n}}.time.tsv"
    log:
        log_path("bm_scaling", "acc", "tool", "n")
    shell:
        "exec > {log} 2>&1; d=$(mktemp -d); {PYTHON} {params.sub} {input.refs} $d/refs.faa {wildcards.n} > {output}; "
        "if [ {wildcards.tool} = miniprot ]; then "
        "{PYTHON} {params.place} {input.genome} $d/refs.faa $d/run --threads {threads} --min-coverage {params.cov} --min-fragment {params.frag} --miniprot {params.miniprot}; "
        "else zcat -f {input.genome} > $d/genome.fa; {params.metaeuk} easy-predict $d/genome.fa $d/refs.faa $d/out $d/tmp --threads {threads}; fi; rm -rf $d"
