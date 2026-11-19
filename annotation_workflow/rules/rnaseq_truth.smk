# RNA-seq splice-junction truth for the benchmark panel genomes (TODO V3, B4). Included by ../benchmarks/annotator.smk; run by name, e.g.
#   serpent -s benchmarks/annotator.smk outputs/benchmark_panel/truth/<genome_acc>/judge_truth.tsv
# Per genome (a row of outputs/benchmark_panel/panel.tsv): plan the runs (rnaseq_truth.py plan), build a HISAT2 index, align every run of the evidence and
# judge sets (the FASTQ files are downloaded to a temporary folder, reduced to a junction table and deleted), merge per set, and make the truth.
# Needs the pixi env `rnaseq` (hisat2) and network access to ENA.

RT = config["rnaseq_truth"]
RT_DIR = f"{BP['out_dir']}/truth"
RT_ENV = env("rnaseq")
RT_SCRIPT = str(SCRIPTS_DIR / "rnaseq_truth.py")

_RT_PANEL = {}
# no tool uses RNA-seq, so the evidence set need not be aligned (the report then has no reproducibility columns); always so for the panel A and per-phylum runs (a genome with one study cannot have both sets)
RT_JUDGE_ONLY = PANEL_A or PER_PHYLUM or str(RT.get("judge_only", False)).strip().lower() not in ("false", "0", "no", "n", "")
RT_GENOMES = RT.get("genomes", "benchmark")        # which genomes get an RNA-seq truth: "benchmark" = the genomes of the annotator benchmark (genomes.tsv), "panel" = panels A and B


def rt_table():
    """Path of the genome table the truth is built for (a checkpoint output, so using it waits for the checkpoint)."""
    if RT_GENOMES == "panel":
        return checkpoints.benchmark_panel.get().output.panel
    return checkpoints.benchmark_genomes.get().output.table


def rt_panel_row(acc):
    """Row of the genome table (read once)."""
    path = rt_table()
    if path not in _RT_PANEL:
        with open(path, newline="", encoding="utf-8") as handle:
            _RT_PANEL[path] = {r["genome_acc"]: r for r in csv.DictReader(handle, delimiter="\t")}
    return _RT_PANEL[path][acc]


def rt_species_taxid(acc):
    """ENA is searched by species: the genome's tax id is rolled up to its species (species_of_taxid.tsv of the truth-source scan)."""
    taxid = rt_panel_row(acc)["taxid"]
    with open(ROOT / BP["scan_dir"] / "species_of_taxid.tsv", newline="", encoding="utf-8") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["taxid"] == taxid:
                return r["species_taxid"]
    return taxid


def rt_runs(acc, chosen_set):
    """Runs of a set (evidence / judge) of a genome; waits for the plan."""
    path = checkpoints.rt_plan.get(acc=acc).output.runs
    with open(path, newline="", encoding="utf-8") as handle:
        return [r["run"] for r in csv.DictReader(handle, delimiter="\t") if r["set"] == chosen_set]


def rt_has_truth(acc):
    """Does the plan of this genome have both an evidence and a judge set (only a judge set with `rnaseq_truth.judge_only`)? A species with no (or only one) usable
    run cannot get an independent truth. Genomes in `benchmark.rna_exclude`, and of the phyla in `benchmark.panel_a_exclude_phyla` (trans-splicing, introns below the aligner's minimum), never get one: nothing is planned or aligned."""
    if acc in BM_RNA_EXCLUDE or rt_panel_row(acc).get("phylum") in BM.get("panel_a_exclude_phyla", []):      # the phyla of panel A's exclusion: trans-splicing, introns of 15-25 bp
        return False
    return bool(rt_runs(acc, "judge")) and (RT_JUDGE_ONLY or bool(rt_runs(acc, "evidence")))


checkpoint rt_plan:
    """Which public RNA-seq runs of the species go to the evidence set and which to the judge set (never the same study / sample)."""
    input:
        panel = lambda w: rt_table()
    output:
        runs = f"{RT_DIR}/{{acc}}/runs.tsv"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        taxid = lambda w: rt_species_taxid(w.acc),
        args = (f"--min-gbp {RT['min_gbp']} --max-gbp-set {RT['test_max_gbp_set'] if TEST else RT['max_gbp_set']} "
                f"--max-runs-set {RT['test_max_runs_set'] if TEST else RT['max_runs_set']} --seed {RT['seed']}")
    retries: ATTEMPTS - 1
    resources:
        runtime = "1h"
    log:
        log_path("rt_plan", "acc")
    shell:
        "exec > {log} 2>&1; {PYTHON} {RT_SCRIPT} plan --taxid {params.taxid} --out {output.runs} {params.args}"


rule rt_index:
    """HISAT2 index of the genome."""
    input:
        panel = lambda w: rt_table()
    output:
        marker = f"{RT_DIR}/{{acc}}/index/genome.1.ht2"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        genome = lambda w: rt_panel_row(w.acc)["genome_path"],
        env = RT_ENV
    threads: int(RT["threads"])
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, attempt: 16000 * attempt,
        runtime = lambda w, attempt: f"{2 * attempt}h"
    log:
        log_path("rt_index", "acc")
    shell:
        "exec > {log} 2>&1; test -x {params.env}/bin/hisat2-build || {{ echo 'pixi env rnaseq missing: run pixi install --all'; exit 1; }}; "
        "d=$(mktemp -d); zcat -f {params.genome} > $d/genome.fa; "
        "{params.env}/bin/hisat2-build -p {threads} -q $d/genome.fa {RT_DIR}/{wildcards.acc}/index/genome; rm -rf $d"


rule rt_align:
    """Align one run and keep only its splice junctions (the FASTQ files are deleted)."""
    input:
        runs = f"{RT_DIR}/{{acc}}/runs.tsv",
        index = f"{RT_DIR}/{{acc}}/index/genome.1.ht2"
    output:
        f"{RT_DIR}/{{acc}}/junctions/{{run}}.tsv"
    wildcard_constraints:
        acc = "[^/]+", run = "[A-Za-z0-9]+"
    params:
        fetch = str(SCRIPTS_DIR / "fetch_file.py"),
        args = RT["hisat2_args"],
        env = RT_ENV
    threads: int(RT["align_threads"])
    retries: ATTEMPTS - 1
    resources:
        ena_conn = 1,                      # downloads from ENA at once: run with `--resources ena_conn=8` (ENA throttles heavy parallel use)
        mem_mb = lambda w, attempt: int(RT["align_mem_mb"]) * attempt,
        runtime = lambda w, attempt: rt_align_minutes(w.acc, w.run, attempt)
    log:
        log_path("rt_align", "acc", "run")
    shell:
        "exec > {log} 2>&1; set -o pipefail; test -x {params.env}/bin/hisat2 || {{ echo 'pixi env rnaseq missing: run pixi install --all'; exit 1; }}; "
        "d=$(mktemp -d); ins=''; "
        "while IFS=$'\\t' read -r kind url md5; do "
        "  {PYTHON} {params.fetch} $url $d/$kind.fastq.gz --min-bytes 1000 $([ -n \"$md5\" ] && echo --md5 $md5) || exit 1; "
        "  case $kind in 1) ins=\"$ins -1 $d/1.fastq.gz\";; 2) ins=\"$ins -2 $d/2.fastq.gz\";; U) ins=\"$ins -U $d/U.fastq.gz\";; esac; "
        "done < <({PYTHON} {RT_SCRIPT} urls {input.runs} {wildcards.run}); [ -n \"$ins\" ] || {{ echo 'no FASTQ files for the run'; exit 1; }}; "
        "{params.env}/bin/hisat2 -p {threads} {params.args} -x {RT_DIR}/{wildcards.acc}/index/genome $ins | {PYTHON} {RT_SCRIPT} sam - {output}; rm -rf $d"


def rt_run_gbp(acc, run):
    """Gbp of one run of the plan (the alignment time follows the amount of data)."""
    with open(checkpoints.rt_plan.get(acc=acc).output.runs, newline="", encoding="utf-8") as handle:
        return next(float(r["gbp"]) for r in csv.DictReader(handle, delimiter="\t") if r["run"] == run)


def rt_align_minutes(acc, run, attempt=1):
    """Measured on 22 alignments (Nov 2026, 0.7-17.5 Gbp each): 8-34 wall-min per Gbp, mostly the download (CPU time is a third of it), max 200 min for 17.5 Gbp."""
    return int(min((RT["align_base_minutes"] + RT["align_minutes_per_gbp"] * rt_run_gbp(acc, run)) * 1.0, 2880 / attempt) * attempt)


def rt_set_input(chosen_set):
    return lambda w: [f"{RT_DIR}/{w.acc}/junctions/{run}.tsv" for run in rt_runs(w.acc, chosen_set)]


rule rt_set_junctions:
    """Junctions of all runs of a set, summed."""
    input:
        lambda w: rt_set_input(w.set)(w)
    output:
        f"{RT_DIR}/{{acc}}/{{set}}_junctions.tsv"
    wildcard_constraints:
        acc = "[^/]+", set = "evidence|judge"
    localrule: True
    log:
        log_path("rt_set_junctions", "acc", "set")
    shell:
        "exec > {log} 2>&1; {PYTHON} {RT_SCRIPT} merge {input} --out {output}"


rule rt_truth:
    """The truth junctions of a set: enough reads in enough runs, with the splice motif. `judge_truth.tsv` is the benchmark's intron truth."""
    input:
        junctions = f"{RT_DIR}/{{acc}}/{{set}}_junctions.tsv",
        panel = lambda w: rt_table()
    output:
        f"{RT_DIR}/{{acc}}/{{set}}_truth.tsv"
    wildcard_constraints:
        acc = "[^/]+", set = "evidence|judge"
    params:
        genome = lambda w: rt_panel_row(w.acc)["genome_path"],
        args = f"--min-reads {RT['min_reads']} --min-runs {RT['min_runs']}" + (" --canonical-only" if RT["canonical_only"] else "")
    localrule: True
    log:
        log_path("rt_truth", "acc", "set")
    shell:
        "exec > {log} 2>&1; {PYTHON} {RT_SCRIPT} truth {input.junctions} {output} --genome {params.genome} {params.args}"


rule rt_report:
    """How good is the truth of a genome? Size, depth, motifs, reproducibility between the evidence and judge runs, agreement with the published annotation."""
    input:
        evidence = lambda w: [] if RT_JUDGE_ONLY else [f"{RT_DIR}/{w.acc}/evidence_junctions.tsv"],
        judge = f"{RT_DIR}/{{acc}}/judge_junctions.tsv",
        truth = f"{RT_DIR}/{{acc}}/judge_truth.tsv",
        reference = lambda w: [f"{BM_DIR}/reference/{w.acc}.gff.gz"] if RT_GENOMES == "benchmark" and bm_annotated(w.acc) else []
    output:
        f"{RT_DIR}/{{acc}}/truth_report.tsv"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        reference = lambda w, input: f"--reference {input.reference[0]}" if input.reference else "",
        evidence = lambda w, input: f"--evidence {input.evidence[0]}" if input.evidence else "",
        min_reads = RT["min_reads"]
    localrule: True
    log:
        log_path("rt_report", "acc")
    shell:
        "exec > {log} 2>&1; {PYTHON} {RT_SCRIPT} report {params.evidence} --judge {input.judge} --truth {input.truth} {params.reference} "
        "--min-reads {params.min_reads} --genome {wildcards.acc} --out {output}"


def rt_report_targets(wildcards):
    """Reports of the genomes that have an evidence and a judge set (the others have no independent RNA-seq truth and are left out)."""
    return [f"{RT_DIR}/{acc}/truth_report.tsv" for acc in sorted(bm_rows() if RT_GENOMES == "benchmark" else {}) if rt_has_truth(acc)]


rule rt_report_all:
    """The truth reports of all benchmark genomes in one table."""
    input:
        rt_report_targets
    output:
        f"{RT_DIR}/truth_reports.tsv"
    localrule: True
    run:
        rows = []
        for path in input:
            with open(path, newline="", encoding="utf-8") as handle:
                rows += list(csv.DictReader(handle, delimiter="\t"))
        columns = list(dict.fromkeys(k for r in rows for k in r))
        with open(output[0], "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", restval="")
            writer.writeheader()
            writer.writerows(rows)
