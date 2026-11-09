# Marker discovery from the genomes themselves (included by ../snakefile after benchmark.smk).
#   discovery set (up to 3 genera per family, one genome per genus)
#   -> genome-wide gene prediction (Augustus) -> proteins -> DIAMOND against the OrthoDB eukaryote OG sequences -> OG per protein
#   -> OGs that are present, single-copy and conserved within families, per clade  == the candidate list.
# With `markers.candidate_source: discovery` this list replaces the candidates taken from OrthoDB's tables alone (og_candidates), and the rest of
# the workflow (reference proteins, placement in every genome, QC, greedy selection) is unchanged. Run it by name first:
#   serpent <ANN>/discovery/candidates.tsv      (ANN = outputs/annotation, or outputs/annotation/test_subset with --config test_subset=true)

DISC = config["discovery"]
DISC_DIR = f"{ANN}/discovery"
DISCOVERY = MARKERS.get("candidate_source", "orthodb") == "discovery"
DISC_SCRIPT = str(SCRIPTS_DIR / "discover_markers.py")
_DISC_ROWS = {}


def disc_rows():
    """{genome_acc: row} of the discovery set (a checkpoint output, read once)."""
    path = checkpoints.discovery_panel.get().output.panel
    if path not in _DISC_ROWS:
        with open(path, newline="", encoding="utf-8") as handle:
            _DISC_ROWS[path] = {r["genome_acc"]: r for r in csv.DictReader(handle, delimiter="\t")}
    return _DISC_ROWS[path]


def disc_targets(wildcards):
    return [f"{DISC_DIR}/{acc}/og_assign.tsv" for acc in sorted(disc_rows())]


def disc_augustus_minutes(acc, attempt=1):
    """Augustus is single-threaded: measured 1.2-1.7 min per Mb on 12 genomes (Nov 2026); a fixed part plus `augustus_minutes_per_mb` per Mb, times the attempt."""
    mb = float(disc_rows()[acc]["genome_mb"])
    return int(min(DISC["augustus_base_minutes"] + DISC["augustus_minutes_per_mb"] * mb, 2880 / attempt) * attempt)


def disc_diamond_minutes(acc, attempt=1):
    """DIAMOND time grows with the number of predicted proteins, i.e. the genome size (about 300 genes per Mb in a fungus): a fixed part plus a part per Mb.
    NOT measured yet: after the test-subset run read the real times with env_predictors/tools/resource_history.py-style accounting and set the config."""
    mb = float(disc_rows()[acc]["genome_mb"])
    return int(min(DISC["diamond_base_minutes"] + DISC["diamond_minutes_per_mb"] * mb, 2880 / attempt) * attempt)


checkpoint discovery_panel:
    """The discovery set: every family with an eligible genome, up to `genera_per_family` genera of it, one genome per genus."""
    input:
        genomes = f"{BM_DIR}/all_genomes.tsv",
        scan = str(ROOT / BP["scan_dir"] / "scan.tsv"),
        flags = str(ROOT / BP["scan_dir"] / "annotation_flags.tsv"),
        stats = str((ROOT / BP["assembly_stats"]).resolve())
    output:
        panel = f"{DISC_DIR}/panel.tsv",
        summary = f"{DISC_DIR}/panel_summary.txt"
    params:
        script = str(SCRIPTS_DIR / "benchmark_panel.py"),
        args = (f"--genera-per-family {DISC['genera_per_family']} --seed {DISC['seed']} --min-mb {BP['min_genome_mb']} --max-mb {BP['max_genome_mb']} "
                f"--min-n50 {BP['min_contig_n50']} --max-families {int(DISC['test_families']) if TEST else int(DISC['max_families'])}")
    localrule: True
    log:
        log_path("discovery_panel")
    shell:
        "exec > {log} 2>&1; {PYTHON} {params.script} discovery --scan {input.scan} --flags {input.flags} --stats {input.stats} "
        "--genomes {input.genomes} --out {output.panel} --summary {output.summary} {params.args}"


rule disc_augustus:
    """Genome-wide gene prediction with Augustus (closest available species model of the genome's refset); proteins are in the GFF comments."""
    input:
        panel = ancient(f"{DISC_DIR}/panel.tsv")          # only read for the genome path / species model: a new panel must not rerun genomes that are already done
    output:
        gff = f"{DISC_DIR}/{{acc}}/augustus.gff.gz"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        genome = lambda w: disc_rows()[w.acc]["genome_path"],
        species = lambda w: BM["augustus_species"].get(disc_rows()[w.acc]["refset"], BM["augustus_species"]["other"]),
        env = AUGUSTUS_ENV
    threads: 1
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, attempt: int(DISC["augustus_mem_mb"]) * attempt,
        runtime = lambda w, attempt: disc_augustus_minutes(w.acc, attempt)
    benchmark:
        f"{DISC_DIR}/{{acc}}/augustus.time.tsv"
    log:
        log_path("disc_augustus", "acc")
    shell:
        "exec > {log} 2>&1; d=$(mktemp -d); zcat -f {params.genome} > $d/genome.fa; export AUGUSTUS_CONFIG_PATH={params.env}/config; "
        "{params.env}/bin/augustus --species={params.species} --protein=on --gff3=on $d/genome.fa > $d/out.gff && gzip -c $d/out.gff > {output.gff}; rm -rf $d"


rule disc_proteins:
    """The predicted proteins of a genome (ids `<acc>|<gene>`)."""
    input:
        f"{DISC_DIR}/{{acc}}/augustus.gff.gz"
    output:
        f"{DISC_DIR}/{{acc}}/proteins.faa.gz"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        min_length = DISC["min_protein_length"]
    localrule: True
    log:
        log_path("disc_proteins", "acc")
    shell:
        "exec > {log} 2>&1; {PYTHON} {DISC_SCRIPT} augustus-proteins {input} {output} --prefix {wildcards.acc} --min-length {params.min_length}"


rule disc_diamond:
    """Search the predicted proteins against the OrthoDB eukaryote OG sequences (hits are named `<gene>|<og>`)."""
    input:
        proteins = f"{DISC_DIR}/{{acc}}/proteins.faa.gz",
        db = f"{INDEX_DIR}/orthodb_{LEVEL}.dmnd",
        panel = ancient(f"{DISC_DIR}/panel.tsv")          # the run time reads the genome size from it
    output:
        f"{DISC_DIR}/{{acc}}/hits.tsv.gz"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        diamond = env("diamond") + "/bin/diamond",
        mode = DISC["diamond_mode"],
        evalue = DISC["diamond_evalue"],
        targets = DISC["diamond_max_targets"]
    threads: int(DISC["diamond_threads"])
    retries: ATTEMPTS - 1
    resources:
        mem_mb = lambda w, attempt: int(DISC["diamond_mem_mb"]) * attempt,
        runtime = lambda w, attempt: disc_diamond_minutes(w.acc, attempt)
    log:
        log_path("disc_diamond", "acc")
    shell:
        "exec > {log} 2>&1; d=$(mktemp -d); zcat {input.proteins} > $d/p.faa; "
        "{params.diamond} blastp -q $d/p.faa -d {input.db} -o $d/hits.tsv --outfmt 6 qseqid sseqid qlen slen qstart qend sstart send bitscore evalue "
        "{params.mode} --evalue {params.evalue} --max-target-seqs {params.targets} --threads {threads} --tmpdir $d --quiet && gzip -c $d/hits.tsv > {output}; rm -rf $d"


rule disc_assign:
    """One OG per protein (best hit above the cut-offs), and the counts of the genome."""
    input:
        hits = f"{DISC_DIR}/{{acc}}/hits.tsv.gz",
        proteins = f"{DISC_DIR}/{{acc}}/proteins.faa.gz"
    output:
        assign = f"{DISC_DIR}/{{acc}}/og_assign.tsv",
        stats = f"{DISC_DIR}/{{acc}}/assign_stats.tsv"
    wildcard_constraints:
        acc = "[^/]+"
    params:
        args = f"--min-bitscore {DISC['min_bitscore']} --min-qcov {DISC['min_qcov']} --max-evalue {DISC['max_evalue']}"
    localrule: True
    log:
        log_path("disc_assign", "acc")
    shell:
        "exec > {log} 2>&1; {PYTHON} {DISC_SCRIPT} assign {input.hits} {input.proteins} {output.assign} --stats {output.stats} {params.args}"


rule discovery_candidates:
    """Candidate OGs per clade from the discovery genomes: present, single-copy, conserved within families."""
    input:
        panel = f"{DISC_DIR}/panel.tsv",
        assigned = disc_targets
    output:
        candidates = f"{DISC_DIR}/candidates.tsv",
        summary = f"{DISC_DIR}/candidates_summary.txt"
    params:
        refsets = " ".join(f"--refset {name}={','.join(['Eukaryota'] if name == 'other' else clades)}" for name, clades in sorted(REFSETS.items())),
        clades = ",".join(dict.fromkeys(c for clades in REFSETS.values() for c in clades)),
        assign_dir = DISC_DIR,
        args = (f"--min-presence {DISC['min_presence']} --min-single {DISC['min_single']} --min-conservation {DISC['min_conservation']} "
                f"--min-conservation-families {DISC['min_conservation_families']} --min-genomes {DISC['min_genomes']} --per-clade {MARKERS['per_clade']}")
    localrule: True
    log:
        log_path("discovery_candidates")
    shell:
        "exec > {log} 2>&1; {PYTHON} {DISC_SCRIPT} candidates {input.panel} {params.assign_dir} {output.candidates} {params.refsets} "
        "--clades {params.clades} {params.args} --summary {output.summary}"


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
