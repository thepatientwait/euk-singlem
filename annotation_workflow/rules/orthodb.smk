# OrthoDB raw files, eukaryote subset and DIAMOND index (included by ../snakefile and ../benchmarks/*.smk).

# --- getting the raw files ------------------------------------------------------------------------------------
if LOCAL_DIR:
    rule link_orthodb_file:
        """Use a copy of the file that was downloaded by hand (orthodb.local_dir)."""
        output:
            f"{RAW}/{{name}}"
        wildcard_constraints:
            name = "|".join(map(re.escape, FILE_NAME.values()))
        params:
            source = lambda wildcards: str(Path(LOCAL_DIR) / wildcards.name)
        localrule: True
        log:
            log_path("link_orthodb_file", "name")
        shell:
            "exec > {log} 2>&1; test -s {params.source} || {{ echo 'missing or empty: {params.source}'; exit 1; }}; "
            "ln -sf {params.source} {output}"

    if TEST and SEQ_KEY:
        rule head_orthodb_sequences:
            """Test subset: the first bytes of the hand-downloaded sequence file (a truncated gzip stream)."""
            output:
                SEQ_RAW
            params:
                source = str(Path(LOCAL_DIR) / SEQ_NAME),
                nbytes = HEAD_BYTES
            localrule: True
            log:
                log_path("head_orthodb_sequences")
            shell:
                "exec > {log} 2>&1; test -s {params.source} || {{ echo 'missing or empty: {params.source}'; exit 1; }}; "
                "head -c {params.nbytes} {params.source} > {output}"
else:
    rule fetch_orthodb_file:
        """Download one OrthoDB file (resumable, atomic, retried; see scripts/fetch_file.py)."""
        output:
            f"{RAW}/{{name}}"
        wildcard_constraints:
            name = "|".join(map(re.escape, FILE_NAME.values()))
        params:
            url = lambda wildcards: f"{ORTHODB['base_url'].rstrip('/')}/{wildcards.name}",
            md5 = lambda wildcards: (FILES[NAME_TO_KEY[wildcards.name]].get("md5") or ""),
            min_bytes = int(config.get("min_download_bytes", 1)),
            script = str(SCRIPTS_DIR / "fetch_file.py")
        threads: 1
        retries: ATTEMPTS - 1
        resources:
            orthodb_conn = 1,
            mem_mb = 8000,   # written pages count against the cgroup: 1 GB was OOM-killed during the 35 GB download
            runtime = "12h"
        log:
            log_path("fetch_orthodb_file", "name")
        shell:
            "exec > {log} 2>&1; "
            "{PYTHON} {params.script} {params.url} {output} --min-bytes {params.min_bytes} "
            "$([ -n '{params.md5}' ] && echo --md5 {params.md5})"


if not LOCAL_DIR and TEST and SEQ_KEY:
    rule fetch_orthodb_sequence_head:
        """Test subset: only the first bytes of the (35 GB) sequence file, by a ranged request."""
        output:
            SEQ_RAW
        params:
            url = f"{ORTHODB['base_url'].rstrip('/')}/{SEQ_NAME}",
            nbytes = HEAD_BYTES,
            min_bytes = int(config.get("min_download_bytes", 1)),
            script = str(SCRIPTS_DIR / "fetch_file.py")
        threads: 1
        retries: ATTEMPTS - 1
        resources:
            orthodb_conn = 1,
            mem_mb = 1000,
            runtime = "2h"
        log:
            log_path("fetch_orthodb_sequence_head")
        shell:
            "exec > {log} 2>&1; "
            "{PYTHON} {params.script} {params.url} {output} --min-bytes {params.min_bytes} --max-bytes {params.nbytes}"


# --- eukaryote subset -------------------------------------------------------------------------------------------
def _subset_args(wildcards):
    column = FILES[NAME_TO_KEY[wildcards.name]].get("column")
    return "" if column is None else f"--column {int(column)}"


rule orthodb_subset:
    """Keep only the OGs of the chosen level (tables whose `column` is null are copied unchanged)."""
    input:
        f"{RAW}/{{name}}"
    output:
        f"{EUK}/{{name}}"
    wildcard_constraints:
        name = "|".join(map(re.escape, [v["name"] for v in FILES.values() if v.get("kind") != "sequences"]))
    params:
        script = str(SCRIPTS_DIR / "orthodb_tables.py"),
        args = _subset_args,
        level = LEVEL,
        copy_only = lambda wildcards: FILES[NAME_TO_KEY[wildcards.name]].get("column") is None
    retries: ATTEMPTS - 1
    resources:
        mem_mb = 2000
    log:
        log_path("orthodb_subset", "name")
    shell:
        "exec > {log} 2>&1; "
        "if [ '{params.copy_only}' = 'True' ]; then cp -L {input} {output}; "
        "else {PYTHON} {params.script} subset {input} {output} {params.args} --level-taxid {params.level}; fi"


# --- DIAMOND database of the OG sequences -----------------------------------------------------------------------
if SEQ_KEY:
    rule orthodb_fasta:
        """Sequence file + OG -> gene table -> FASTA with `>gene|og` headers for the OGs of the chosen level."""
        input:
            og_genes = f"{EUK}/{FILE_NAME[GENES_KEY]}",
            sequences = SEQ_RAW
        output:
            temp(f"{INDEX_DIR}/orthodb_{LEVEL}.faa")
        params:
            script = str(SCRIPTS_DIR / "orthodb_tables.py"),
            level = LEVEL,
            truncated = "--allow-truncated" if TEST else ""
        retries: ATTEMPTS - 1
        resources:
            mem_mb = 24000,
            runtime = "24h"
        log:
            log_path("orthodb_fasta")
        shell:
            "exec > {log} 2>&1; {PYTHON} {params.script} join-fasta {input.og_genes} {input.sequences} {output} "
            "--level-taxid {params.level} {params.truncated}"

    rule orthodb_diamond_index:
        """DIAMOND database of the OG sequences (hits are named gene|og)."""
        input:
            f"{INDEX_DIR}/orthodb_{LEVEL}.faa"
        output:
            f"{INDEX_DIR}/orthodb_{LEVEL}.dmnd"
        threads: 8
        retries: ATTEMPTS - 1
        resources:
            mem_mb = 32000,
            runtime = "24h"
        log:
            log_path("orthodb_diamond_index")
        conda:
            env("diamond")
        shell:
            "exec > {log} 2>&1; diamond makedb --in {input} --db {INDEX_DIR}/orthodb_{LEVEL} --threads {threads}"
