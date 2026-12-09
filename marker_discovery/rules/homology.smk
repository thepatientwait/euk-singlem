# Homology trial: Plover's homology detection (github.com/I-Am-Brett/plover, homology_detection.smk) on a few OrthoDB
# organisms, scored against OrthoDB v12 Eukaryota OGs. Two levels:
#   fine: MMseqs2 clusters, one per setting of the sweep (homology_trial.sweep)
#   deep: for the settings in homology_trial.deep_from, cluster pairs linked by ProstT5/Foldseek (covering most of
#         both proteins) and checked by HMM, joined by single linkage (Plover) or by merging cores and attaching
#         satellites (homology_families.py). Plover's superclusters were dropped on 2026-12-07: in eukaryotes they
#         chained 60% of the proteins into one component.
#   orthofinder: the snakefile's OrthoFinder run (gene trees, HOGs) on the same proteomes, for comparison
# Target: homology_trial (outputs/homology_trial/summary.tsv).

############
# homology #
############

# constants
# ---------
import itertools
import re

TRIAL           = config['homology_trial']
HOM             = f'{OUT}/homology_trial'
# coverage mode 0 (MMseqs2's default) has no suffix, so the settings from before the coverage-mode arm keep their names
SETTING_RE      = r'm(\d)_c([\d.]+)_id([\d.]+)_s([\d.]+)(?:_cm(\d))?'
SETTINGS        = [f'm{mode}_c{cov}_id{ident}_s{sens}' + (f'_cm{cov_mode}' if cov_mode else '')
                   for mode, cov, ident, sens, cov_mode in itertools.product(
                   *(TRIAL['sweep'][key] for key in ('cluster_mode', 'coverage', 'min_seq_id', 'sensitivity', 'coverage_mode')))]
DEEP_SETTINGS   = TRIAL['deep_from']
# (method, evidence, coverage) of the deep families, homology_families.py
DEEP_VARIANTS   = [(method, evidence, coverage) for evidence in ('foldseek', 'hmm')
                   for coverage in TRIAL['pair_coverage'] for method in ('linkage', 'merge')]
DEEP_NAMES      = [f'{method}_{evidence}_c{coverage}' for method, evidence, coverage in DEEP_VARIANTS]
OF_TRIAL        = f'{HOM}/orthofinder/Results_trial'
# OrthoFinder table of each group level scored; in 3.2 Orthogroups.tsv holds the root (N0) HOGs, so old paralogs
# are already split by the gene trees, and no N0.tsv is written
OF_TABLES       = {'og': f'{OF_TRIAL}/Orthogroups/Orthogroups.tsv'}


def mmseqs_options(wildcards):
    """MMseqs2 options of a sweep setting name."""
    mode, cov, ident, sens, cov_mode = re.fullmatch(SETTING_RE, wildcards.setting).groups()
    # --cov-mode only when set: the same option string as before for mode 0, so those clusterings are not rerun
    return f'--cluster-mode {mode} -c {cov} --min-seq-id {ident} -s {sens}' + (f' --cov-mode {cov_mode}' if cov_mode else '')


wildcard_constraints:
    setting = SETTING_RE

localrules: homology_trial, homology_prostt5


rule homology_trial:
    input:
        f'{HOM}/summary.tsv'


rule homology_proteomes:
    """The trial organisms' proteomes, one pass over OrthoDB's sequence file."""
    input:
        sequences = ORTHODB / 'odb12v2_og_aa_fasta.gz'
    output:
        proteomes = expand(f'{HOM}/proteomes/{{organism}}.faa', organism=TRIAL['organisms'])
    params:
        organisms = TRIAL['organisms'],
        out_dir   = f'{HOM}/proteomes'
    log:
        'logs/homology/proteomes.log'
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(8000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(240, attempt)
    script:
        '../scripts/orthodb_proteomes.py'


rule homology_pool:
    """All trial proteomes in one file (Plover's 1_proteomes.fasta)."""
    input:
        proteomes = rules.homology_proteomes.output.proteomes
    output:
        pooled = f'{HOM}/proteomes.faa'
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(2000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(10, attempt)
    shell:
        'cat {input.proteomes} > {output.pooled}'


rule homology_labels:
    """OrthoDB v12 Eukaryota OG of each trial gene: the yardstick."""
    input:
        og_genes = ORTHODB / 'odb12v2_OG2genes.tab.gz'
    output:
        labels = f'{HOM}/orthodb_labels.tsv'
    params:
        organisms = TRIAL['organisms']
    log:
        'logs/homology/labels.log'
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(4000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(60, attempt)
    script:
        '../scripts/homology_labels.py'


rule homology_mmseqs:
    """Fine level: MMseqs2 clusters at one sweep setting (Plover: --cluster-mode 1 -c 0.8)."""
    input:
        pooled = rules.homology_pool.output.pooled
    output:
        clusters = f'{HOM}/fine/{{setting}}/clusters.tsv',
        reps     = f'{HOM}/fine/{{setting}}/reps.faa'
    params:
        options = mmseqs_options,
        prefix  = f'{HOM}/fine/{{setting}}/homolog'
    threads: 8
    log:
        'logs/homology/mmseqs/{setting}.log'
    benchmark:
        'benchmarks/homology/mmseqs/{setting}.tsv'
    conda:
        env('homology')
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(32000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(120, attempt)
    shell:
        """
        exec > {log} 2>&1
        tmp=$(mktemp -d)
        mmseqs easy-cluster {input.pooled} {params.prefix} $tmp {params.options} --threads {threads}
        mv {params.prefix}_cluster.tsv {output.clusters}
        mv {params.prefix}_rep_seq.fasta {output.reps}
        rm -r $tmp {params.prefix}_all_seqs.fasta
        """


rule homology_prostt5:
    """ProstT5 weights for Foldseek (predicts the 3Di structure alphabet from sequence)."""
    output:
        weights = directory(f'{OUT}/prostt5/weights')
    log:
        'logs/homology/prostt5.log'
    conda:
        env('homology')
    shell:
        """
        exec > {log} 2>&1
        tmp=$(mktemp -d)
        foldseek databases ProstT5 {output.weights} $tmp
        rm -r $tmp
        """


rule homology_foldseek:
    """Representatives against each other by predicted structure (ProstT5 3Di + amino acids)."""
    input:
        reps    = rules.homology_mmseqs.output.reps,
        weights = rules.homology_prostt5.output.weights
    output:
        hits = f'{HOM}/deep/{{setting}}/foldseek_hits.tsv'
    threads: 16
    log:
        'logs/homology/foldseek/{setting}.log'
    benchmark:
        'benchmarks/homology/foldseek/{setting}.tsv'
    conda:
        env('homology')
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(64000, attempt),
        # `gpu` (not `gpus`): the Slurm executors read this name; on OIST it sends the job to saion (phd/machines/oist)
        gpu     = 1,
        runtime = lambda wildcards, attempt: retry_runtime(480, attempt)
    shell:
        """
        exec > {log} 2>&1
        tmp=$(mktemp -d)
        # ProstT5 on the GPU when the job has one
        gpu=$(nvidia-smi -L > /dev/null 2>&1 && echo 1 || echo 0)
        foldseek createdb {input.reps} $tmp/db --prostt5-model {input.weights} --gpu $gpu --threads {threads}
        foldseek search $tmp/db $tmp/db $tmp/result $tmp/search --threads {threads}
        foldseek convertalis $tmp/db $tmp/db $tmp/result {output.hits} --threads {threads}
        rm -r $tmp
        """


rule homology_pairs:
    """Cluster pairs linked by structure hits (Plover's thresholds, plus coverage of both proteins), with each paired
    cluster's FASTA and partner list for the HMM step."""
    input:
        hits     = rules.homology_foldseek.output.hits,
        clusters = rules.homology_mmseqs.output.clusters,
        reps     = rules.homology_mmseqs.output.reps,
        proteome = rules.homology_pool.output.pooled
    output:
        pairs       = f'{HOM}/deep/{{setting}}/pairs.tsv',
        cluster_dir = directory(f'{HOM}/deep/{{setting}}/paired_clusters')
    params:
        max_evalue   = TRIAL['plm']['max_evalue'],
        min_bits     = TRIAL['plm']['min_bits'],
        min_coverage = min(TRIAL['pair_coverage'])
    log:
        'logs/homology/pairs/{setting}.log'
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(16000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(60, attempt)
    script:
        '../scripts/homology_pairs.py'


rule homology_hmm:
    """An HMM and consensus per paired cluster, then each HMM against its partners' consensus sequences."""
    input:
        cluster_dir = rules.homology_pairs.output.cluster_dir
    output:
        hits = f'{HOM}/deep/{{setting}}/hmm_hits.domtbl'
    params:
        script = SCRIPTS / 'hmm_pairs.sh'
    threads: 16
    log:
        'logs/homology/hmm/{setting}.log'
    benchmark:
        'benchmarks/homology/hmm/{setting}.tsv'
    conda:
        env('homology')
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(16000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(480, attempt)
    shell:
        """
        exec > {log} 2>&1
        dir={input.cluster_dir}
        for mode in build search; do
            ext=$([ $mode = build ] && echo faa || echo partners)
            find $dir -name "*.$ext" -printf '%f\\n' | sed "s/\\.$ext\\$//" \\
                | xargs -P {threads} -n 200 bash {params.script} $mode $dir
        done
        find $dir -name '*.domtbl' -print0 | xargs -0 cat > {output.hits}
        """


rule homology_families:
    """Deep families from the pairs, one table per variant (DEEP_VARIANTS)."""
    input:
        clusters = rules.homology_mmseqs.output.clusters,
        pairs    = rules.homology_pairs.output.pairs,
        hmm_hits = rules.homology_hmm.output.hits
    output:
        families = [f'{HOM}/deep/{{setting}}/families_{name}.tsv' for name in DEEP_NAMES]
    params:
        variants           = DEEP_VARIANTS,
        min_score          = TRIAL['hmm']['min_score'],
        max_evalue         = TRIAL['hmm']['max_evalue'],
        min_coverage       = TRIAL['hmm']['min_coverage'],
        min_core_species   = TRIAL['attach_min_core_species'],
        max_shared_species = TRIAL['merge_max_shared_species']
    log:
        'logs/homology/families/{setting}.log'
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(16000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(60, attempt)
    script:
        '../scripts/homology_families.py'


rule homology_orthofinder:
    """OrthoFinder on the trial proteomes, as the snakefile runs it on the picked species (tree method, -y)."""
    input:
        proteomes = rules.homology_proteomes.output.proteomes
    output:
        tables = list(OF_TABLES.values())
    params:
        method  = FULL['tree_method'],
        out_dir = f'{HOM}/orthofinder'
    threads: 16
    log:
        'logs/homology/orthofinder.log'
    benchmark:
        'benchmarks/homology/orthofinder.tsv'
    conda:
        env('orthofinder')
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(32000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(360, attempt)
    shell:
        """
        exec > {log} 2>&1
        # OrthoFinder wants a fresh results folder, and its own folder of inputs
        rm -rf {params.out_dir}
        tmp=$(mktemp -d)
        ln -s $(realpath {input.proteomes}) $tmp/
        orthofinder -f $tmp -o {params.out_dir} -n trial -M {params.method} -t {threads} -a {threads} -y
        rm -r $tmp
        """


rule homology_orthofinder_families:
    """One OrthoFinder group level as a clustering (family, gene)."""
    input:
        table    = lambda wildcards: OF_TABLES[wildcards.level],
        proteome = rules.homology_pool.output.pooled
    output:
        families = f'{HOM}/orthofinder/families_{{level}}.tsv'
    wildcard_constraints:
        level = '|'.join(OF_TABLES)
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(4000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(10, attempt)
    script:
        '../scripts/orthofinder_families.py'


rule homology_evaluate:
    """Every clustering scored against OrthoDB v12 Eukaryota OGs."""
    input:
        labels      = rules.homology_labels.output.labels,
        clusterings = [f'{HOM}/fine/{setting}/clusters.tsv' for setting in SETTINGS]
                    + [f'{HOM}/deep/{setting}/families_{name}.tsv' for setting in DEEP_SETTINGS for name in DEEP_NAMES]
                    + [f'{HOM}/orthofinder/families_{level}.tsv' for level in OF_TABLES]
    output:
        summary = f'{HOM}/summary.tsv'
    params:
        names     = [f'fine_{setting}' for setting in SETTINGS]
                  + [f'deep_{name}_{setting}' for setting in DEEP_SETTINGS for name in DEEP_NAMES]
                  + [f'orthofinder_{level}' for level in OF_TABLES],
        n_species = len(TRIAL['organisms']),
        usc       = config['usc']
    log:
        'logs/homology/evaluate.log'
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(16000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(60, attempt)
    script:
        '../scripts/homology_evaluate.py'
