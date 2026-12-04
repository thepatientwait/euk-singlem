# Mapping: extra proteomes (EukProt species OrthoDB lacks, our genomes with an NCBI annotation) are made
# non-redundant and mapped onto OrthoDB v12 OGs with DIAMOND; each protein gets an OG at every OrthoDB level its
# species falls under. Target: map_all.

###########
# mapping #
###########

# constants
# ---------
MAPPING         = config['mapping']
EXTRA_DIR       = f'{OUT}/extra_proteomes'
MAP_DIR         = f'{OUT}/mapping'


def read_extra(path):
    """The extra proteomes (config['extra_table']) by id; missing table = nothing to map yet."""
    if not Path(path).exists():
        return {}
    with open(path) as handle:
        return {row['id']: row for row in csv.DictReader(handle, delimiter='\t')}


EXTRA           = read_extra(config['extra_table'])
EXTRA_EUKPROT   = [extra_id for extra_id, row in EXTRA.items() if row['source'] == 'eukprot_v3']
EXTRA_NCBI      = [extra_id for extra_id, row in EXTRA.items() if row['source'] == 'ncbi']


def map_minutes(wildcards, input, attempt):
    """Minutes for one proteome: estimated work x 2 headroom, doubled on each retry."""
    query_proteins = Path(input.proteome).stat().st_size / 450
    references     = Path(input.references).stat().st_size / 450
    minutes        = 2 * query_proteins * references * MAPPING['cpu_s_per_pair'] / MAPPING['threads'] / 60 + 15
    return retry_runtime(minutes, attempt)


wildcard_constraints:
    accession = r'GC[AF]_\d+\.\d+'


rule map_all:
    input:
        f'{MAP_DIR}/mapped_copies.tsv.gz'


rule extra_proteomes:
    """A proposed table of extra proteomes with their OrthoDB levels; copy it to config['extra_table'] to use it."""
    input:
        taxdump         = rules.download_taxdump.output.nodes,
        orthodb_species = ORTHODB / 'odb12v2_species.tab.gz',
        orthodb_stats   = rules.orthodb_org_stats.output.stats,
        level2species   = ORTHODB / 'odb12v2_level2species.tab.gz',
        eukprot_table   = EUKPROT / 'EukProt_included_data_sets.v03.2021_11_22.txt',
        our_genomes     = config['our_genomes'],
        our_priority    = config['our_priority']
    output:
        extra = f'{OUT}/species/extra_proteomes.proposed.tsv'
    log:
        'logs/extra_proteomes.log'
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(16000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(30, attempt)
    script:
        '../scripts/extra_proteomes.py'


rule extra_eukprot:
    """One EukProt set, non-redundant (as eukprot_proteome, kept apart so the OrthoFinder input stays the picked set)."""
    input:
        archive = EUKPROT / 'EukProt_proteins.v03.2021_11_22.tgz'
    output:
        proteome = f'{EXTRA_DIR}/{{eukprot}}.faa'
    params:
        identity = config['cdhit']['identity'],
        word     = config['cdhit']['word']
    threads: 4
    log:
        'logs/extra_eukprot/{eukprot}.log'
    conda:
        env('cdhit')
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(16000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(120, attempt)
    shell:
        """
        exec > {log} 2>&1
        tmp=$(mktemp -d)
        tar xzf {input.archive} -C $tmp --wildcards 'proteins/{wildcards.eukprot}_*'
        sed 's/\\*$//' $tmp/proteins/{wildcards.eukprot}_*.fasta > $tmp/in.faa
        cd-hit -i $tmp/in.faa -o $tmp/out.faa -c {params.identity} -n {params.word} -M 0 -T {threads} -d 0
        mv $tmp/out.faa {output.proteome}
        rm -r $tmp
        """


rule extra_ncbi:
    """Annotated proteins of one of our NCBI genomes, non-redundant (RefSeq lists every isoform)."""
    output:
        proteome = f'{EXTRA_DIR}/{{accession}}.faa'
    params:
        identity = config['cdhit']['identity'],
        word     = config['cdhit']['word']
    threads: 4
    log:
        'logs/extra_ncbi/{accession}.log'
    conda:
        env('cdhit')
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(16000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(60, attempt)
    shell:
        """
        exec > {log} 2>&1
        tmp=$(mktemp -d)
        datasets download genome accession {wildcards.accession} --include protein --filename $tmp/proteins.zip
        unzip -q $tmp/proteins.zip -d $tmp
        cat $tmp/ncbi_dataset/data/*/protein.faa > $tmp/in.faa
        cd-hit -i $tmp/in.faa -o $tmp/out.faa -c {params.identity} -n {params.word} -M 0 -T {threads} -d 0
        mv $tmp/out.faa {output.proteome}
        rm -r $tmp
        """


rule mapping_references:
    """Up to mapping.refs_per_og OrthoDB genes per OG at Eukaryota and every level an extra proteome falls under."""
    input:
        taxdump   = rules.download_taxdump.output.nodes,
        og_genes  = ORTHODB / 'odb12v2_OG2genes.tab.gz',
        sequences = ORTHODB / 'odb12v2_og_aa_fasta.gz',
        extra     = config['extra_table']
    output:
        references = f'{MAP_DIR}/references.faa',
        stats      = f'{MAP_DIR}/references.stats.tsv'
    params:
        refs_per_og = MAPPING['refs_per_og']
    log:
        'logs/mapping_references.log'
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(64000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(480, attempt)
    script:
        '../scripts/mapping_references.py'


rule mapping_db:
    """DIAMOND database of the references."""
    input:
        references = rules.mapping_references.output.references
    output:
        db = f'{MAP_DIR}/references.dmnd'
    threads: 8
    log:
        'logs/mapping_db.log'
    conda:
        env('orthofinder')
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(32000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(60, attempt)
    shell:
        """
        exec > {log} 2>&1
        diamond makedb --in {input.references} -d {output.db} -p {threads}
        """


rule map_proteome:
    """DIAMOND hits of one extra proteome against the references (the top mapping.max_hits per protein)."""
    input:
        proteome   = f'{EXTRA_DIR}/{{extra_id}}.faa',
        references = rules.mapping_references.output.references,
        db         = rules.mapping_db.output.db
    output:
        hits = f'{MAP_DIR}/hits/{{extra_id}}.tsv.gz'
    params:
        sensitivity = MAPPING['sensitivity'],
        max_hits    = MAPPING['max_hits'],
        evalue      = MAPPING['evalue']
    threads: MAPPING['threads']
    log:
        'logs/map_proteome/{extra_id}.log'
    conda:
        env('orthofinder')
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(32000, attempt),
        runtime = map_minutes
    shell:
        """
        exec > {log} 2>&1
        diamond blastp -q {input.proteome} -d {input.db} --{params.sensitivity} -k {params.max_hits} \
            -e {params.evalue} -p {threads} -f 6 qseqid sseqid bitscore \
            | gzip > {output.hits}
        """


rule assign_ogs:
    """The OG of each protein at each OrthoDB level of its species, and copies per OG."""
    input:
        hits = rules.map_proteome.output.hits
    output:
        genes  = f'{MAP_DIR}/assigned/{{extra_id}}.genes.tsv.gz',
        copies = f'{MAP_DIR}/assigned/{{extra_id}}.copies.tsv'
    params:
        levels = lambda wildcards: EXTRA[wildcards.extra_id]['orthodb_levels']
    log:
        'logs/assign_ogs/{extra_id}.log'
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(8000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(30, attempt)
    script:
        '../scripts/assign_ogs.py'


rule mapped_copies:
    """Copies per (proteome, level, OG) for all extra proteomes, for marker selection."""
    input:
        copies = expand(f'{MAP_DIR}/assigned/{{extra_id}}.copies.tsv', extra_id=list(EXTRA))
    output:
        table = f'{MAP_DIR}/mapped_copies.tsv.gz'
    log:
        'logs/mapped_copies.log'
    retries: RETRIES
    resources:
        mem_mb  = lambda wildcards, attempt: retry_memory(8000, attempt),
        runtime = lambda wildcards, attempt: retry_runtime(30, attempt)
    shell:
        """
        exec 2> {log}
        (
            printf 'id\tlevel\tog\tcopies\n'
            for path in {input.copies}; do
                tail -n +2 $path | sed "s/^/$(basename $path .copies.tsv)\t/"
            done
        ) | gzip > {output.table}
        """
