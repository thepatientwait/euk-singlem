#!/bin/bash
# Proteins of a species table that belong to another group: contamination, sample mix-ups, recent gene transfer.
# Every proteome is searched against EukProt, OrthoDB's protists and one prokaryote per genus (datasets.tsv: the
# reference and the group of each dataset); foreign_proteins.py applies the rule and writes foreign_proteins.txt.gz,
# which the workflow drops (config foreign_proteins), and summary.tsv. Run it again when a species is added. Which side
# of two near-identical datasets is contaminated depends on the datasets searched, so a run on more candidates can
# turn calls around (2026-12-18: the 877-candidate screen kept 1,471 Capitella proteins found in its parasite Ancora);
# the committed list for protist_rich is the union of the 212-species run and that screen (strict):
#   sbatch contamination/check.sh species_scaling/protist_rich.tsv <work dir on /flash>      (from marker_discovery)
#SBATCH -p compute -A allstudents -c 128 --mem 400G -t 24:00:00 -J contamination
#SBATCH -o logs/contamination.log
set -euo pipefail
species=$1
work=$2
data=/flash/SzollosiU/joshua-mitchell/data
diamond=$PWD/.pixi/envs/orthofinder/bin/diamond
python=$PWD/.pixi/envs/orthofinder/bin/python
mkdir -p $work

# ids '<dataset>|<protein>', the protein as the workflow names it
if [ ! -e $work/ref.dmnd ]; then
    tar xzf $data/eukprot_v3/EukProt_proteins.v03.2021_11_22.tgz -C $work
    for file in $work/proteins/EP*; do
        name=$(basename $file)
        awk -v dataset=${name%%_*} '/^>/ {print ">" dataset "|" substr($1, 2); next} {gsub(/\*/, ""); print}' $file
    done > $work/all.faa
    rm -r $work/proteins
    zcat $data/orthodb_v12/odb12v2_og_aa_fasta.gz | awk '
        NR == FNR {wanted[$1]; next}
        /^>/      {id = substr($1, 2); split(id, part, ":"); on = part[1] in wanted && !(id in seen)
                   if (on) {seen[id]; print ">" part[1] "|" id}; next}
        on' contamination/datasets.tsv - >> $work/all.faa
    $diamond makedb --in $work/all.faa -d $work/ref -p $SLURM_CPUS_PER_TASK --quiet
fi
awk -F'\t' 'NR == FNR {if (FNR > 1) wanted[$6]; next}
            /^>/ {split(substr($1, 2), part, "|"); on = part[1] in wanted} on' $species $work/all.faa > $work/query.faa
$diamond blastp -q $work/query.faa -d $work/ref -p $SLURM_CPUS_PER_TASK --id 50 --query-cover 50 --evalue 1e-10 \
    -k 50 -b 6 -c 1 --outfmt 6 qseqid sseqid pident length qlen bitscore --compress 1 -o $work/hits.tsv --quiet
$python contamination/foreign_proteins.py $species $work
