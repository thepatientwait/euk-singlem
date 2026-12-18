#!/bin/bash
#SBATCH -p compute -A allstudents -c 64 --mem 180G -t 24:00:00 -J screen
#SBATCH -o logs/screen.log
set -euo pipefail
bash contamination/check.sh candidates.tsv $PWD/work
.pixi/envs/orthofinder/bin/diamond blastp -q work/query.faa -d /flash/SzollosiU/joshua-mitchell/tmp/euk_score/broad -p 64 --evalue 1e-10 -k 1 --subject-cover 50 --outfmt 6 qseqid sseqid bitscore -o broad_hits.tsv --quiet
rm work/all.faa work/query.faa; echo ALL DONE
