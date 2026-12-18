#!/bin/bash
#SBATCH -p compute -A allstudents -c 64 --mem 200G -t 24:00:00 -J contam_search --array=0-7
#SBATCH -o /flash/SzollosiU/joshua-mitchell/tmp/contam/search.%a.log
set -euo pipefail
W=/flash/SzollosiU/joshua-mitchell/tmp/contam; i=$SLURM_ARRAY_TASK_ID
DM=/home/j/joshua-mitchell/phd/euk-singlem/marker_discovery/.pixi/envs/orthofinder/bin/diamond
time $DM blastp -q $W/query$i.faa -d $W/ref -p 64 --id 50 --query-cover 50 --evalue 1e-10 -k 50 -b 6 -c 1 --outfmt 6 qseqid sseqid pident length qlen bitscore --compress 1 -o $W/hits$i.tsv
echo DONE
