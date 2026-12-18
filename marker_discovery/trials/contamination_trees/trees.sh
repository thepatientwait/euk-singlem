#!/bin/bash
#SBATCH -p compute -A allstudents -c 100 --mem 200G -t 12:00:00 -J contam_trees
#SBATCH -o /flash/SzollosiU/joshua-mitchell/tmp/contam/trees.log
set -euo pipefail
W=/flash/SzollosiU/joshua-mitchell/tmp/contam
mkdir -p $W/px; tar xzf /flash/SzollosiU/joshua-mitchell/data/eukprot_v3/EukProt_proteins.v03.2021_11_22.tgz -C $W/px
/home/j/joshua-mitchell/phd/euk-singlem/marker_discovery/.pixi/envs/orthofinder/bin/python $W/feat.py & 
/home/j/joshua-mitchell/phd/euk-singlem/marker_discovery/.pixi/envs/orthofinder/bin/python $W/trees.py; wait; rm -r $W/px; echo ALL DONE
