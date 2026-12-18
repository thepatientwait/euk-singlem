#!/bin/bash
#SBATCH -p compute -A allstudents -c 32 --mem 64G -t 12:00:00 -J contam_build
#SBATCH -o /flash/SzollosiU/joshua-mitchell/tmp/contam/build.log
set -euo pipefail
W=/flash/SzollosiU/joshua-mitchell/tmp/contam; D=/flash/SzollosiU/joshua-mitchell/data
DM=/home/j/joshua-mitchell/phd/euk-singlem/marker_discovery/.pixi/envs/orthofinder/bin/diamond
mkdir -p $W/px
tar xzf $D/eukprot_v3/EukProt_proteins.v03.2021_11_22.tgz -C $W/px &
# ids '<dataset>|<original id>'; stop codons off
zcat $D/orthodb_v12/odb12v2_og_aa_fasta.gz | awk -F'\t' 'NR==FNR{if(FNR>1)k[$1]=1;next} /^>/{id=substr($1,2);split(id,a,":");on=(a[1] in k)&&!(id in s);if(on){s[id]=1;print ">" a[1] "|" id};next} on' $W/datasets.tsv - > $W/odb.faa &
wait %1; find $W/px -type f -name 'EP*' | sort | while read f; do b=$(basename $f); awk -v s=${b%%_*} '/^>/{split(substr($0,2),a," ");print ">" s "|" a[1];next} {gsub(/\*/,"");print}' $f; done > $W/ep.faa
wait; rm -r $W/px
awk -F'\t' '$6=="query"{print $1}' $W/datasets.tsv > $W/q.txt
cat $W/ep.faa $W/odb.faa | awk -v W=$W -F'|' 'NR==FNR{k[$1]=(n++%8);next} /^>/{d=substr($1,2);on=d in k;f=W "/query" k[d] ".faa"} on{print > f}' $W/q.txt -
cat $W/ep.faa $W/odb.faa | $DM makedb --in - -d $W/ref -p 32
rm $W/ep.faa $W/odb.faa; grep -c '^>' $W/query*.faa; ls -lh $W; echo DONE
