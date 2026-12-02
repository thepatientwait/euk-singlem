#!/usr/bin/env bash
# One supercluster folder (homology_superclusters.py): an HMM per member cluster (FAMSA + hmmbuild), each HMM's
# consensus (hmmemit -C), and every HMM searched against every consensus (Plover's HMM refinement).
set -euo pipefail
dir=$1
[[ -s $dir/hits.domtbl ]] && exit 0
for faa in "$dir"/*.faa; do
    cluster=$(basename "$faa" .faa)
    famsa -t 1 "$faa" /dev/stdout 2> /dev/null \
        | hmmbuild --cpu 1 --informat afa -n "$cluster" "$dir/$cluster.hmm" - > /dev/null
done
cat "$dir"/*.hmm > "$dir/all.hmm.tmp"
hmmemit -C "$dir/all.hmm.tmp" > "$dir/consensus.fa"
hmmsearch --cpu 1 --noali -o /dev/null --domtblout "$dir/hits.tmp" "$dir/all.hmm.tmp" "$dir/consensus.fa"
rm "$dir"/*.hmm "$dir/all.hmm.tmp"
mv "$dir/hits.tmp" "$dir/hits.domtbl"
