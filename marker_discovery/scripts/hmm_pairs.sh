#!/usr/bin/env bash
# Plover's HMM refinement on Foldseek-linked pairs only (homology_pairs.py writes <cluster>.faa and <cluster>.partners).
#   hmm_pairs.sh build  <dir> <cluster>...   an HMM (FAMSA + hmmbuild) and its consensus (hmmemit -C) per cluster
#   hmm_pairs.sh search <dir> <cluster>...   each cluster's HMM against its partners' consensus sequences
# Each step skips clusters it has finished, so a rerun resumes.
set -euo pipefail
mode=$1
dir=$2
shift 2
for cluster in "$@"; do
    base=$dir/$cluster
    case $mode in
    build)
        [[ -s $base.hmm && -s $base.cons.fa ]] && continue
        famsa -t 1 "$base.faa" /dev/stdout 2> /dev/null \
            | hmmbuild --cpu 1 --informat afa -n "$cluster" "$base.hmm.tmp" - > /dev/null
        hmmemit -C "$base.hmm.tmp" > "$base.cons.fa"
        mv "$base.hmm.tmp" "$base.hmm"
        ;;
    search)
        [[ -e $base.domtbl ]] && continue
        sed "s|^|$dir/|; s|\$|.cons.fa|" "$base.partners" | xargs cat \
            | hmmsearch --cpu 1 --noali -o /dev/null --domtblout "$base.domtbl.tmp" "$base.hmm" -
        mv "$base.domtbl.tmp" "$base.domtbl"
        ;;
    esac
done
