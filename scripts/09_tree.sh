#!/usr/bin/env bash
# MAFFT alignment + FastTree, midpoint-rooted (for UniFrac).
set -euo pipefail
cd "$(dirname "$0")/.."
tag=280_190
export TMPDIR="$PWD/work/tmp"
mkdir -p "$TMPDIR" logs
date -Is
names=(aligned_$tag masked_$tag unrooted_tree_$tag rooted_tree_$tag)
n=0; for x in "${names[@]}"; do [[ -e artifacts/$x.qza ]] && n=$((n+1)); done
if [[ $n -eq 4 ]]; then echo "SKIP: tree outputs exist"; exit 0; fi
if [[ $n -ne 0 ]]; then echo "STOP: incomplete tree outputs"; exit 1; fi

stage=$(mktemp -d "$PWD/work/tree.XXXXXX")
qiime phylogeny align-to-tree-mafft-fasttree \
    --i-sequences artifacts/rep_seqs_$tag.qza \
    --p-n-threads 4 \
    --o-alignment "$stage/aligned_$tag.qza" \
    --o-masked-alignment "$stage/masked_$tag.qza" \
    --o-tree "$stage/unrooted_tree_$tag.qza" \
    --o-rooted-tree "$stage/rooted_tree_$tag.qza"
for x in "${names[@]}"; do test -s "$stage/$x.qza"; done
for x in "${names[@]}"; do mv "$stage/$x.qza" artifacts/; done
date -Is
echo "COMPLETE: tree"
