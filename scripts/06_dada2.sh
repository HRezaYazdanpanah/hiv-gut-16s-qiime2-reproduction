#!/usr/bin/env bash
# DADA2 denoise-paired on primer-trimmed reads, all 124 samples, one error model.
# Usage: bash scripts/06_dada2.sh <trunc_f> <trunc_r>     e.g. 280 190
set -euo pipefail
cd "$(dirname "$0")/.."
F="$1"; R="$2"; tag="${F}_${R}"
export TMPDIR="$PWD/work/tmp"
mkdir -p "$TMPDIR" artifacts logs
date -Is
test -s artifacts/demux_trimmed.qza

names=(table_$tag rep_seqs_$tag denoising_stats_$tag base_transition_stats_$tag)
n=0; for x in "${names[@]}"; do [[ -e artifacts/$x.qza ]] && n=$((n+1)); done
if [[ $n -eq 4 ]]; then echo "SKIP: outputs for $tag exist"; exit 0; fi
if [[ $n -ne 0 ]]; then echo "STOP: incomplete output set for $tag"; exit 1; fi

stage=$(mktemp -d "$PWD/work/dada2.XXXXXX")
qiime dada2 denoise-paired \
    --i-demultiplexed-seqs artifacts/demux_trimmed.qza \
    --p-trunc-len-f "$F" --p-trunc-len-r "$R" \
    --p-trim-left-f 0 --p-trim-left-r 0 \
    --p-max-ee-f 2 --p-max-ee-r 2 --p-trunc-q 2 \
    --p-min-overlap 12 --p-max-merge-mismatch 0 \
    --p-pooling-method independent --p-chimera-method consensus \
    --p-n-reads-learn 1000000 --p-n-threads 6 \
    --p-hashed-feature-ids --p-retain-all-samples --p-no-retain-unmerged \
    --o-table "$stage/table_$tag.qza" \
    --o-representative-sequences "$stage/rep_seqs_$tag.qza" \
    --o-denoising-stats "$stage/denoising_stats_$tag.qza" \
    --o-base-transition-stats "$stage/base_transition_stats_$tag.qza" \
    --verbose

for x in "${names[@]}"; do test -s "$stage/$x.qza"; done
for x in "${names[@]}"; do mv "$stage/$x.qza" artifacts/; done
qiime tools export --input-path "artifacts/denoising_stats_$tag.qza" \
    --output-path "reports/dada2_stats_$tag"
date -Is
echo "COMPLETE: DADA2 $tag"
