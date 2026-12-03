#!/usr/bin/env bash
# Remove 341F / 785R primers from the 5' end; discard pairs without primers.
set -euo pipefail
cd "$(dirname "$0")/.."
export TMPDIR="$PWD/work/tmp"
mkdir -p "$TMPDIR" artifacts logs
date -Is
test -s artifacts/demux.qza

if [[ ! -e artifacts/demux_trimmed.qza ]]; then
    qiime cutadapt trim-paired \
        --i-demultiplexed-sequences artifacts/demux.qza \
        --p-front-f CCTACGGGNGGCWGCAG \
        --p-front-r GACTACHVGGGTATCTAATCC \
        --p-error-rate 0.1 \
        --p-discard-untrimmed \
        --p-cores 4 \
        --o-trimmed-sequences artifacts/demux_trimmed.qza \
        --o-stats artifacts/cutadapt_stats.qza \
        --verbose > logs/05_cutadapt_verbose.txt
fi

if [[ ! -e artifacts/demux_trimmed_summary.qzv ]]; then
    qiime demux summarize \
        --i-data artifacts/demux_trimmed.qza \
        --p-n 10000 \
        --o-visualization artifacts/demux_trimmed_summary.qzv
fi

date -Is
echo "COMPLETE: primer trimming and post-trim summary. DADA2 NOT started."
