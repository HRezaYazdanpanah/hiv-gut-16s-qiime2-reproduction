#!/usr/bin/env bash
# Import all 124 paired-end runs and summarise raw quality.
set -euo pipefail
cd "$(dirname "$0")/.."
export TMPDIR="$PWD/work/tmp"
mkdir -p "$TMPDIR" artifacts logs
date -Is

if [[ ! -e artifacts/demux.qza ]]; then
    qiime tools import \
        --type 'SampleData[PairedEndSequencesWithQuality]' \
        --input-path data/meta/manifest.tsv \
        --input-format PairedEndFastqManifestPhred33V2 \
        --output-path artifacts/demux.qza
fi

if [[ ! -e artifacts/demux_summary.qzv ]]; then
    qiime demux summarize \
        --i-data artifacts/demux.qza \
        --p-n 10000 \
        --o-visualization artifacts/demux_summary.qzv
fi

date -Is
echo "COMPLETE: import and raw-read quality summary."
