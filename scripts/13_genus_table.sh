#!/usr/bin/env bash
# Collapse the UNRAREFIED stool table to genus (level 7 for this SILVA 144 classifier).
set -euo pipefail
cd "$(dirname "$0")/.."
export TMPDIR="$PWD/work/tmp"
mkdir -p "$TMPDIR" work/genus
qiime taxa collapse \
    --i-table artifacts/table_stool.qza \
    --i-taxonomy artifacts/taxonomy_280_190.qza \
    --p-level 7 \
    --o-collapsed-table artifacts/table_stool_genus.qza
qiime tools export --input-path artifacts/table_stool_genus.qza --output-path work/genus
biom convert -i work/genus/feature-table.biom -o work/genus/genus_counts.tsv --to-tsv
echo "COMPLETE: genus table -> work/genus/genus_counts.tsv"
