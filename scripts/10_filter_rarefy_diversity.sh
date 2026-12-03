#!/usr/bin/env bash
# Filter non-bacterial features, split stool vs controls, rarefy stool table,
# compute alpha and beta diversity (no group tests here).
# Usage: bash scripts/10_filter_rarefy_diversity.sh <depth> <seed>
set -euo pipefail
cd "$(dirname "$0")/.."
DEPTH="$1"; SEED="$2"; tag=280_190
export TMPDIR="$PWD/work/tmp"
mkdir -p "$TMPDIR" artifacts/div reports
M=data/meta/metadata.tsv
date -Is

# 1. remove unassigned / mitochondria / chloroplast / eukaryota
qiime taxa filter-table \
    --i-table artifacts/table_$tag.qza --i-taxonomy artifacts/taxonomy_$tag.qza \
    --p-exclude "unassigned,mitochondria,chloroplast,eukaryota" \
    --o-filtered-table artifacts/table_$tag.bact.qza

# 2. stool vs controls
qiime feature-table filter-samples --i-table artifacts/table_$tag.bact.qza \
    --m-metadata-file $M --p-where "[sample_type]='sample'" \
    --o-filtered-table artifacts/table_stool.qza
qiime feature-table filter-samples --i-table artifacts/table_$tag.bact.qza \
    --m-metadata-file $M --p-where "[sample_type]='control'" \
    --o-filtered-table artifacts/table_controls.qza

for t in table_$tag table_$tag.bact table_stool table_controls; do
    qiime tools export --input-path artifacts/$t.qza --output-path work/export_$t >/dev/null
done

# 3. guard: depth must not exceed the smallest stool sample after filtering
python - "$DEPTH" <<'PY'
import sys, glob, biom
t = biom.load_table(glob.glob("work/export_table_stool/*.biom")[0])
mn = int(t.sum(axis="sample").min()); d = int(sys.argv[1])
print("smallest stool sample after taxonomy filter:", mn)
assert d <= mn, f"STOP: depth {d} > min {mn}; choose depth again (log it)"
PY

# 4. rarefy stool table
qiime feature-table rarefy --i-table artifacts/table_stool.qza \
    --p-sampling-depth "$DEPTH" --p-random-seed "$SEED" \
    --o-rarefied-table artifacts/table_stool_rare$DEPTH.qza

# 4. diversity on rarefied table
R=artifacts/table_stool_rare$DEPTH.qza
for m in shannon observed_features; do
    qiime diversity alpha --i-table $R --p-metric $m --o-alpha-diversity artifacts/div/alpha_$m.qza
done
for m in braycurtis jaccard; do
    qiime diversity beta --i-table $R --p-metric $m --o-distance-matrix artifacts/div/beta_$m.qza
done
for m in unweighted_unifrac weighted_unifrac; do
    qiime diversity beta-phylogenetic --i-table $R --i-phylogeny artifacts/rooted_tree_$tag.qza \
        --p-metric $m --o-distance-matrix artifacts/div/beta_$m.qza
done
for f in artifacts/div/*.qza; do
    qiime tools export --input-path "$f" --output-path "work/export_div/$(basename "$f" .qza)" >/dev/null
done
date -Is
echo "COMPLETE: filter, rarefy ($DEPTH, seed $SEED), alpha + 4 beta matrices"
