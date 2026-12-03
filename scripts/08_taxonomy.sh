#!/usr/bin/env bash
# Taxonomy with a pre-trained SILVA classifier (V3+V4, uniform).
# Usage: bash scripts/08_taxonomy.sh <path/to/classifier.qza>
set -euo pipefail
cd "$(dirname "$0")/.."
CLF="$1"; tag=280_190
export TMPDIR="$PWD/work/tmp"
mkdir -p "$TMPDIR" logs reports
date -Is
test -s "$CLF"; test -s artifacts/rep_seqs_$tag.qza

# Stop if the classifier was trained with a different scikit-learn version
python - "$CLF" <<'PY'
import re, sys, zipfile
from importlib.metadata import version
z = zipfile.ZipFile(sys.argv[1])
root = z.namelist()[0].split("/")[0]
text = z.read(f"{root}/provenance/action/action.yaml").decode()
m = re.search(r"^\s+scikit-learn:\s*['\"]?([^'\"\s]+)", text, re.M)
trained = m.group(1) if m else "NOT FOUND"
installed = version("scikit-learn")
print("classifier UUID:", root)
print("trained sklearn:", trained, "| installed:", installed)
assert trained == installed, "STOP: sklearn version mismatch"
PY

if [[ ! -e artifacts/taxonomy_$tag.qza ]]; then
    qiime feature-classifier classify-sklearn \
        --i-reads artifacts/rep_seqs_$tag.qza \
        --i-classifier "$CLF" \
        --p-n-jobs 2 --p-reads-per-batch 2000 \
        --p-confidence 0.7 --p-read-orientation auto \
        --o-classification artifacts/taxonomy_$tag.qza
fi
qiime tools export --input-path artifacts/taxonomy_$tag.qza --output-path reports/taxonomy_export
date -Is
echo "COMPLETE: taxonomy"
