"""Build QIIME 2 manifest and metadata for all 124 runs (118 stool + 6 controls).
Inputs:  data/meta/SraRunTable.csv, data/raw/*.fastq.gz
Outputs: data/meta/manifest.tsv, data/meta/metadata.tsv  (both git-ignored)
Only the columns named in PLAN.md are kept.
"""
import csv
from collections import Counter
from pathlib import Path

KEEP = {  # output name: SRA run-table column
    "sample_type": "Sample_or_Control (run)",
    "sexual_orientation": "sexual_orientation (run)",
    "Gender": "Gender (run)",
    "age_group_45": "age_group_45 (run)",
    "BMI_group": "BMI_group (run)",
    "dominating_genus_published": "dominating_genus (run)",
}

with open("data/meta/SraRunTable.csv", newline="", encoding="utf-8") as f:
    runs = list(csv.DictReader(f))
assert len(runs) == 124, len(runs)
assert len({r["Run"] for r in runs}) == 124
assert len({r["Sample Name"] for r in runs}) == 124

manifest, meta = [], []
for r in sorted(runs, key=lambda x: x["Sample Name"]):
    sid = r["Sample Name"]
    fq = [Path(f"data/raw/{r['Run']}_{m}.fastq.gz").resolve() for m in (1, 2)]
    assert all(p.is_file() and p.stat().st_size > 0 for p in fq), r["Run"]
    manifest.append({"sample-id": sid,
                     "forward-absolute-filepath": str(fq[0]),
                     "reverse-absolute-filepath": str(fq[1])})
    row = {"sample-id": sid, "Run": r["Run"]}
    row.update({k: (r[v].strip() or "NA") for k, v in KEEP.items()})
    meta.append(row)

for path, rows in (("data/meta/manifest.tsv", manifest), ("data/meta/metadata.tsv", meta)):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("WROTE", path, len(rows), "rows")

# Aggregate checks only
print("sample_type:", dict(Counter(m["sample_type"] for m in meta)))
stool = [m for m in meta if m["sample_type"] == "sample"]
print("stool n:", len(stool))
print("sexual_orientation (stool):", dict(Counter(m["sexual_orientation"] for m in stool)))
print("NA per column (stool):",
      {k: sum(m[k] == "NA" for m in stool) for k in KEEP})
