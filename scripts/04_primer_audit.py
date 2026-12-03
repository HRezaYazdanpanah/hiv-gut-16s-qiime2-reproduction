"""Primer audit: first 1,000 reads per file, all 124 runs.
Primers: 341F / 785R (Klindworth et al. 2013), as cited via Kehrmann et al. 2019.
Output: reports/primer_audit.tsv (per file, no group labels) + pooled summary.
"""
import csv
import gzip
import re
from itertools import islice
from pathlib import Path

IUPAC = dict(zip("ACGTRYSWKMBDHVN",
                 ["A", "C", "G", "T", "AG", "CT", "CG", "AT", "GT", "AC",
                  "CGT", "AGT", "ACT", "ACG", "ACGT"]))
COMP = dict(zip("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN"))

def rc(s):
    return "".join(COMP[b] for b in reversed(s))

def pat(s):
    return re.compile("".join("[" + IUPAC[b] + "]" for b in s))

F, R = "CCTACGGGNGGCWGCAG", "GACTACHVGGGTATCTAATCC"
primer = {1: F, 2: R}
readthrough = {1: rc(R), 2: rc(F)}  # what read-through into the opposite primer looks like
print("read-through patterns: R1 ->", readthrough[1], " R2 ->", readthrough[2])

with open("data/meta/metadata.tsv", newline="") as f:
    meta = list(csv.DictReader(f, delimiter="\t"))
assert len(meta) == 124

rows = []
for m in meta:
    for mate in (1, 2):
        p = Path(f"data/raw/{m['Run']}_{mate}.fastq.gz")
        with gzip.open(p, "rt") as f:
            lines = list(islice(f, 4000))
        seqs = [x.strip().upper() for x in lines[1::4]]
        if not seqs:
            print("EMPTY:", p.name)
            continue
        a, b = pat(primer[mate]), pat(readthrough[mate])
        rows.append({
            "sample-id": m["sample-id"], "sample_type": m["sample_type"],
            "Run": m["Run"], "mate": mate, "reads_checked": len(seqs),
            "primer_at_start": sum(bool(a.match(s)) for s in seqs),
            "primer_within_10bp": sum(bool(a.search(s[:10 + len(primer[mate])])) for s in seqs),
            "readthrough_any": sum(bool(b.search(s)) for s in seqs),
            "median_len": sorted(len(s) for s in seqs)[len(seqs) // 2],
        })

Path("reports").mkdir(exist_ok=True)
with open("reports/primer_audit.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

for mate in (1, 2):
    g = [r for r in rows if r["mate"] == mate]
    tot = sum(r["reads_checked"] for r in g)
    print(f"\nMATE {mate}: files={len(g)} reads={tot}")
    for k in ("primer_at_start", "primer_within_10bp", "readthrough_any"):
        n = sum(r[k] for r in g)
        print(f"  {k}: {n} ({100 * n / tot:.1f}%)")
    low = [r["sample-id"] for r in g if r["primer_at_start"] < 0.8 * r["reads_checked"]]
    print("  files with primer_at_start < 80%:", len(low), low[:10])
print("\nSaved reports/primer_audit.tsv")
