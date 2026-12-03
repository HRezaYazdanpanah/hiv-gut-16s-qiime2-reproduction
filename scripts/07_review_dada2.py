"""Pooled DADA2 retention review (no group labels).
Usage: python scripts/07_review_dada2.py 270_200
Writes reports/dada2_per_sample_QC_<tag>.tsv
"""
import sys
from pathlib import Path
import pandas as pd

tag = sys.argv[1]
files = list(Path(f"reports/dada2_stats_{tag}").glob("*.tsv"))
assert len(files) == 1, files
f = files[0]
d = pd.read_csv(f, sep="\t", skiprows=[1], index_col=0)
need = ["input", "filtered", "denoised", "merged", "non-chimeric"]
assert all(c in d.columns for c in need), list(d.columns)
assert len(d) == 124, len(d)

ctrl = d.index.str.match(r"^[EN]\d")
d["sample_type"] = ["control" if c else "sample" for c in ctrl]
d["retained_pct"] = 100 * d["non-chimeric"] / d["input"]
d["merged_of_denoised_pct"] = 100 * d["merged"] / d["denoised"].where(d["denoised"] > 0)
d.to_csv(f"reports/dada2_per_sample_QC_{tag}.tsv", sep="\t")

s = d[~ctrl]
print("STOOL n =", len(s))
tot = s[need].sum()
print("stage totals:", tot.astype(int).to_dict())
print("overall non-chimeric / input: %.1f%%" % (100 * tot["non-chimeric"] / tot["input"]))
print("merged / denoised (pooled): %.1f%%" % (100 * tot["merged"] / tot["denoised"]))
print("final reads per sample: min %d  median %d  max %d" % tuple(s["non-chimeric"].quantile([0, .5, 1])))
print("samples < 1,000 final reads (PLAN exclusion rule):", s.index[s["non-chimeric"] < 1000].tolist())
print("samples retaining < 50%:", s.index[s["retained_pct"] < 50].tolist())
print("\nCONTROLS final reads:", d.loc[ctrl, "non-chimeric"].astype(int).to_dict())
