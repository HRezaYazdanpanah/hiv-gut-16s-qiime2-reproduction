"""Numeric checks after filtering/rarefaction (pooled, no group labels).
Usage: python scripts/11_check_tables.py <depth>
"""
import sys
from pathlib import Path
import biom
import numpy as np
import pandas as pd

depth = int(sys.argv[1])
def load(name):
    f = list(Path(f"work/export_{name}").glob("*.biom"))
    assert len(f) == 1, name
    return biom.load_table(str(f[0]))

t_all, t_bact = load("table_280_190"), load("table_280_190.bact")
t_stool, t_ctrl = load("table_stool"), load("table_controls")
tot = lambda t: int(t.sum())
print(f"all samples, all features : {t_all.shape[0]} ASVs, {tot(t_all)} reads")
print(f"after taxonomy filter     : {t_bact.shape[0]} ASVs, {tot(t_bact)} reads "
      f"({100 * (1 - tot(t_bact) / tot(t_all)):.2f}% reads removed)")
print(f"stool table               : {t_stool.shape[1]} samples, {tot(t_stool)} reads")
print(f"control table             : {t_ctrl.shape[1]} samples, {tot(t_ctrl)} reads")
assert tot(t_stool) + tot(t_ctrl) == tot(t_bact), "read counts not conserved"
s = t_stool.sum(axis="sample")
print(f"stool reads/sample after filter: min {int(s.min())} median {int(np.median(s))} max {int(s.max())}")
print(f"samples below depth {depth}: {int((s < depth).sum())}")

# taxonomy rank structure (to pick the genus level for collapse)
tax = pd.read_csv("reports/taxonomy_export/taxonomy.tsv", sep="\t", index_col=0)
ranks = tax["Taxon"].str.split(";").str.len()
print("\ntaxon string length (number of ranks):", ranks.value_counts().sort_index().to_dict())
print("example deepest string:", tax.loc[ranks.idxmax(), "Taxon"])

# controls: top 5 genera-level strings by reads (descriptive)
c = t_ctrl.sum(axis="observation")
ids = t_ctrl.ids(axis="observation")
top = pd.Series(c, index=ids).sort_values(ascending=False).head(5)
print("\ncontrols, top 5 features:")
for fid, n in top.items():
    print(f"  {int(n):>4d}  {tax.loc[fid, 'Taxon'].split(';')[-1].strip() if fid in tax.index else 'NA'}")

for name in ("beta_braycurtis", "beta_jaccard", "beta_unweighted_unifrac", "beta_weighted_unifrac"):
    d = pd.read_csv(f"work/export_div/{name}/distance-matrix.tsv", sep="\t", index_col=0)
    assert d.shape == (118, 118) and not d.isna().any().any(), name
for name in ("alpha_shannon", "alpha_observed_features"):
    a = pd.read_csv(f"work/export_div/{name}/alpha-diversity.tsv", sep="\t", index_col=0)
    assert len(a) == 118 and not a.isna().any().any(), name
print("\nPASS: 4 distance matrices 118x118, 2 alpha vectors n=118, no NA.")
