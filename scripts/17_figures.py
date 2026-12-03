"""Two figures for the README (no sample IDs shown).
Fig 1: PCoA (Bray-Curtis and weighted UniFrac), coloured by group, rarefied table.
Fig 2: robust genera: ANCOM-BC2 lfc +/- SE and DESeq2 log2FC +/- SE.
Usage: python scripts/17_figures.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skbio import DistanceMatrix
from skbio.stats.ordination import pcoa

Path("figures").mkdir(exist_ok=True)
meta = pd.read_csv("data/meta/metadata.tsv", sep="\t", index_col=0)
meta = meta[meta["sample_type"] == "sample"]
perm = pd.read_csv("reports/primary/permanova.tsv", sep="\t")
COL = {"MSM": "#d95f02", "nonMSM": "#1b9e77"}
LAB = {"MSM": "MSM (n=79)", "nonMSM": "non-MSM (n=39)"}

fig, axes = plt.subplots(1, 2, figsize=(10, 4.4))
for ax, (name, title) in zip(axes, [("braycurtis", "Bray-Curtis"),
                                    ("weighted_unifrac", "Weighted UniFrac")]):
    d = pd.read_csv(f"work/export_div/beta_{name}/distance-matrix.tsv", sep="\t", index_col=0)
    d = d.loc[meta.index, meta.index]
    res = pcoa(DistanceMatrix(d.values, ids=list(d.index)), number_of_dimensions=2)
    pc = res.samples.iloc[:, :2].values
    ve = 100 * res.proportion_explained.iloc[:2].values
    for g in ("nonMSM", "MSM"):
        s = (meta["sexual_orientation"] == g).values
        ax.scatter(pc[s, 0], pc[s, 1], s=18, alpha=0.75, c=COL[g], label=LAB[g], edgecolors="none")
    row = perm[(perm.analysis == "unadjusted_all") & (perm.distance == name)].iloc[0]
    ax.set(title=f"{title}\nPERMANOVA R² = {row.R2:.3f}, p = {row.p:.4f}",
           xlabel=f"PC1 ({ve[0]:.1f}%)", ylabel=f"PC2 ({ve[1]:.1f}%)")
    ax.axhline(0, lw=0.4, c="grey"); ax.axvline(0, lw=0.4, c="grey")
axes[0].legend(frameon=False, fontsize=9)
fig.suptitle("Gut microbiota of 118 PLWH, rarefied to 24,736 reads (unadjusted model; plot for orientation)",
             fontsize=9)
fig.tight_layout()
fig.savefig("figures/fig1_pcoa.png", dpi=180)
plt.close(fig)

m = pd.read_csv("reports/da/genus_da_audited.tsv", sep="\t")
r = m[m["robust"]].copy()
r["label"] = np.where(r["genus"].duplicated(keep=False) | r["genus"].str.contains("Incertae|__"),
                      r["taxon"].str.split(";").str[-2].str.replace("f__", "") + " " + r["genus"],
                      r["genus"])
r = r.sort_values("ab_lfc")
y = np.arange(len(r))
fig, axes = plt.subplots(1, 2, figsize=(10, 0.35 * len(r) + 1.6), sharey=True)
for ax, est, se, title in [(axes[0], "ab_lfc", "ab_se", "ANCOM-BC2 (natural-log fold change)"),
                           (axes[1], "ds_log2fc", "ds_se", "DESeq2 (log2 fold change)")]:
    c = np.where(r[est] > 0, COL["MSM"], COL["nonMSM"])
    ax.errorbar(r[est], y, xerr=r[se], fmt="none", ecolor="grey", lw=1)
    ax.scatter(r[est], y, c=c, s=30, zorder=3)
    ax.axvline(0, c="black", lw=0.6)
    ax.set_title(title, fontsize=10); ax.set_xlabel("estimate ± 1 SE (MSM vs non-MSM)")
axes[0].set_yticks(y); axes[0].set_yticklabels(r["label"], fontsize=9, style="italic")
fig.suptitle(f"{len(r)} genera significant in both methods (q<0.05), same direction, "
             "ANCOM-BC2 sensitivity check passed, ≥5 non-zero samples per group", fontsize=9)
fig.tight_layout()
fig.savefig("figures/fig2_da_robust.png", dpi=180)
plt.close(fig)
print("Saved figures/fig1_pcoa.png and figures/fig2_da_robust.png")
print("PCoA rows used:", len(meta), "| robust genera plotted:", len(r))
