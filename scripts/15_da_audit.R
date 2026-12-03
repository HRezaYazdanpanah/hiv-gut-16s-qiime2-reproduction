# Phase 3 audit of DA results (post hoc diagnostics; does not change the planned tests).
# Usage: Rscript scripts/15_da_audit.R
suppressPackageStartupMessages({ library(ANCOMBC); library(DESeq2) })
set.seed(20261203)
meta <- read.delim("data/meta/metadata.tsv", check.names = FALSE, stringsAsFactors = FALSE)
meta <- meta[meta$sample_type == "sample", ]; rownames(meta) <- meta[["sample-id"]]
meta$group <- factor(meta$sexual_orientation, levels = c("nonMSM", "MSM"))
x <- read.delim("work/genus/genus_counts.tsv", skip = 1, row.names = 1,
                check.names = FALSE, comment.char = "")
x <- as.matrix(x[, rownames(meta)]); storage.mode(x) <- "integer"
xf <- x[rowSums(x > 0) >= 12, ]
m <- read.delim("reports/da/genus_da_ancombc2_deseq2.tsv", check.names = FALSE)

# 1. Raw descriptive direction per genus (relative abundance, all genera of the full table)
rel <- sweep(x, 2, colSums(x), "/")[m$taxon, ]
g <- meta$group
m$mean_relab_nonMSM <- rowMeans(rel[, g == "nonMSM"])
m$mean_relab_MSM    <- rowMeans(rel[, g == "MSM"])
m$prev_nonMSM <- round(m$n_nonzero_nonMSM / sum(g == "nonMSM"), 3)
m$prev_MSM    <- round(m$n_nonzero_MSM / sum(g == "MSM"), 3)
m$raw_direction <- sign(m$mean_relab_MSM - m$mean_relab_nonMSM)
m$low_support <- pmin(m$n_nonzero_nonMSM, m$n_nonzero_MSM) < 5
sigA <- m$ab_q < 0.05; sigD <- m$ds_q < 0.05
m$conflict <- sigA & sigD & sign(m$ab_lfc) != sign(m$ds_log2fc)

# 2. Global normalisation offsets used by each method
ab <- ancombc2(data = xf, taxa_are_rows = TRUE, meta_data = meta, fix_formula = "group",
               p_adj_method = "BH", prv_cut = 0, lib_cut = 0, struc_zero = FALSE,
               neg_lb = FALSE, pseudo_sens = FALSE, n_cl = 2, verbose = FALSE)
sf_ab <- ab$samp_frac[rownames(meta)]
dds <- estimateSizeFactors(DESeqDataSetFromMatrix(xf, meta, ~ group), type = "poscounts")
sf_ds <- log(sizeFactors(dds))
cat("Mean log sampling fraction (ANCOM-BC2) MSM - nonMSM:",
    round(mean(sf_ab[g == "MSM"], na.rm = TRUE) - mean(sf_ab[g == "nonMSM"], na.rm = TRUE), 3),
    "| NA:", sum(is.na(sf_ab)), "\n")
cat("Mean log size factor (DESeq2) MSM - nonMSM:",
    round(mean(sf_ds[g == "MSM"]) - mean(sf_ds[g == "nonMSM"]), 3), "\n")
cat("Rerun SE NaN count (ANCOM-BC2):", sum(is.na(ab$res$se_groupMSM)), "\n\n")

# 3. Agreement with the raw direction among significant genera
for (nm in c("ab_lfc", "ds_log2fc")) {
  s <- if (nm == "ab_lfc") sigA else sigD
  cat(nm, ": significant", sum(s), "| same sign as raw mean difference",
      sum(sign(m[[nm]][s]) == m$raw_direction[s]), "\n")
}
cat("Significant in either method with low support (<5 nonzero in a group):",
    sum((sigA | sigD) & m$low_support), "\n")
cat("Both significant, opposite direction:", sum(m$conflict), "\n\n")

show <- c("genus", "prev_nonMSM", "prev_MSM", "mean_relab_nonMSM", "mean_relab_MSM",
          "ab_lfc", "ab_q", "ds_log2fc", "ds_q")
cat("== Opposite-direction genera ==\n")
print(m[m$conflict, show], row.names = FALSE, digits = 3)
cat("\n== Significant + low support ==\n")
print(m[(sigA | sigD) & m$low_support, show], row.names = FALSE, digits = 3)

write.table(m, "reports/da/genus_da_audited.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nSaved reports/da/genus_da_audited.tsv\n")
