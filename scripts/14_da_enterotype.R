# Phase 3: genus-level DA (ANCOM-BC2 + DESeq2, same table, same model) and
# descriptive enterotype check (PLAN.md section 7).
# Usage: Rscript scripts/14_da_enterotype.R
# Outputs (aggregate only): reports/da/*.tsv, reports/enterotype_check.tsv
suppressPackageStartupMessages({ library(ANCOMBC); library(DESeq2) })
set.seed(20261203)
dir.create("reports/da", recursive = TRUE, showWarnings = FALSE)

meta <- read.delim("data/meta/metadata.tsv", check.names = FALSE, stringsAsFactors = FALSE)
meta <- meta[meta$sample_type == "sample", ]
rownames(meta) <- meta[["sample-id"]]
meta$group <- factor(meta$sexual_orientation, levels = c("nonMSM", "MSM"))

x <- read.delim("work/genus/genus_counts.tsv", skip = 1, row.names = 1,
                check.names = FALSE, comment.char = "")
x <- as.matrix(x[, rownames(meta)])
stopifnot(ncol(x) == 118, !anyNA(x), all(x == round(x)))
storage.mode(x) <- "integer"
cat("Genus-level groups (all):", nrow(x), "| total reads:", sum(x), "\n")

# ---------- Enterotype check (descriptive) ----------
rel <- sweep(x, 2, colSums(x), "/")
gname <- sub(".*;g__", "", rownames(x))
cat("Prevotellaceae genera present:",
    paste(unique(gname[grepl("f__Prevotellaceae", rownames(x))]), collapse = ", "), "\n")
P <- colSums(rel[gname %in% c("Prevotella", "Segatella"), , drop = FALSE])
B <- colSums(rel[gname == "Bacteroides", , drop = FALSE])
mine <- ifelse(P > B, "Prevotella", "Bacteroides")
pub <- meta$dominating_genus_published
ct <- table(this_workflow = mine, published = pub)
print(ct)
cat("Agreement:", sum(mine == pub), "/", length(pub), "\n\n")
write.table(as.data.frame(ct), "reports/enterotype_check.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE)

# ---------- Prevalence filter (>= 10% of 118 = 12 samples) ----------
prev <- rowSums(x > 0)
xf <- x[prev >= ceiling(0.10 * ncol(x)), ]
cat("Eligible genera (prevalence >= 12/118):", nrow(xf), "\n")
zs <- data.frame(taxon = rownames(xf),
                 n_nonzero_nonMSM = rowSums(xf[, meta$group == "nonMSM"] > 0),
                 n_nonzero_MSM = rowSums(xf[, meta$group == "MSM"] > 0))
cat("Genera with zero support in one group:",
    sum(zs$n_nonzero_nonMSM == 0 | zs$n_nonzero_MSM == 0), "\n")

# ---------- ANCOM-BC2 ----------
ab <- ancombc2(data = xf, taxa_are_rows = TRUE, meta_data = meta,
               fix_formula = "group", p_adj_method = "BH", prv_cut = 0,
               lib_cut = 0, struc_zero = FALSE, neg_lb = FALSE,
               pseudo_sens = TRUE, alpha = 0.05, n_cl = 2, verbose = FALSE)$res
ab <- data.frame(taxon = ab$taxon, ab_lfc = ab$lfc_groupMSM, ab_se = ab$se_groupMSM,
                 ab_p = ab$p_groupMSM, ab_q = ab$q_groupMSM,
                 ab_passed_ss = ab$passed_ss_groupMSM)

# ---------- DESeq2 ----------
dds <- DESeqDataSetFromMatrix(xf, colData = meta, design = ~ group)
dds <- estimateSizeFactors(dds, type = "poscounts")
dds <- tryCatch(DESeq(dds, quiet = TRUE),
                error = function(e) { message("parametric fit failed: ", e$message,
                                              " -> fitType='local'")
                                      DESeq(dds, fitType = "local", quiet = TRUE) })
r <- results(dds, contrast = c("group", "MSM", "nonMSM"),
             independentFiltering = FALSE, pAdjustMethod = "BH")
ds <- data.frame(taxon = rownames(r), ds_log2fc = r$log2FoldChange, ds_se = r$lfcSE,
                 ds_p = r$pvalue, ds_q = r$padj)

# ---------- Merge, audit, agreement ----------
m <- merge(merge(zs, ab, by = "taxon", all = TRUE), ds, by = "taxon", all = TRUE)
m$genus <- sub(".*;g__", "", m$taxon)
cat("Residual Df (both models): n - 2 =", ncol(xf) - 2, "\n")
cat("Not evaluable (NA p): ANCOM-BC2", sum(is.na(m$ab_p)), "| DESeq2", sum(is.na(m$ds_p)), "\n")
sigA <- !is.na(m$ab_q) & m$ab_q < 0.05
sigD <- !is.na(m$ds_q) & m$ds_q < 0.05
m$agreement <- ifelse(sigA & sigD, "both", ifelse(sigA, "ANCOM-BC2 only",
                      ifelse(sigD, "DESeq2 only", "neither")))
m$same_direction <- sign(m$ab_lfc) == sign(m$ds_log2fc)
m <- m[order(m$ab_q, m$ds_q), ]
# recompute flags AFTER reordering (bug fix 2026-12-03: summary rows were misaligned)
sigA <- !is.na(m$ab_q) & m$ab_q < 0.05
sigD <- !is.na(m$ds_q) & m$ds_q < 0.05
write.table(m, "reports/da/genus_da_ancombc2_deseq2.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

summ <- data.frame(
  metric = c("eligible genera", "ANCOM-BC2 q<0.05", "ANCOM-BC2 q<0.05 and passed_ss",
             "DESeq2 q<0.05", "both q<0.05", "both q<0.05, same direction",
             "ANCOM-BC2 q<0.25", "DESeq2 q<0.25"),
  value = c(nrow(xf), sum(sigA), sum(sigA & m$ab_passed_ss %in% TRUE), sum(sigD),
            sum(sigA & sigD), sum(sigA & sigD & m$same_direction %in% TRUE),
            sum(m$ab_q < 0.25, na.rm = TRUE), sum(m$ds_q < 0.25, na.rm = TRUE)))
write.table(summ, "reports/da/da_summary.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(summ, row.names = FALSE)
cat("\nAgreement table:\n"); print(table(m$agreement))
cat("\nTop 15 by ANCOM-BC2 q:\n")
print(head(m[, c("genus", "n_nonzero_nonMSM", "n_nonzero_MSM", "ab_lfc", "ab_q",
                 "ab_passed_ss", "ds_log2fc", "ds_q")], 15), row.names = FALSE, digits = 3)
cat("\nSaved reports/da/ and reports/enterotype_check.tsv\n")
