# Phase 3, primary + sensitivity community tests (PLAN.md sections 5-7).
# Usage: Rscript scripts/12_beta_alpha_tests.R
# Output: reports/primary/*.tsv  (aggregate results only, no sample-level tables)
suppressPackageStartupMessages(library(vegan))
set.seed(20261203)
PERM <- 9999
dir.create("reports/primary", recursive = TRUE, showWarnings = FALSE)

meta <- read.delim("data/meta/metadata.tsv", check.names = FALSE, stringsAsFactors = FALSE)
meta <- meta[meta$sample_type == "sample", ]
rownames(meta) <- meta[["sample-id"]]
meta$group <- factor(meta$sexual_orientation, levels = c("nonMSM", "MSM"))
meta$Gender <- factor(meta$Gender)
meta$age_group_45 <- factor(meta$age_group_45)
meta$BMI_group <- factor(meta$BMI_group)
stopifnot(nrow(meta) == 118, !anyNA(meta$group))

cat("== Cell sizes (aggregate) ==\n")
print(table(group = meta$group))
print(table(group = meta$group, Gender = meta$Gender))
cat("NA in covariates:",
    sapply(meta[, c("Gender", "age_group_45", "BMI_group")], function(x) sum(is.na(x))), "\n")
cat("age_group_45 levels:", levels(meta$age_group_45), "| BMI_group levels:", levels(meta$BMI_group), "\n\n")

read_dm <- function(name) {
  d <- as.matrix(read.delim(file.path("work/export_div", name, "distance-matrix.tsv"),
                            row.names = 1, check.names = FALSE))
  d <- d[rownames(meta), rownames(meta)]
  stopifnot(identical(rownames(d), rownames(meta)), !anyNA(d))
  as.dist(d)
}
dists <- c(braycurtis = "beta_braycurtis", jaccard = "beta_jaccard",
           unweighted_unifrac = "beta_unweighted_unifrac",
           weighted_unifrac = "beta_weighted_unifrac")

tidy <- function(a, analysis, distance, n) {
  out <- data.frame(analysis = analysis, distance = distance, n = n,
                    term = rownames(a), Df = a$Df, R2 = round(a$R2, 4),
                    F = round(a$F, 3), p = a$`Pr(>F)`, row.names = NULL)
  out
}

res <- list(); disp <- list()
for (nm in names(dists)) {
  d <- read_dm(dists[[nm]])
  # Primary / sensitivity by distance: unadjusted, all 118
  a <- adonis2(d ~ group, data = meta, permutations = PERM)
  res[[length(res) + 1]] <- tidy(a, "unadjusted_all", nm, nrow(meta))
  # PERMDISP
  bd <- betadisper(d, meta$group, type = "median")
  pt <- permutest(bd, permutations = PERM)
  disp[[length(disp) + 1]] <- data.frame(
    distance = nm, F = round(pt$tab$F[1], 3), p = pt$tab$`Pr(>F)`[1],
    mean_dist_nonMSM = round(mean(bd$distances[meta$group == "nonMSM"]), 4),
    mean_dist_MSM = round(mean(bd$distances[meta$group == "MSM"]), 4))
}

# Sensitivity 1: men only, Bray-Curtis
d <- read_dm("beta_braycurtis")
men <- rownames(meta)[tolower(meta$Gender) %in% c("male", "m", "man")]
cat("Men-only n:", length(men), "\n"); print(table(meta[men, "group"]))
dm <- as.dist(as.matrix(d)[men, men])
a <- adonis2(dm ~ group, data = meta[men, ], permutations = PERM)
res[[length(res) + 1]] <- tidy(a, "men_only", "braycurtis", length(men))

# Sensitivity 2: adjusted, marginal terms, Bray-Curtis
keep <- rownames(meta)[complete.cases(meta[, c("Gender", "age_group_45", "BMI_group")])]
md <- droplevels(meta[keep, ])
a <- adonis2(as.dist(as.matrix(d)[keep, keep]) ~ group + Gender + age_group_45 + BMI_group,
             data = md, permutations = PERM, by = "margin")
res[[length(res) + 1]] <- tidy(a, "adjusted_margin", "braycurtis", length(keep))

res <- do.call(rbind, res); disp <- do.call(rbind, disp)
write.table(res, "reports/primary/permanova.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(disp, "reports/primary/permdisp.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# Alpha diversity (secondary): Kruskal-Wallis, as in the paper
alpha <- list()
for (m in c("shannon", "observed_features")) {
  a <- read.delim(file.path("work/export_div", paste0("alpha_", m), "alpha-diversity.tsv"),
                  row.names = 1, check.names = FALSE)
  x <- a[rownames(meta), 1]; stopifnot(!anyNA(x))
  kw <- kruskal.test(x ~ meta$group)
  alpha[[m]] <- data.frame(metric = m,
    median_nonMSM = round(median(x[meta$group == "nonMSM"]), 3),
    median_MSM = round(median(x[meta$group == "MSM"]), 3),
    KW_chi2 = round(unname(kw$statistic), 3), p = signif(kw$p.value, 3))
}
alpha <- do.call(rbind, alpha)
write.table(alpha, "reports/primary/alpha_kruskal.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n== PERMANOVA ==\n"); print(res, row.names = FALSE)
cat("\n== PERMDISP ==\n"); print(disp, row.names = FALSE)
cat("\n== Alpha (Kruskal-Wallis) ==\n"); print(alpha, row.names = FALSE)
cat("\nResidual Df per model:", paste(res$analysis[res$term == "Residual"],
                                      res$Df[res$term == "Residual"], collapse = "; "), "\n")
cat("Saved reports/primary/{permanova,permdisp,alpha_kruskal}.tsv\n")
