# Final DA summary from the audited table (post hoc reporting rule, logged).
# Robust set = q<0.05 in BOTH methods, same sign, ANCOM-BC2 passed_ss TRUE,
#              and >= 5 nonzero samples in EACH group.
# Usage: Rscript scripts/16_da_final.R
m <- read.delim("reports/da/genus_da_audited.tsv", check.names = FALSE)
sigA <- !is.na(m$ab_q) & m$ab_q < 0.05
sigD <- !is.na(m$ds_q) & m$ds_q < 0.05
same <- sign(m$ab_lfc) == sign(m$ds_log2fc)
m$robust <- sigA & sigD & same %in% TRUE & m$ab_passed_ss %in% TRUE & !m$low_support

summ <- data.frame(
  metric = c("eligible genera", "ANCOM-BC2 q<0.05", "ANCOM-BC2 q<0.05 and passed_ss",
             "DESeq2 q<0.05", "both q<0.05", "both q<0.05, same direction",
             "both q<0.05, opposite direction", "significant in either, low support",
             "robust set", "robust: higher in MSM", "robust: higher in nonMSM",
             "ANCOM-BC2 q<0.25", "DESeq2 q<0.25"),
  value = c(nrow(m), sum(sigA), sum(sigA & m$ab_passed_ss %in% TRUE), sum(sigD),
            sum(sigA & sigD), sum(sigA & sigD & same %in% TRUE),
            sum(sigA & sigD & same %in% FALSE), sum((sigA | sigD) & m$low_support),
            sum(m$robust), sum(m$robust & m$ab_lfc > 0), sum(m$robust & m$ab_lfc < 0),
            sum(m$ab_q < 0.25, na.rm = TRUE), sum(m$ds_q < 0.25, na.rm = TRUE)))
write.table(summ, "reports/da/da_summary_final.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

r <- m[m$robust, c("genus", "prev_nonMSM", "prev_MSM", "ab_lfc", "ab_q", "ds_log2fc", "ds_q")]
r <- r[order(-r$ab_lfc), ]
write.table(r, "reports/da/da_robust_genera.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(m, "reports/da/genus_da_audited.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(summ, row.names = FALSE)
cat("\nRobust genera:\n"); print(r, row.names = FALSE, digits = 3)
