# Analysis plan (plan-v1)

Written before any result split by group. Changes after this commit go to
`DECISIONS_LOG.md` as dated amendments that state whether results had been seen.

## 1. Aim

Reproduce the main community-level comparison of Kehrmann et al. (2025),
*Front Cell Infect Microbiol* 15:1568352 (PMID 40406514), with an independent
QIIME 2 workflow. This is a reproduction exercise, not a review of the
original study. Differences are reported neutrally with possible technical
reasons.

**Question.** In this cohort of 118 people living with HIV, does overall gut
bacterial community composition differ between MSM and non-MSM individuals
(the paper's wording)?

**Paper result to compare with.** PERMANOVA significant for unweighted and
weighted UniFrac, Bray-Curtis and Jaccard (p < 0.001 for all); Shannon
higher in MSM (p = 0.023); 49 genera different by MaAsLin2 (q < 0.25).

## 2. Data

| Item | Value |
|---|---|
| BioProject | PRJNA1208265 (SRA study SRP556215) |
| Runs | 124: 118 stool samples, 6 negative controls (E1-E3, N1-N3) |
| Sequencing | Illumina MiSeq, paired-end 2x301, amplicon |
| Region | V3-V4. The 2025 paper cites Kehrmann et al. 2019 (*J Infect Dis* 219:497) for library preparation, which used 341F / 785R of Klindworth et al. (2013). Reverse reads start with `GACTACHVGGGTATCTAATCC` (785R) in a 1,000-read check. Forward primer to be confirmed in the primer audit. |
| Download | 248 FASTQ files, MD5 verified against ENA (2026-12-01) |
| Grouping variable | `sexual_orientation` (MSM / nonMSM), SRA run attribute deposited by the authors: 79 / 39 |

Only the variables named in this plan are used. No other clinical columns
from the run table are analysed.

## 3. Samples

- All 118 stool samples are processed. No subsetting.
- The 6 negative controls go through DADA2 and taxonomy and are reported
  descriptively (reads, top ASVs). They are excluded from all statistics.
- Exclusion rule, applied blind to group: a stool sample with < 1,000
  non-chimeric reads after DADA2 is excluded and logged.
- One sample per person is assumed (118 sample IDs, 118 participants in the paper).

## 4. Processing (technical decisions, made blind to group)

| Step | Rule |
|---|---|
| Primer audit | first 1,000 reads per file; primers confirmed before trimming |
| Primer removal | q2-cutadapt, settings decided from the audit |
| Truncation | chosen from pooled quality plots, logged before DADA2 |
| DADA2 | `denoise-paired`, consensus chimera removal; one error model (run mapping not public) |
| Taxonomy | classifier decided before taxonomy and logged; must match V3-V4 |
| Tree | MAFFT + FastTree, midpoint-rooted |
| Rarefaction | depth chosen from pooled library sizes only; diversity analyses only |

## 5. Primary analysis

- **Test.** PERMANOVA, vegan `adonis2`, `distance ~ sexual_orientation`,
  9,999 permutations, fixed seed.
- **Model.** Unadjusted, matching the paper.
- **Distances.** Bray-Curtis (primary). Jaccard, unweighted and weighted
  UniFrac as sensitivity, same model.
- **Report.** R², pseudo-F and p for each distance.
- **Dispersion.** PERMDISP (`betadisper`) on each distance, reported next
  to PERMANOVA.

## 6. Sensitivity analyses (pre-specified)

1. **Men only.** Same model in male participants (MSM vs non-MSM men),
   because all MSM are male while non-MSM include women.
2. **Adjusted.** `distance ~ sexual_orientation + Gender + age_group_45 + BMI_group`,
   marginal terms (`by = "margin"`), Bray-Curtis only.

Before reporting any p-value, check residual degrees of freedom and cell
sizes for each model.

## 7. Secondary analyses

- **Alpha diversity.** Shannon and observed features on the rarefied
  table; Kruskal-Wallis MSM vs non-MSM, to compare with the paper's
  p = 0.023.
- **Differential abundance (genus level).**
  - Methods: ANCOM-BC2 and DESeq2 on the same unrarefied genus table, same
    model (`~ sexual_orientation`).
  - Prevalence filter: genus present in ≥ 10% of the 118 samples (the
    paper's MaAsLin2 minimum prevalence 0.1).
  - Multiple testing: Benjamini-Hochberg. Primary threshold q < 0.05. The
    number of genera at q < 0.25 is also reported, for comparison with the
    paper's 49.
  - DESeq2 size factors: `poscounts`.
  - Before reporting: residual degrees of freedom, zero-support per group,
    and ANCOM-BC2's sensitivity flag.
  - Agreement table between the two methods: both / ANCOM-BC2 only /
    DESeq2 only, and direction agreement.
- **Enterotype check (descriptive).** Per-sample dominant genus (Prevotella
  vs Bacteroides, highest relative abundance) from this workflow,
  cross-tabulated against the authors' `dominating_genus` column. Agreement
  is reported as a count. No new test.

## 8. Out of scope

Weight gain, ART regimen and functional prediction (PICRUSt2) are not
analysed here.

## 9. Privacy

- The cohort is people living with HIV.
- Only author-published SRA variables are used, with the paper's wording
  for groups.
- No sample-level table joined to group labels is committed. The repo holds
  aggregate results only.
- No statements about individuals or behaviour beyond the paper's own wording.

## 10. Done when

Comparison-with-paper table, DESeq2 vs ANCOM-BC2 agreement table, two
figures and README exist; every number in the README matches a file in
`reports/`; repo < 20 MB.

## Software

QIIME 2 2026.7 (amplicon distribution), R 4.5.2, vegan 2.7.3, ANCOMBC 2.12.0,
DESeq2 (version recorded when installed).
