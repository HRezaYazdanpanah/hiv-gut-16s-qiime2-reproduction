# Gut microbiota and sexual behaviour in people living with HIV: a QIIME 2 reproduction

I reanalysed the public 16S rRNA stool data of Kehrmann et al. (2025) with
an independent QIIME 2 workflow. The aim was to reproduce the paper's main
community-level comparison, MSM vs non-MSM (the paper's wording), from the
raw reads.

This is a reproduction exercise. It is not a review of the original study.
Where my results differ, I list possible technical reasons (pipeline,
database, filtering, model). The analysis plan was committed before any
group-level result (git tag `plan-v1`), and every later decision is in
`DECISIONS_LOG.md` with a note on whether I had seen results.

## Summary

**Question.** In 118 people living with HIV, does overall gut bacterial
community composition differ between MSM and non-MSM individuals?

**Data.** 118 stool samples and 6 negative controls from BioProject
PRJNA1208265. V3-V4 region (341F/785R), Illumina MiSeq 2x301. Group labels
come from the SRA run attributes deposited by the authors.

**What I found.**

1. **Community composition differed between MSM and non-MSM** in all four
   distance measures (PERMANOVA, unadjusted, 9,999 permutations, p = 0.0001
   each). The group explained 3.1% (Jaccard) to 10.5% (weighted UniFrac) of
   the variation. This agrees with the paper (p < 0.001 for all four).
2. **The difference remained after adjustment.**
   - Men only (n = 95), Bray-Curtis: R² = 0.023, p = 0.0011.
   - Adjusted for gender, age group and BMI group: R² = 0.017, p = 0.0022.
3. **No significant difference in dispersion** (PERMDISP p = 0.08 to 0.94).
   The groups differ mainly in where they sit, not in how spread out they
   are.
4. **Shannon diversity was higher in MSM** (median 6.46 vs 5.87,
   Kruskal-Wallis p = 0.0002). This is the same direction as the paper
   (p = 0.023).
5. **Genus-level differential abundance.**
   - ANCOM-BC2 flagged 93 of 224 genera and DESeq2 flagged 31 (q < 0.05);
     24 were flagged by both.
   - 13 genera met all robustness criteria (both methods, same direction,
     sensitivity check passed, enough non-zero samples).
   - Segatella (the former *Prevotella copri* group), Succinivibrio and
     Catenibacterium were higher in MSM. Bacteroides and Alistipes were
     higher in non-MSM.
6. **My Prevotella/Bacteroides classification matched the authors'
   published `dominating_genus` label in 115 of 118 samples.**

![PCoA](figures/fig1_pcoa.png)

*Bray-Curtis and weighted UniFrac PCoA of 118 samples, rarefied to 24,736
reads. Unadjusted and for orientation only; the tests are in the tables below.*

## Comparison with the original paper

| Paper finding | This reanalysis | Agreement | Likely reason for any difference |
|---|---|---|---|
| 118 samples analysed | 118 stool samples, none excluded | agree | — |
| 1,203,899 reads after QC; min 5,667, median 10,080 per sample | 6,085,695 reads; min 24,736, median 49,950 | differs | Truncation and filter settings are not reported in the paper. Here: primer removal, 280/190 truncation, maxEE 2/2 |
| Rarefaction depth 5,667 | 24,736 | differs (by design) | Depth set to the smallest sample in this run |
| Shannon higher in MSM (p = 0.023) | Higher in MSM (p = 0.0002) | agree | — |
| PERMANOVA significant for 4 distances (p < 0.001) | p = 0.0001 for all 4; R² 0.031-0.105 | agree | — |
| Two clusters: Prevotella-dominated 67 (abstract) / 68 (results), Bacteroides-dominated about 50 | 70 / 48 by P/B ratio; 115/118 match the published `dominating_genus` | agree | Database naming (Prevotella → Segatella in SILVA 144) |
| 49 genera differ MSM vs non-MSM (MaAsLin2, q < 0.25) | q < 0.25: ANCOM-BC2 150, DESeq2 78. q < 0.05: 93 / 31; 24 in both; 13 robust | partly | Different DA methods, database (Greengenes 13_8 vs SILVA 144), prevalence handling |
| Prevotella higher in MSM, Bacteroides higher in non-MSM | Segatella higher in MSM; Bacteroides lower in MSM (both methods) | agree | Genus renamed in SILVA 144 |
| Succinivibrio, Catenibacterium over-represented in Prevotella-dominated samples | Higher in MSM (both methods) | partly | Different comparison (enterotype vs sexual behaviour) |

## Data and design

| | |
|---|---|
| Source | Kehrmann J et al. *Front Cell Infect Microbiol* 2025;15:1568352 (PMID 40406514) |
| Accession | BioProject PRJNA1208265, 124 runs |
| Samples | 118 stool samples (79 MSM, 39 non-MSM); 6 negative controls (E1-E3, N1-N3), reported descriptively only |
| Grouping | `sexual_orientation` SRA run attribute, deposited by the authors |
| Covariates (sensitivity only) | `Gender`, `age_group_45`, `BMI_group` |
| Not analysed | weight gain, ART regimen, functional prediction |

All MSM are male, while the non-MSM group includes 23 women and 16 men. For
this reason a men-only model was pre-specified.

## Methods

| Step | Tool | Main settings | Scripts |
|---|---|---|---|
| Download | ENA | 248 FASTQ files, MD5 verified | 01 |
| Import | QIIME 2 | paired-end manifest, Phred33 | 02-03 |
| Primer audit | Python | first 1,000 reads per file. 341F at the start of 90.6% of R1 and 785R at the start of 87.9% of R2; read-through < 0.5% | 04 |
| Primer removal | q2-cutadapt | 5' 341F/785R, error rate 0.1, untrimmed pairs discarded | 05 |
| Denoise | DADA2 `denoise-paired` | truncate 280/190, maxEE 2/2, min overlap 12, consensus chimera removal, one error model | 06-07 |
| Taxonomy | `classify-sklearn` | SILVA 144 NR99 uniform, V3V4 341f-806r classifier, confidence 0.7 | 08 |
| Tree | MAFFT, FastTree | midpoint-rooted | 09 |
| Filter, rarefy, diversity | QIIME 2 | unassigned / mitochondria / chloroplast / eukaryota removed; rarefied to 24,736 (seed 20261203); diversity only | 10-11 |
| PERMANOVA, PERMDISP, alpha | vegan, R | `adonis2`, 9,999 permutations; `betadisper`; Kruskal-Wallis | 12 |
| Differential abundance | ANCOMBC, DESeq2 | genus level (level 7), prevalence ≥ 10% (12/118), unrarefied counts, `~ group`, BH; DESeq2 `poscounts`, no independent filtering | 13-16 |
| Figures | Python | | 17 |

**Multiple testing.** Benjamini-Hochberg within each DA method. The
primary threshold is q < 0.05. The count at q < 0.25 is shown only for
comparison with the paper.

**Software.**
- QIIME 2 2026.7 (scikit-learn 1.7.1)
- R 4.5.2: vegan 2.7.3, ANCOMBC 2.12.0, DESeq2 1.50.2

## Results

### Read processing (118 stool samples)

| Stage | Read pairs | % of DADA2 input |
|---|---:|---:|
| Raw | 10,975,219 | |
| After primer removal (DADA2 input) | 10,267,486 | 100 |
| Passed filter | 7,085,697 | 69.0 |
| Denoised | 6,883,467 | 67.0 |
| Merged | 6,619,575 | 64.5 |
| Non-chimeric | 6,085,979 | 59.3 |

- **Main loss.** The largest loss was at quality filtering, driven by the
  reverse reads. Merging kept 96.2% of denoised reads, so the 280/190
  truncation left enough overlap.
- **Fallback rule.** A rule set before DADA2 (rerun at 280/200 if median
  retention < 50% or merging was the main loss) was not triggered: median
  retention was 59.8%.
- **Final table.** All 118 samples were kept, with 24,736 to 146,295 reads
  each.
- **Negative controls.** They had 0 to 44 reads after DADA2.

### Community composition

Unadjusted PERMANOVA, 118 samples, 9,999 permutations:

| Distance | R² | pseudo-F | p | PERMDISP F | PERMDISP p |
|---|---:|---:|---:|---:|---:|
| **Bray-Curtis (primary)** | 0.0498 | 6.085 | 0.0001 | 3.074 | 0.083 |
| Jaccard | 0.0312 | 3.741 | 0.0001 | 2.942 | 0.090 |
| Unweighted UniFrac | 0.0538 | 6.600 | 0.0001 | 0.241 | 0.630 |
| Weighted UniFrac | 0.1045 | 13.542 | 0.0001 | 0.005 | 0.944 |

Pre-specified sensitivity models, Bray-Curtis:

| Model | n | Group R² | pseudo-F | p | Residual Df |
|---|---:|---:|---:|---:|---:|
| Men only | 95 | 0.0227 | 2.160 | 0.0011 | 93 |
| + gender, age group, BMI group (marginal) | 118 | 0.0170 | 2.081 | 0.0022 | 110 |

With 9,999 permutations, p = 0.0001 is the smallest value the test can give.

### Alpha diversity (rarefied table)

| Metric | Median non-MSM | Median MSM | Kruskal-Wallis χ² | p |
|---|---:|---:|---:|---:|
| Shannon | 5.869 | 6.463 | 13.978 | 0.0002 |
| Observed features | 239 | 285 | 7.169 | 0.0074 |

### Differential abundance (genus level)

| | ANCOM-BC2 | DESeq2 |
|---|---:|---:|
| Eligible genera | 224 | 224 |
| q < 0.05 | 93 | 31 |
| q < 0.05 and ANCOM-BC2 sensitivity check passed | 29 | |
| q < 0.25 | 150 | 78 |

**Agreement between the two methods.**
- 24 genera had q < 0.05 in both methods: 20 in the same direction and 4
  in opposite directions.
- 16 genera significant in either method had fewer than 5 non-zero samples
  in one group.

![Robust genera](figures/fig2_da_robust.png)

*The 13 genera significant in both methods with the same sign, passing
ANCOM-BC2's pseudo-count sensitivity check and with at least 5 non-zero
samples in each group. Estimate ± 1 SE (not a 95% CI). ANCOM-BC2 reports
natural-log, DESeq2 log2 fold changes; the scales are not comparable.*

**How far I trust these results.** The robust set was defined after I had
seen the DA results; `DECISIONS_LOG.md` says so. The planned results above
are reported unchanged. What the post hoc audit found:

- **Opposite directions.** In the 4 genera with opposite directions,
  DESeq2 matched the raw difference in mean relative abundance and
  ANCOM-BC2 did not.
- **Normalisation offset.** ANCOM-BC2 estimated a larger difference in
  sampling fraction between the groups than DESeq2's size factors (−0.28
  vs −0.18 on the log scale). This shifts every ANCOM-BC2 estimate and can
  flip the sign of small effects.
- **Near-separation.** Anaerovibrio and Eshraghiella are almost absent in
  non-MSM (1 of 39 samples). DESeq2 gave log2 fold changes near 27 for
  them, which reflects near-separation, not a real effect size. They are
  not interpreted.
- **Ambiguous label.** One robust group is labelled `Incertae_Sedis`
  (family Atopobiaceae). That name is a database placeholder, not a genus.

## Limitations

- **Run and batch information.** The sequencing run of each sample is not
  public. DADA2 learned one error model for all samples, and batch could
  not be modelled. Samples were collected from 2020 to 2022.
- **Sample size and imbalance.**
  - 79 vs 39 samples.
  - Within non-MSM, only 16 men.
  - The adjusted and men-only models have less power and cannot fully
    separate gender from the grouping.
- **Taxonomic resolution.**
  - A V3-V4 fragment often cannot separate close genera.
  - Genus labels are database annotations: SILVA 144 here, Greengenes
    13_8 in the paper. Several of the paper's "Prevotella" are split into
    Segatella, Xylanibacter and others here.
  - The classifier was built with 806R, while the reads end at 785R. The
    two sites overlap and are about 1-2 bp apart.
- **Cross-sectional design.** Nothing here says anything about cause.
- **Deviations from the plan.**
  - Removing non-bacterial features was a technical decision made before
    any group result.
  - The DA audit and the robust set were added after the planned DA
    results were seen.
  - A bug in a summary table (misaligned rows after sorting) was found and
    fixed; the per-genus results were not affected.
  - All are logged in `DECISIONS_LOG.md`.
- **Negative controls.** The few reads in the controls were mostly
  Segatella and Bacteroides. These are the dominant stool genera, which
  fits cross-sample carry-over, but that was not tested. No decontamination
  was applied.

## Repository layout

```
PLAN.md            analysis plan, committed before any group result (tag plan-v1)
DECISIONS_LOG.md   each decision, dated, with whether results had been seen
scripts/           numbered scripts in run order
reports/           QC tables and test outputs (aggregate; no clinical labels per sample)
figures/           the two figures
environment.yml    conda environment
```

Raw reads, QIIME 2 artifacts and the SRA run table are not in the
repository. The scripts rebuild everything from public data.

| Result | File |
|---|---|
| Primer audit | `reports/primer_audit.tsv` |
| Read processing | `reports/read_processing_summary.tsv`, `reports/dada2_per_sample_QC_280_190.tsv` |
| PERMANOVA, PERMDISP | `reports/primary/permanova.tsv`, `reports/primary/permdisp.tsv` |
| Alpha diversity | `reports/primary/alpha_kruskal.tsv` |
| Enterotype check | `reports/enterotype_check.tsv` |
| DA, all genera with audit flags | `reports/da/genus_da_audited.tsv` |
| DA summary, robust set | `reports/da/da_summary_final.tsv`, `reports/da/da_robust_genera.tsv` |

## Reproducing the analysis

1. Create the environment: `conda env create -f environment.yml`. Then
   install DESeq2 with `BiocManager::install("DESeq2")` inside that
   environment's R.
2. Download the SRA run table for PRJNA1208265 (Run Selector → Metadata)
   to `data/meta/SraRunTable.csv`. Download the ENA file report to
   `data/meta/ena_runs.tsv`.
3. Download the SILVA 144 V3V4 341f-806r uniform classifier built for
   QIIME 2 2026.7 from arb-silva.de into `data/ref/`.
4. Run the scripts in number order from the repository root.

On a laptop (8 CPUs, 16 GB RAM), DADA2 took about 1 hour with 6 threads.

## How I worked

**Plan before results.** `PLAN.md` fixed the following before any group
result:
- the question and the grouping variable
- the models, distances and DA settings
- the prevalence filter and the multiple-testing rule

**Decision log.**
- Each choice is dated in `DECISIONS_LOG.md`: the dataset gate, trimming,
  truncation, classifier and rarefaction depth.
- Each entry says whether results had been seen.
- Mistakes are logged too, not erased.

**Use of AI.** I worked with an AI assistant (Claude, Anthropic) as a pair
worker.
- **What the assistant did:**
  - checked the public metadata and read the paper
  - drafted the scripts
  - flagged problems such as the DA direction conflicts
- **What I did:**
  - made every analysis decision
  - ran everything on my own laptop
  - checked each output before moving on

## References

- Kehrmann J, et al. Gut microbiota differences linked to weight gain and
  ART in people living with HIV are enterotype specific and minor compared
  to the large differences linked to sexual behavior. *Front Cell Infect
  Microbiol* 2025;15:1568352. doi:10.3389/fcimb.2025.1568352
- Kehrmann J, et al. Gut microbiota in human immunodeficiency virus-infected
  individuals linked to coronary heart disease. *J Infect Dis*
  2019;219:497-508. (Source of the 341F/785R amplicon protocol.)
- Bolyen E, et al. QIIME 2. *Nat Biotechnol* 2019;37:852-857.
- Callahan BJ, et al. DADA2. *Nat Methods* 2016;13:581-583.
- Lin H, Peddada SD. ANCOM-BC2. *Nat Methods* 2024;21:83-91.
- Love MI, Huber W, Anders S. DESeq2. *Genome Biol* 2014;15:550.
- Oksanen J, et al. vegan: Community Ecology Package.
- Chuvochina M, et al. SILVA in 2026. *Nucleic Acids Res* 2026;54:D334-D341.

## Author

Hamidreza (Reza) Yazdanpanah, MSc Biotechnology, Munich.
Questions and corrections are welcome through the issue tracker.
