# Decisions log

Each entry: date, decision, reason, and whether any group-level result had
been seen (no group-level result exists before tag `plan-v1`).

## 2026-11-30 — Gate 0 and dataset choice (results seen: no)

- BioSample records for PRJNA1208265 hold no grouping variable. Two other
  BioProjects from the same group (PRJNA747262, PRJNA894468) were checked
  and also hold none.
- The SRA Run Selector table (`SraRunTable.csv`) holds author-deposited run
  attributes, including `sexual_orientation`, `treatment`, `dominating_genus`
  and weight change. Aggregate counts match the paper's Table 1 (118
  samples; 79 MSM / 39 non-MSM; DTG 36, BIC 31, TAF 40, other 11; 95 male /
  23 female). Gate 0 passed.
- Two counts differ slightly from the paper; noted only, not interpreted:
  - `dominating_genus`: Prevotella 67 / Bacteroides 51. The paper gives 67
    in the abstract and 68 in the Results.
  - Weight gain > 5%: 25 / 92 / 1 missing from
    `per_cent_weight_gain_1y_after_ART`, against 24 / 93 / 1 in the paper.

## 2026-11-30 — Primary comparison (results seen: no)

- Options:
  - A: MSM vs non-MSM
  - B: dominating genus
  - C: weight gain > 5%
- Chosen: A.
- Reason: this is the largest effect reported in the paper, and the group
  sizes are workable (79 / 39). B is defined from the data itself. C has
  low power (about 24 vs 93, and the paper's finding is within an
  enterotype subgroup).

## 2026-12-02 — Plan review (results seen: no)

- Confirmed the target paper: Kehrmann et al. 2025, PRJNA1208265, 118
  participants. Kehrmann et al. 2019 (*J Infect Dis*; PRJNA433066, 60
  participants, CHD+ vs CHD-) is a separate, earlier study. It is used here
  only as the methods source the 2025 paper cites for amplicon PCR
  (341F / 785R).
- Accepted the following as written in `PLAN.md`:
  - unadjusted primary model, plus two sensitivity models (men only;
    adjusted)
  - DA threshold q < 0.05, with the count at q < 0.25 also reported
  - classifier decided before taxonomy

## 2026-11-30/12-01 — Download (results seen: no)

- First attempt fetched 126 of 248 files; 5 of them failed MD5 (interrupted
  transfers).
- Script revised (`scripts/01_download.sh`):
  - retry rounds
  - failed files deleted and refetched
  - 2 parallel transfers
- Final: 248 / 248 files match ENA MD5.

## 2026-12-03 — Trimming and truncation (results seen: no)

- Primer removal: cutadapt 5' 341F/785R, error rate 0.1, untrimmed pairs discarded (stool: 93.6% of reads kept, median 95.6%; lowest D014 62.5%, kept). Read-through <0.5%, no 3' trimming.
- Note: `--o-stats` is required in q2-cutadapt 2026.7; script fixed.
- Truncation chosen from pooled post-trim quality: F 280 / R 190 (sum 470 vs ~427 bp amplicon + 12 bp overlap). maxEE 2/2.
- Fallback rule set before DADA2: if median retention <50% or merging is the main loss, rerun once with 280/200.

## 2026-12-03 — DADA2 280/190 result (results seen: pooled QC only, no group results)

- 118/118 stool samples kept (min 24,736, median 49,951 final reads). Pooled retention 59.3%; main loss at filtering (31%), merging 96.2%. Fallback (280/200) not triggered.
- <50% retained, kept per plan (review only): D002, D003, D039, D089, D097, D105.
- Controls 0-44 final reads.

## 2026-12-03 — Taxonomy and diversity settings (results seen: no group results)

- Classifier: SILVA 144 NR99 uniform, V3V4-341f-806r, trained with QIIME 2 2026.7 / sklearn 1.7.1 (matches env). Our reverse primer is 785R; 806R site is shifted by about 1-2 bp. Confidence 0.7.
- Features removed before analysis: unassigned, mitochondria, chloroplast, eukaryota.
- Rarefaction depth: smallest stool sample (24,736 from DADA2; script stops if lower after taxonomy filter), seed 20261203. Diversity only; DA uses unrarefied counts.

## 2026-12-03 — Software (results seen: no DA results)

- DESeq2 1.50.2 installed with BiocManager into the conda env R 4.5.2 (update=FALSE; ANCOMBC 2.12.0 and vegan 2.7.3 unchanged).
- DA keeps genus-level groups unresolved below family (as the paper kept f__;g__ groups).

## 2026-12-03 — DA audit (results seen: YES, post hoc)

- Planned DA ran as specified. 24 genera significant in both methods, 7 with opposite sign; Anaerovibrio shows near-separation (1/39 vs 21/79 nonzero; DESeq2 log2FC 27.5, ANCOM-BC2 negative). Added a post hoc audit (raw direction, low-support flag <5 nonzero per group, normalisation offsets). Planned results are not replaced.

## 2026-12-03 — DA reporting (results seen: YES, post hoc)

- Bug fixed in script 14: summary rows "same direction" and "passed_ss" were misaligned after sorting (per-genus table was correct). Corrected: both q<0.05 = 24, same direction 20, opposite 4.
- Reporting choice A: planned results reported unchanged, plus a robust set for interpretation (q<0.05 in both, same sign, ANCOM-BC2 passed_ss, >=5 nonzero per group).

## 2026-12-03 — Reporting (results seen: yes)

- Figures: PCoA (Bray-Curtis, weighted UniFrac) and robust-genera estimates. README written; every number taken from reports/.
