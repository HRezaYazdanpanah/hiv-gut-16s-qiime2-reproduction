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
