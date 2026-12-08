# Reproduction materials: A classical score test for goodness of fit in binary logistic regression, with a version for repeated covariate patterns

Author: Ebrahim Khaled Ebrahim (ORCID 0009-0006-7839-8778). Version 1.0.0. Licence: MIT (see `LICENSE`).

This archive holds the code and the results behind every table, figure and number of the paper and its supplementary material:

- `code/fq_tests.R`: stand-alone R functions `fq_test()` (FQ, the Rao score test of a fitted logistic model against all squares and pairwise products of its covariates) and `fqr_test()` (FQ-R, the version for repeated covariate patterns). Base R only.
- `code/`: the scripts that simulated the data, ran every test, and summarized the results.
- `results/`: the summary tables the paper uses and, for every simulation run, one compressed file with one row per simulated data set (all p-values of all tests).

## Quick start

All commands are run from the archive root (the folder that holds this README).

Use the tests on your own model:

```r
source("code/fq_tests.R")
fit <- glm(y ~ x1 + x2 + x3, family = binomial, data = d)
fq_test(fit)    # FQ: statistic, df, p-value, largest standardized components
fqr_test(fit)   # FQ-R: switches to the replicated branch when at least half the observations share a covariate pattern
```

Check the headline numbers of the paper from the stored rows (a few seconds):

```
python code/analysis/check_key_numbers.py
```

Expected output: Liu design, FQ-R minus standardized projection +0.0328 (SE 0.0025); Kuss design, FQ-R minus projection +0.1151 (SE 0.0035); burn study, FQ p = 2.84e-05 (R = 51.10 on 17 df).

Rebuild the summary tables from the stored rows (about one minute per run):

```
python code/unpack_rows.py                 # writes results/<run>/rows/*.csv from the .csv.gz files
python code/analysis/p8_analyze.py         # confirmatory study -> results/p8/P8_*.csv, P8_ANALYSIS.txt
python code/analysis/p5_analyze.py paul    # Paul design      -> results/p5/P5_paul_*.csv
python code/analysis/p4_analyze.py         # Canary + plasmode -> results/p4/P4_*.csv
python code/analysis/p6_analyze.py         # mixed replication -> results/p6/P6_H_*.csv
python code/analysis/p7_analyze.py         # earlier run of the two confirmatory designs
Rscript code/real_data/components_all.R     # all FQ components of burn and NHANES -> results/real_data/components_all.csv
python code/analysis/fig_components.py     # Figure 1 -> results/figures/fig_components.pdf
python code/analysis/fig_power.py          # Figure 2 -> results/figures/fig_power.pdf
python code/analysis/fig_cells.py          # Figure 3 -> results/figures/fig_cells.pdf
```

These scripts overwrite the shipped summaries with identical values (checked before release: all 58 summary CSV files and the four post hoc text outputs were reproduced exactly). Delete `results/<run>/rows/` before re-running a simulation script, because the simulation writes its own row files there.

## Requirements

R 4.4.1 with `ebrahim.gof` 3.1.0 (CRAN), `statmod` 1.5.2, `aplore3` 0.9, `mlbench` 2.1.8, `digest` 0.6.37, `CompQuadForm` 1.4.4, `mgcv` 1.9.4, `MASS` 7.3.61, and the base packages `parallel`, `splines`, `stats`, `utils`.

Python 3.13 with `pandas` 2.2.3, `numpy` 2.2.3, `scipy` 1.15.3 and `matplotlib` 3.10.8 (the analysis scripts; other recent versions should work).

The simulations ran on a desktop computer with 12 or 20 parallel R workers (`parallel::parLapplyLB`). Run times below are wall-clock times with that number of workers; the CPU time is given so that other machines can scale it.

## Layout

```
code/
  fq_tests.R          stand-alone FQ and FQ-R
  unpack_rows.py      results/<run>/rows_<tag>.csv.gz -> results/<run>/rows/<tag>.csv
  common/             functions shared by the run scripts (score statistics, projection test, bootstrap, arms)
  designs/            data generators of the five published designs, their cell tables and seed fingerprints
  simulation/         one script per simulation run (p2 ... p8)
  analysis/           summaries, post hoc checks, Figures 1-3, check_key_numbers.py
  real_data/          the five clinical studies
  theory/             effective degrees of freedom of the projection test (analytic map)
results/
  real_data/          clinical studies: p-values, components, refit of the burn model, timing
  p1 ... p8/          one folder per simulation run (see below)
  theory/             analytic map rows and cell summaries
  figures/            fig_components.pdf, fig_power.pdf, fig_cells.pdf (Figures 1-3)
  plasmode/, s3/, p3/ fixed inputs read by the run scripts (plasmode truth, Bayes bank, atom subsample)
  dg2/, dg21/         frozen network weights read by some comparison arms (text files)
```

### Simulation runs

Run folders are numbered in the order the runs were made.

| Folder | Content | Used in the paper |
|---|---|---|
| `p1` | an earlier run of the Liu et al. (2024) design (B = 199) | input data for `p2` only |
| `p2` | Hosmer et al. (1997) design, and FQ on the `p1` Liu data sets (B = 199) | Table 4 and Table S5 (Hosmer) |
| `p4` | Canary et al. (2015) design (held-out run) and the plasmode study | Table 4, Table S5 (Canary), Section S4 |
| `p5` | Paul et al. (2013) design | Table 4, Table S5 (Paul) |
| `p6` | Kuss (2002) design with mixed replication (part H) and constant replication (part C) | Section S5 (replication threshold) |
| `p7` | earlier run of the two confirmatory designs (B = 999, different seeds) | read by the post hoc reference-rule check `hybrid_look.py` |
| `p8` | confirmatory study: Liu et al. (2024) and Kuss (2002) designs, fresh seeds, B = 999 | Tables 4, S2, S3, S4, S6, Figures 2-3, Sections 4.2, 4.4, S5, S6 |

Each run folder holds:

- `rows_<tag>.csv.gz`: every per-data-set row file of the run stacked into one file (one header, file-name order). Tags: `all`, or `liu_all` and `K_all` (`p7`, `p8`), or `paul_all` (`p5`). The `p4` file keeps a `file` column with the original row-file name, because `hybrid_look.py` joins on it.
- the summary tables `P<k>_*.csv` and `P<k>_ANALYSIS.txt` written by the analysis script: `POWER` (pooled power and power by size and family), `LEVEL` (pooled null rejection rate and worst cell), `LEVEL_BY_CELL`, `PAIRED` (paired power differences with standard errors), `MATCHED`, `WINNERS`, `RULE`.
- `main*.log`: the log of the main run (start, progress, wall time).

### Test names in the files

| Name in files | Test in the paper |
|---|---|
| `RA-FQ-n` | FQ-R (reference rule n/d >= 5, 999 refits) |
| `FQ-chi2` | FQ with the chi-square reference |
| `FQ` | FQ with the parametric bootstrap (B as in the run) |
| `FQ-999`, `RA-FQ-999` | FQ and FQ-R that always use 999 bootstrap refits |
| `RA-FQ` | FQ-R with 199 refits |
| `PROJ`, `PROJ-s` | projection test, raw and standardized covariates |
| `le Cessie` | le Cessie-van Houwelingen test |
| `HL` | Hosmer-Lemeshow test, 10 groups |
| `Stukel`, `Copas`, `Osius-Rojek`, `McCullagh` | the published tests of those names |
| `X_F` | Farrington's standardized statistic, normal reference |
| `IM_FULL`, `IM_DIAG` (`-chi2`) | information-matrix test, full and diagonal (bootstrap or chi-square) |

Other names in the tables (`G-FIX3`, `MK-h`, `MK-eq`, `MK-QP`, `GP-bank`, `HB`, `Q`, `ST`, `FQS`, `LRQ`, `MINP`, `MINP-NF`, `WMINP-65`, `BIC-MIX`, `NET`, `DG2-ENS`, `DG2.1-G`, `RA-G`, `RA-G-McC`) are procedures from the same research programme that mix FQ with kernel statistics, Bayes factors or a trained network. They are described in a separate manuscript and enter this paper only through the ranking rule (supplement Section S6). The frozen network weights they need are in `results/dg2/weights` and `results/dg21/weights`; the training code is not included.

## Map of tables, figures and numbers

| Paper item | Script | Result file(s) |
|---|---|---|
| Table 1, clinical studies | `code/real_data/real_data.R` | `results/real_data/real_data_results.csv`, `run_all.log` |
| Section 3.3 components (burn, NHANES) | `real_data.R` | `results/real_data/real_data_top_components.csv` |
| Figure 1, components of burn and NHANES | `code/real_data/components_all.R`, `code/analysis/fig_components.py` | `results/real_data/components_all.csv`, `results/figures/fig_components.pdf` |
| Table 2, burn model revision | `code/real_data/real_data_refit.R` | `results/real_data/burn1000_refit.csv`, `burn1000_refit_coefficients.csv`, `burn1000_refit_top_components.csv` |
| Section 3.4, heart disease study | `real_data.R` | `real_data_results.csv`, `real_data_chdage.csv` |
| Table 3, designs | `code/designs/*_design.R` | `code/designs/*_cells.csv`, `*_fingerprints.csv` |
| Section 2.5, effective df of the projection test (about 5, 8, 15 to 18) | `code/theory/t1_liu_hosmer.R`, `code/theory/projection_df.py` | `results/theory/MAP_CELLS.csv`, `results/theory/map_rows/` |
| Section 4.2, confirmatory study (0.787 vs 0.754, +0.033 (0.0025), n = 50 +0.051; Kuss 0.303 vs 0.188, +0.115 (0.0035), M = 100 +0.028; levels) | `simulation/p8_liu_run.R`, `p8_kuss_run.R`, `analysis/p8_analyze.py`; check with `check_key_numbers.py` and `verify.py` | `results/p8/P8_L_POWER.csv`, `P8_L_LEVEL.csv`, `P8_L_PAIRED.csv`, `P8_K_*` (same names), `P8_ANALYSIS.txt`, `posthoc/verify_out.txt` |
| Figure 2 | `code/analysis/fig_power.py` | `results/figures/fig_power.pdf` (from `P8_L_POWER.csv`, `P8_K_POWER.csv`) |
| Figure 3, Section 4.2 cell-by-cell counts (29 and 18 of 48; 16 of 24; largest shortfall 0.028) | `code/analysis/fig_cells.py` (prints the counts) | `results/figures/fig_cells.pdf` (from `results/p8/rows_liu_all.csv.gz`, `rows_K_all.csv.gz`) |
| Section 4.2, FQ alone 0.187, Farrington alone 0.273, gain 0.031 | `analysis/robust_k.R`, `analysis/robust_summary.py` | `results/p8/posthoc/robust_k.csv`, `robust_out.txt` |
| Section 4.2, always 999 refits (differences 0.0007, -0.0003) | `p8_analyze.py`, `verify.py` | `P8_ANALYSIS.txt` (`RA-FQ-999` rows), `posthoc/verify_out.txt` |
| Table 4, Liu and Kuss columns | `p8_analyze.py` | `P8_L_POWER.csv`, `P8_L_LEVEL.csv`, `P8_K_POWER.csv`, `P8_K_LEVEL.csv` |
| Table 4, Hosmer column | `simulation/p2_run.R`, `analysis/p2_analyze.py` (see "What is not included") | `results/p2/P2_hosmer_POWER.csv`, `P2_hosmer_LEVEL.csv` |
| Table 4, Paul column | `simulation/p5_run.R paul`, `analysis/p5_analyze.py paul` | `results/p5/P5_paul_POWER.csv`, `P5_paul_LEVEL.csv` |
| Table 4, Canary column | `simulation/p4_run.R`, `analysis/p4_analyze.py`; FQ chi-square row: `analysis/p4_fqchi2.R`, `analysis/hybrid_look.py` | `results/p4/P4_canary_POWER.csv`, `P4_canary_LEVEL.csv`; FQ (chi-square) 0.371, .049 (.074) in `results/p7/posthoc/hybrid_look.txt` (from `results/p4/chi2_p4.csv`) |
| Section 4.3, IM test 0.706 on Liu | `p8_analyze.py` | `P8_L_POWER.csv` (`IM_FULL-chi2`) |
| Section 4.4, 2.0 to 18.8 s per data set | `p8_*_run.R` (column `t_total`) | `P8_ANALYSIS.txt`, rows files |
| Section 4.4, NHANES projection about 2 h, FQ 0.4 s | `real_data.R`, `code/real_data/time_fq_nhanes.R` | `results/real_data/run_all.log`, `fq_timing.csv` |
| Table S1, all tests on the clinical studies | `real_data.R` | `real_data_results.csv` |
| Section S1, components and burn refit coefficients | `real_data.R`, `real_data_refit.R` | `real_data_top_components.csv`, `burn1000_refit_top_components.csv`, `burn1000_refit_coefficients.csv` |
| Section S2, independent recomputation of stored statistics | `analysis/p8_stats_check.R` | `results/p8/stats_check_liu.log`, `stats_check_K.log` |
| Section S2, seeds new and unused before | (seed check against all earlier streams) | `results/p8/SEED_CHECK.txt` |
| Table S2, Liu design | `p8_analyze.py` | `P8_L_POWER.csv`, `P8_L_LEVEL.csv`, `P8_L_PAIRED.csv` |
| Table S3, FQ-R null rates by cell | `p8_analyze.py` | `P8_L_LEVEL_BY_CELL.csv`, `P8_K_LEVEL_BY_CELL.csv` |
| Table S4, Kuss design | `p8_analyze.py` | `P8_K_POWER.csv`, `P8_K_LEVEL.csv`, `P8_K_PAIRED.csv` |
| Table S5, Hosmer, Paul, Canary | `p2_analyze.py`, `p5_analyze.py paul`, `p4_analyze.py`, `hybrid_look.py`; Paul size adjustment `analysis/p5_posthoc_paul.py` | `P2_hosmer_*.csv`, `P5_paul_*.csv`, `P5_paul_POSTHOC.txt`, `P4_canary_*.csv`, `hybrid_look.txt` |
| Section S4, plasmode study | `designs/plasmode_build.R`, `designs/plasmode_design.R`, `p4_run.R`, `p4_analyze.py`, `hybrid_look.py` | `results/p4/P4_plasmode_*.csv`, `P4_EXCLUDED_BY_CELL.csv`, `hybrid_look.txt` |
| Table S6, other combinations in the replicated branch | `robust_k.R`, `robust_summary.py` | `robust_k.csv`, `robust_out.txt` |
| Section S5, reference threshold k | `robust_summary.py` | `robust_out.txt` |
| Section S5, mixed replication (0.240 vs 0.167, level 0.052) | `simulation/p6_run.R main H`, `analysis/p6_analyze.py` | `results/p6/P6_H_POWER.csv`, `P6_H_LEVEL.csv`, `P6_H_PAIRED.csv` |
| Section S5, 199 instead of 999 refits (-0.009 (0.0017)) | `p8_analyze.py` | `P8_ANALYSIS.txt` (`RA-FQ` row of the Kuss paired table), `P8_K_PAIRED.csv` |
| Section S6, other procedures (0.784 Liu, 0.291 Kuss) | `p8_analyze.py` | `P8_L_POWER.csv`, `P8_K_POWER.csv`, `P8_ANALYSIS.txt` |

## How to reproduce each run

Each simulation script writes its rows to `results/<run>/rows/` and resumes from the rows on disk if it is stopped. Replicate statistics are written to `results/<run>/stats/` (float64, one RDS per row file); these folders are large (over 1 GB) and are not shipped. Most run scripts have a `time` mode that scores a few data sets and prints the projected run time, and some have `smoke` or `fp` modes that check the generators against stored fingerprints.

| Run | Command (from the archive root) | Wall time (workers) | CPU time |
|---|---|---|---|
| Clinical studies | `Rscript code/real_data/real_data.R`, then `real_data_refit.R`, `time_fq_nhanes.R` | about 2 h, almost all for the projection-test bootstrap on NHANES (one core) | 2.1 h |
| p2 | `Rscript code/simulation/p2_run.R main 20` | 3.5 h (20) | 36 h |
| p4 | `Rscript code/simulation/p4_run.R main 20` | about 13 h (20) | 262 h |
| p5 | `Rscript code/simulation/p5_run.R main paul 12` | 7.4 h (12) | 91 h |
| p6 | `Rscript code/simulation/p6_run.R main H 12` and `... main C 12` | 2.5 h + 5.2 h (12) | 92 h |
| p7 | `Rscript code/simulation/p7_liu_run.R main 12`, `p7_kuss_run.R main 12` | 3.2 h + 4.4 h (12) | 38 h + 53 h |
| p8 | `Rscript code/simulation/p8_liu_run.R main 12`, `p8_kuss_run.R main 12` | 2.6 h + 4.5 h (12) | 31 h + 54 h |
| p8 checks | `Rscript code/simulation/p8_stats_check.R main liu` (and `K`); `Rscript code/analysis/robust_k.R` | minutes (need the stats folder) | |
| Canary FQ chi-square | `Rscript code/analysis/p4_fqchi2.R`, then `python code/analysis/hybrid_look.py` | minutes (need `results/p4/stats`) | |
| Analytic map | `Rscript code/theory/t1_liu_hosmer.R liu 1,2,3,4 50,100,500 100` and `... hosmer U,B 50,100,500 100`; `python code/theory/projection_df.py` | about 2.5 h and 3 h | |

The p8 analysis is `python code/analysis/p8_analyze.py`; the other analysis commands are listed under Quick start. `p5_posthoc_paul.py`, `robust_summary.py` and `verify.py` run in seconds on the unpacked rows.

## Seeds

Every data set has its own seed, a fixed function of the cell and the replicate number; the generator is reset before every `set.seed()`, so a data set depends only on (cell, size, replicate). Bootstrap refits use a separate stream whose seed is the data seed plus a fixed offset. The seed functions are in the design files and run scripts; the main ones are:

- Confirmatory study, Liu design (`p8_liu_run.R`): data seeds 23,602,001 to 25,226,200 (`liu_seed` with base 23,101,000, Mersenne-Twister); refits from data seed + 2,050,000,000.
- Confirmatory study, Kuss design (`p8_kuss_run.R`): data seeds 20,500,001 to 20,806,500 (L'Ecuyer-CMRG); refits from data seed + 2,080,000,000. `results/p8/SEED_CHECK.txt` shows that no seed of the confirmatory study was used by any earlier run.
- Clinical studies (`real_data.R`): `RNGkind("L'Ecuyer-CMRG")`, seed 20261207 + k, k = 1, ..., 5 for low birth weight, heart disease, GLOW, burn, NHANES.
- Hosmer design (`p2_run.R`, `hosmer97_design.R`): data seeds from `hosmer97_fingerprints.csv` and the cell table; refits from data seed + 1,650,000,000.
- Paul, Kuss mixed, Canary and plasmode designs: seed functions `paul_seed`, `p6_seed`, the Canary and plasmode seed rules in `p4_run.R` (Canary refits data seed + 1,750,000,000; plasmode data 60,000,000 + 10,000,000 s + 1,000,000 n-index + 100,000 family + replicate, departure + 1,000,000,000, refits + 1,250,000,000). Refits in `p5`, `p6`, `p7` Kuss: data seed + 2,080,000,000.
- Analytic map (`t1_liu_hosmer.R`): design seed 340,000,000 + 1,000,000 group + 100,000 n-index + draw; Monte Carlo normals design seed + 50,000.

Generator fingerprints (number of events and a covariate sum for fixed seeds) are stored in `code/designs/*_fingerprints.csv` and checked by the `fp`/`fpval`/`smoke` modes.

## What is not included

- Replicate statistics (`results/<run>/stats/`, over 1 GB). `p8_stats_check.R`, `robust_k.R` and `p4_fqchi2.R` read them and need a rerun of the simulation first; their outputs (`stats_check_*.log`, `robust_k.csv`, `chi2_p4.csv`) are shipped.
- The generator of run `p1`. Its rows are shipped because `p2_run.R` reuses its Liu data sets.
- `p2_analyze.py` first merges the Liu rows with rows of an earlier study that are not shipped, so it stops before its Hosmer part. The shipped `P2_*.csv` files and `P2_ANALYSIS.txt` are the outputs of the full analysis, and the Hosmer rows in `results/p2/rows_all.csv.gz` (column `bench` = `hosmer`) hold every p-value, so pooled power and level can be recomputed from them directly (reject when p <= 0.05; column `kind` is 1 for power and 0 for null data sets; FQ is `p_fq`, the standardized projection test `p_projs`).
- `t1_analyze.R` writes `MAP_CELLS.csv` from the shipped map rows and then needs rows of earlier studies that are not shipped.
- The smoke mode of `p8_liu_run.R` compares with rows of an earlier run that are not shipped (the main mode does not need them). The smoke mode of `p8_kuss_run.R` uses the shipped `p6` rows after `unpack_rows.py`.
- The script that checked the confirmatory seeds against all earlier streams (it reads many earlier rows); its output `SEED_CHECK.txt` is shipped.
- Rebuilding the plasmode truth (`plasmode_build.R`) needs the PMLB data files in `data/census/pmlb/<name>.tsv.gz`; the built truth is shipped in `results/plasmode/truth.rds`.
- Training code of the network arms; their frozen weights are shipped.
- Some code comments refer to design notes and earlier scripts that are not part of this archive. The `p4` main run was stopped once and resumed from the rows on disk; `main.log` covers the resumed part. `results/p5/main_paul.log` ends with a syntax error from a command typed after the run had finished; it does not affect the rows.

## Changes made for this archive

The code is as run, except for the following edits, which change file locations only:

- Absolute folder names were replaced: R scripts set `HERE <- normalizePath(".")` and are run from the archive root; Python scripts find the archive root from their own location. The former link to an earlier project folder (`PAP`) now points to the archive root.
- Scripts were grouped into `code/common`, `code/designs`, `code/simulation`, `code/analysis`, `code/real_data` and `code/theory`, and every `source()` call and file path was changed to the new location. `tier3_common.R` and `lecessie_algebraic.R` came from an earlier project and are now in `code/common`.
- The replicate-statistics folders, formerly on a second drive, are now `results/<run>/stats/`.
- `census0.R` reads the PMLB files from `data/census/pmlb/` under the archive root; `plasmode_build.R` sources it from `code/common`.
- The real-data scripts write to `results/real_data/`; the three figure scripts write to `results/figures/`.
- `p4_fqchi2.R` reads `results/p4/stats/` and writes `results/p4/chi2_p4.csv`; `hybrid_look.py` reads that file there and takes the `file` column from the stored rows when it is present.
- `robust_summary.py`, `verify.py`, `robust_k.R`, `p8_stats_check.R` read `results/p8/rows` and `results/p8/stats`.
- `p2_analyze.py` points the rows of the earlier study it compares with to `external/` (not shipped).
- A few comments were reworded to drop local folder names and internal remarks; no code line changed meaning.
- New files: `code/unpack_rows.py`, `code/analysis/check_key_numbers.py`, `code/theory/projection_df.py`. The per-data-set row files of each run were stacked into the `rows_*.csv.gz` files.

## Citation and licence

Cite this archive with the metadata in `CITATION.cff`. The code is released under the MIT licence (`LICENSE`). The clinical data sets in `results/real_data/*.rds` are taken from the R package `aplore3` (GPL-3), and the covariates in `results/plasmode/truth.rds` from `aplore3`, `mlbench` (GPL-2) and the Penn Machine Learning Benchmarks (PMLB); these data keep the licences of their sources.
