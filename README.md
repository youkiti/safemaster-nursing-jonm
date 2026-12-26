# Analysis code: severity of nurse-involved incident reports in Japan's national adverse event database

This repository contains the R and Python code used to analyse accident reports that
involved a nurse in Japan's national adverse event reporting database. The analysis
compares how care activities rank by the number of reports and by the percentage of their
reports that record severe harm, and estimates adjusted associations of the incident
category with severe harm. The code covers the construction of the analysis cohort, the
regression models, the sensitivity analyses and the additional analyses (A to H) requested
during peer review. Scripts J and K draw Figure 2 and build a Word file of the tables from these results.

**The data are not included.** Neither the report-level data nor the full data dictionary
is part of this repository. Only code and a definition table of the variables that the code
reads (`docs/variable_definitions.csv` / `.md`) are published here.

## Data source

The data come from the adverse event reporting component of the Project to Collect Medical
Near-miss/Adverse Event Information, the national reporting database managed by the Japan
Council for Quality Health Care (JCQHC), <https://www.med-safe.jp/>. The database aggregates
online reports from healthcare facilities across Japan whose participation is either legally
mandated or voluntary. The dataset used for this study contained all accident reports
registered from 2013 to 2024 (n = 54,310), supplied as one Excel workbook with one row per
report and 309 columns (data version "r19"). Near-miss reports are collected in a separate
stream of the project and were not included. The data were used under the terms of use of
the project.

Column names, code values and category labels in the data are in Japanese. The scripts refer
to them exactly as they appear in the data, so these Japanese strings are part of the code.
`docs/variable_definitions.md` gives an English name and English labels for every column the
scripts read.

## Repository layout

```
.safemaster-root                 marker file; the scripts locate the repository root by it
data/                            input data (empty; never committed)
projects/nursing_incidents/
  analysis/                      analysis scripts (below)
  output/                        all outputs are written here (empty; never committed)
shared/
  safe_cols.R                    column access that warns or stops when a column is missing
  clean_unknown_codes.R          sets the dictionary's "unknown" codes to NA in the text cache
  unknown_code_map.csv           the codes that clean_unknown_codes.R sets to NA, with counts
tools/
  build_r19_text_rds.R           builds the all-text cache data/safemaster_r19_text.rds
  make_bunruihyo.R               extracts the code lists of three classification variables
  make_variable_definitions.R    builds docs/variable_definitions.{csv,md}
  variable_labels_en.csv         English names and labels used by the previous script
docs/
  variable_definitions.csv       one row per column and code
  variable_definitions.md        the same, as tables
```

Analysis scripts (`projects/nursing_incidents/analysis/`):

| Script | Purpose |
|---|---|
| `derive_cohort.R` | Single source of the cohort, outcome and covariate definitions; sourced by every other script |
| `fit_models.R` | Main regression models; writes `<prefix>_models.rds` and `<prefix>_model_diagnostics.md` |
| `fit_sensitivity.R` | Sensitivity analyses, including multiple imputation; writes `<prefix>_sensitivity.{rds,md}` |
| `naiyo_top6.R` | Event-content breakdown of the six types selected for description |
| `90_checkpoints.R` | Checks cohort counts and derived variables against known values (production data only) |
| `jonm_r1_run_all.R` | Runs the additional analyses A to H (`jonm_r1_A_*.R` ... `jonm_r1_H_*.R`, helpers in `jonm_r1_common.R`), then J and K |
| `jonm_r1_G_raw_extract.py` | Streams the raw missing-value codes of 22 columns from the workbook for analysis G |
| `jonm_r1_J_figure2.R` | Draws Figure 2 in PNG and SVG formats |
| `jonm_r1_K_submission_tables.R` | Builds the Word tables using outputs from B and J |
| `91_naiyo_top6_tests.R`, `jonm_r1_tests.R`, `jonm_r1_G_raw_extract_test.py` | Self-tests. Some J and K checks run only when the production cache is available |

`<prefix>` is `prod` for the production data and `synth` for a synthetic test file.

The display name of type code 66 is "Limb surgery".

## Inputs and environment variables

| Input | Where the scripts look for it |
|---|---|
| Production data, all-text cache | `data/safemaster_r19_text.rds` (built by the two steps below) |
| Classification-table code lists | `projects/nursing_incidents/output/bunruihyo_種類_発生場面_事例の内容.csv` (built by `tools/make_bunruihyo.R`) |
| Synthetic test data (optional) | `SAFEMASTER_SYNTH_CSV`, default `data/架空データ100行_r19.csv` |
| The r19 workbook | `SAFEMASTER_XLSX`, read by the two `tools/` scripts that use it |
| The r19 data dictionary | `SAFEMASTER_DICT`, read by `shared/clean_unknown_codes.R` and `tools/make_variable_definitions.R` |

The workbook has the main sheet `全データまとめ` (one row per report) and the
classification sheet `分類表` (code lists).

## How to run

Run every command from the repository root.

```sh
export SAFEMASTER_XLSX=/path/to/r19_workbook.xlsx
export SAFEMASTER_DICT=/path/to/r19_data_dictionary.xlsx

# 1. Inputs
Rscript tools/build_r19_text_rds.R        # data/safemaster_r19_text.rds, every column as text
Rscript shared/clean_unknown_codes.R      # sets the dictionary's "unknown" codes to NA
Rscript tools/make_bunruihyo.R            # output/bunruihyo_種類_発生場面_事例の内容.csv

# 2. Self-tests (some J and K checks require the production cache)
Rscript projects/nursing_incidents/analysis/91_naiyo_top6_tests.R
Rscript projects/nursing_incidents/analysis/jonm_r1_tests.R
python3 -I projects/nursing_incidents/analysis/jonm_r1_G_raw_extract_test.py

# 3. Main analysis
Rscript projects/nursing_incidents/analysis/fit_models.R
Rscript projects/nursing_incidents/analysis/fit_sensitivity.R   # multiple imputation takes about 15 minutes
Rscript projects/nursing_incidents/analysis/naiyo_top6.R --prod
Rscript projects/nursing_incidents/analysis/90_checkpoints.R

# 4. Additional analyses A to H, Figure 2 and Word tables
python3 -I projects/nursing_incidents/analysis/jonm_r1_G_raw_extract.py \
  --xlsx "$SAFEMASTER_XLSX" --sheet 全データまとめ \
  --out projects/nursing_incidents/output/prod_jonm_r1_G_raw_codes.csv
Rscript projects/nursing_incidents/analysis/jonm_r1_run_all.R --prod
```

`fit_models.R` and `fit_sensitivity.R` cache their results with a fingerprint of the
derivation scripts, the sample and the package versions; when a script that reads a cache
finds a different fingerprint it stops and asks for the producing script to be run again.
Analysis G reads the multiple-imputation cache and analysis H the sensitivity-analysis
cache of `fit_sensitivity.R`, so run step 3 before step 4.

`tools/make_variable_definitions.R` (with `SAFEMASTER_DICT` set) regenerates the variable
definition table after the scripts change.

### Checking the pipeline without the production data

Every analysis script also runs on a synthetic file with the same 309 columns and made-up
values: `fit_models.R --synth`, `fit_sensitivity.R --synth`, `naiyo_top6.R` without
`--prod`, and `jonm_r1_run_all.R` without `--prod`. Outputs then carry the prefix `synth`.
Estimates from such a file are meaningless; it only checks that the code runs. No synthetic
file is distributed with this repository. Point `SAFEMASTER_SYNTH_CSV` to one if you have it.

## Software

The outputs were reproduced with the following versions (Linux, aarch64):

| Software | Version |
|---|---|
| R | 4.6.2 |
| dplyr | 1.2.1 |
| ggplot2 | 4.0.3 |
| gtsummary | 2.6.1 |
| gt | 1.4.0 |
| mice | 3.19.0 |
| readxl | 1.6.0 |
| smd | 0.8.0 |
| ragg | 1.5.2 |
| svglite | 2.2.2 |
| officer | 0.7.9 |
| flextable | 0.10.5 |
| systemfonts | 1.3.2 |
| Python (standard library only) | 3.12.3 |

`fit_models.R` and `fit_sensitivity.R` also record the R version and the versions of the
packages that enter their cache fingerprints in `*_model_diagnostics.md` and
`*_sensitivity.md`.

## Licence

MIT (see `LICENSE`).
