# Pre-onset physical activity and years lived without moderate-to-severe pain after arthritis

Analysis code for a multi-cohort, continuous-time four-state Markov study in HRS, SHARE, ELSA, KLoSA and MHAS. The exposure is physical activity measured before first-reported arthritis; states are no pain, mild pain, moderate-to-severe pain and death. The manuscript reports expected years without moderate-to-severe pain after arthritis onset and the difference between active and inactive people at age 60.

## Contents

- `R/` — data harmonisation, multistate model fitting, sensitivity analyses, validation and figure production.
- `python/` — extraction of cohort-specific activity/death variables and longitudinal weights.

## Data and privacy

**No patient-level data, derived analysis outputs, or manuscript files are included.** The five cohorts are de-identified public-use resources, but access still requires registration and compliance with each data-use agreement. Users must obtain the source files themselves and reproduce the analysis locally. Do not commit source data or derived person-level files to this repository.

## Required inputs

Set environment variables before running the scripts:

| Variable | Meaning |
|---|---|
| `ARTHRITIS_PAINKEEP_ROOT` | Working directory that will contain `out/`, `data/` etc. Defaults to the current directory. |
| `ARTHRITIS_PAINKEEP_CODE` | Directory containing the R scripts. Defaults to `<root>/R`. |
| `ARTHRITIS_PAINKEEP_OUT` | Output directory. Defaults to `<root>/out`. |
| `AGING_DB_R` | Directory containing harmonised `<cohort>.RData` files. |
| `ELSA_EOL_DIR` | Directory containing ELSA end-of-life Stata files. |
| `KLOSA_RAW_FILE` | KLoSA activity Stata file (`H_KLoSA_e2.dta`). |
| `SHARE_RAW_FILE` | SHARE activity Stata file (`H_SHARE_f2.dta`). |
| `SHARE_LONGW_DIR` | SHARE longitudinal-weight Stata files. |

## Software

Developed with R 4.6.2 and Python 3.13. R packages used directly include `mice`, `msm` (cross-check only), `ggplot2`, `patchwork`, `ggrepel`, `dplyr`, `tidyr`, `forcats` and `scales`. Python extraction scripts use `pandas` and `pyreadstat`.

## Suggested order

1. `python/extract_elsa_eol.py`, `python/extract_klosa_activity.py`, `python/extract_share_activity.py` — cohort-specific death and activity inputs.
2. `R/build_week1.R`, `R/rebuild_elsa_eol.R`, `R/build_share_w7.R` — incident-case and interval-level transition tables.
3. `python/add_expo_w7.py`, `python/prep_share_longw.py` — wave-7 exposure and longitudinal-weight preparation.
4. `R/fit_week3_main.R` — four-state Markov model, expected lengths of stay and random-effects meta-analysis.
5. `R/fit_week3_sensitivity.R`, `R/fit_weighted_all.R`, `R/fit_weighted_hrs.R`, `R/run_s1_severe.R`, `R/run_s3_s10.R`, `R/run_s7_mice.R` — sensitivity analyses.
6. `R/integrate_elsa_s13.R`, `R/integrate_klosa_fix.R`, `R/integrate_klosa_proportional.R` — integration of post hoc and KLoSA model variants.
7. `R/audit_*.R`, `R/crosscheck_*.R`, `R/validate_mexp.R`, `R/verify_msm_persist.R` — numerical and specification checks.
8. `R/prepare_figure_data.R`, `R/plot_fig1.R`, `R/plot_fig2.R`, `R/plot_fig3.R` — figure data and publication figures.

## Deliberately excluded

Patient-level source data and derived person-level tables; model fits and numeric outputs; manuscript, cover-letter, title-page and supplementary-table builders; interactive diagnostics, probes and one-off tests. This repository is analysis code only.

## Citation

Version 1.0.0 is archived in Zenodo: [https://doi.org/10.5281/zenodo.24915057](https://doi.org/10.5281/zenodo.24915057). Please cite this version-specific DOI when using the analysis code.

## License

MIT. See `LICENSE`.
