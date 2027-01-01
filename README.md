# LAD-TOP Score

Left Anterior Descending Technical Outcome Prediction score.

Prediction model for technical failure of percutaneous coronary intervention (PCI) for a chronic total occlusion (CTO) of the left anterior descending artery (LAD).

**Online calculator:** https://ihtanboga.github.io/LAD_CTO

## Model

- Penalised (ridge) logistic regression with 15 parameters, fitted with `rms::lrm` and `pentrace`.
- Development data: 1,451 LAD CTO-PCI procedures from six centres (2018 to 2026), 134 technical failures.
- Predictors, all known before the procedure:
  - age
  - vessel diameter (restricted cubic spline, knots 2.5, 3.0 and 3.5 mm)
  - CTO length (restricted cubic spline, knots 12, 25 and 40 mm)
  - ostial location
  - severe calcification
  - proximal stump (tapered, blunt, none)
  - in-lesion bend of 45 degrees or more
  - poor distal opacification
  - moderate or severe proximal tortuosity
  - previous CABG
  - collateral connection grade CC2 (vs CC0 or CC1)
  - interventional collaterals, unfavourable (CC score below 2) or favourable (CC score 2 or more; large channel 1 point, no marked tortuosity 2 points)
- Missing predictor values: multiple imputation with `mice` (20 data sets), coefficients pooled across imputations.
- Sensitivity analysis: the same model without the interventional collateral item (14 parameters).
- Validation: bootstrap of the whole pipeline, internal–external validation across centre clusters, and temporal validation (procedures after 2022).

The calculator is for research and education. It has not been validated outside the six development centres.

## Repository

| Path | Content |
|---|---|
| `R/00_clean.R` | Reads the source data and derives the variables |
| `R/00_lib.R` | Shared settings and functions (paths, knots, predictor sets, imputation, model fitting, performance measures) |
| `R/01_data.R` to `R/07_report.R` | Analysis set, sample size, final model, validation, bootstrap, sensitivity analyses, tables and figures |
| `R/08_anova.R` | Relative importance of the predictors |
| `R/run_all.sh` | Runs `00_clean.R` to `08_anova.R` in order |
| `docs/` | Online calculator (`model.js` holds the model equation) |

## Running the analysis

Patient-level data are not included in this repository.

1. The scripts use absolute paths. Change `ROOT` and `OUT` in `R/00_lib.R`, `ROOT` in `R/00_clean.R`, and the `source()` line at the top of each script to your own folders.
2. Run `sh R/run_all.sh`.

R packages: `readxl`, `dplyr`, `tidyr`, `readr`, `mice`, `rms`, `Hmisc`, `pmsampsize`, `ggplot2`, `patchwork`.
