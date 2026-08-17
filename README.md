# Wheat blast empirical model evaluation

This repository contains the code and supporting files for a reproducible evaluation of empirical wheat blast risk models. The study examines temporal and geographic transportability using nested leave-one-year-out (LOYO) and leave-one-location-out (LOLO) validation, deployment-aligned bootstrap uncertainty, robustness analyses, and a positive-case stress test using three published epidemic cases from Bolivia.

> **Current status:** private co-author review. The repository should not be made public until the authors have confirmed the redistribution terms for the raw input data and agreed on a license and release strategy.

## Quick start

Run the following commands from the repository root:

```bash
Rscript 00_install_packages.R
Rscript 00_run_all.R
```

The workflow was developed with R 4.4.x. Core packages are `randomForest`, `ggplot2`, `svglite`, and `png`; optional figure packages are installed by `00_install_packages.R` when absent.

The Bolivia step first attempts to retrieve weather data from NASA POWER. If that service is unavailable, the script uses the preserved cached responses and records this in the download manifest.

## Analytical workflow

| Script | Purpose |
|---|---|
| `01_nested_validation.R` | Frozen 14-day predictors; nested LOYO/LOLO comparisons; fold-contained tuning and preprocessing; deployment-aligned bootstrap; primary and expanded-feature analyses. |
| `02_independent_audit.R` | Independent recalculation of primary metrics and structural checks. |
| `03_extension_analysis.R` | Continuous-incidence models, applicability-domain diagnostics, cost-loss scenarios, stability, and macro-location summaries. |
| `04_extension_independent_audit.R` | Independent checks of extension outputs. |
| `05_robustness_analyses.R` | Heading-date error, epidemic-threshold, and location-influence analyses. |
| `06_patos_seasonality_diagnostic.R` | Sampling and seasonality diagnostics for Patos de Minas versus the other locations. |
| `07_export_locked_model.R` | Export of the locked logistic model and preprocessing parameters. |
| `08_bolivia_stress_test.R` | Positive-case stress test for three published Bolivian epidemic cases. |
| `09_audit_bolivia_stress_test.R` | Independent audit of the Bolivia calculations and ranges. |
| `10_build_main_figures.R` | Regeneration of the main analytical figures. |
| `11_build_bolivia_site_table.R` | Construction of the Bolivia site source-data table. |
| `12_emerson_revision_independent_audit.R` | Cross-workflow checks of predictors, resampling units, interpretation, and reproducibility. |

## Repository structure

```text
.
├── 00_install_packages.R
├── 00_run_all.R
├── code/                 # analysis and audit scripts
├── data/
│   ├── raw/              # analysis input tables; private-review status
│   └── derived/          # source data for figures and tables
├── results/              # saved model outputs and audit results
├── figures/              # lightweight PNG, PDF, and SVG outputs
└── documentation/        # validation reports and R session information
```

## Interpretation boundaries

- LOYO evaluates transport to an unseen year; LOLO evaluates transport to an unseen location. Random row-wise splitting is not appropriate because records from the same location and epidemic context are dependent.
- Recalibration parameters and decision thresholds are estimated exclusively from inner out-of-fold predictions within each outer training set. Pooled outer-fold calibration summaries are descriptive diagnostics, not proof of calibration within every unseen location.
- The applicability-domain analysis is exploratory and is not a validated operational boundary.
- The cost-loss analysis is dimensionless and hypothetical; it is not a profit analysis or treatment recommendation.
- The Bolivia analysis contains positive epidemic cases only. It cannot estimate specificity, false-positive rate, AUC, calibration, or operational utility.

## Data provenance

The Brazilian disease and weather inputs were obtained through the publicly accessible `r4pde` teaching/data resources maintained by the Del Ponte group. Detailed provenance and the current redistribution caveat are recorded in [`data/raw/SOURCE_README.md`](data/raw/SOURCE_README.md). The original publications and data resources must be cited in the manuscript.

The cached NASA POWER files used in the Bolivia stress test are accompanied by a download manifest and source/method metadata under `results/bolivia/`.

## Reproducibility checks

Saved independent audits are provided in the `results/` directories. The final cross-workflow audit contains 36 checks. See `documentation/FINAL_VALIDATION_REPORT.md` for the latest local validation summary.

For an end-to-end analysis run with explicit final audit verification, use:

```bash
python 00_run_complete.py
```

## License and citation

No public license has yet been assigned. Reuse is not granted merely by access to this private review repository. The authors will add an appropriate license, manuscript citation, and archived release after confirming data-redistribution terms and journal requirements.
