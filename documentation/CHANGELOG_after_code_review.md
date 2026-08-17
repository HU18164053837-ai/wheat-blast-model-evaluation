# Changes made after the reproducibility review

## Model comparison

- M1 logistic regression, M2 elastic net and M3 random forest now use the same three pre-heading predictors: mean relative humidity, mean minimum temperature and cumulative rainfall for days -14 to -1.
- Hyperparameter selection remains fully nested within each outer training set. For the random forest, the candidate `mtry` values are limited to 1-3, consistent with the three-predictor input.
- The previous eight-predictor elastic-net and random-forest models have been retained only as an explicitly labelled expanded-feature sensitivity analysis. Their predictions, tuning records and performance estimates are saved separately in files 37-40.

## Uncertainty and calibration

- Bootstrap uncertainty now follows the intended deployment task: years are resampled for LOYO and locations are resampled for LOLO.
- This change was applied consistently to ROC AUC, Brier score, paired model contrasts, continuous-incidence models and cost-loss curves.
- Earlier location-year bootstrap outputs were preserved with `_original.csv` filenames so that no previous analytical result was overwritten without a record.
- Nested recalibration remains estimated exclusively from inner out-of-fold predictions within each outer training set. Pooled outer-fold calibration plots and coefficients are described as descriptive diagnostics and not as evidence of calibration within individual unseen locations.

## Interpretation

- The Mahalanobis-distance rule is described as an exploratory applicability-domain diagnostic or extrapolation flag, not as a validated operational boundary.
- The cost-loss analysis is explicitly dimensionless and hypothetical. Claims of profitability or a direct pesticide-treatment rule have been removed.
- The Patos de Minas minimum-temperature result is interpreted as seasonally entangled with sequential planting dates. It is not presented as an independent causal temperature effect.
- The model is consistently framed as pre-heading risk stratification, not as a direct infection model.

## Bolivia positive-case stress test

- The three Bolivian records are described as published epidemic cases, not as a representative external validation sample.
- All three nominal cases were classified above the frozen threshold. All 45 heading-date scenarios (-7 to +7 days across three sites) also remained above the threshold.
- The analysis is now interpreted as a positive-case stress test of phenological alignment and predictor-space extrapolation.
- The manuscript states that these positive-only cases cannot estimate specificity, false-positive rate, ROC AUC, calibration or operational decision utility.
- The Cabeza de Vaca case remains flagged for predictor-space extrapolation rather than being treated as routine transport validation.

## Manuscript and figures

- The Abstract, Methods, Results, Discussion, Table 2, Table 4 and figure legends were updated from regenerated outputs.
- Figure 1 preserves Emerson M. Del Ponte's supplied composition and artwork. Only the model-comparison and uncertainty text was minimally updated to show the equal three-predictor comparison and deployment-aligned resampling design.
- Figures 2 and 4 use the revised bootstrap intervals; Figure 3 labels were repaired for cross-platform rendering.
- Figure source-data tables were regenerated in `data/derived/`.

## Reproducibility checks

- The full workflow is run by `00_run_all.R` in 12 ordered steps.
- Existing primary and extension audits passed 15/15 and 14/14 checks, respectively.
- The new cross-workflow audit passed 36/36 checks, including predictor parity, out-of-fold completeness, bootstrap units, preservation of superseded outputs, Bolivia interpretation, README recalibration wording and end-to-end entry-point availability.
- The revised Word manuscript was rendered to 41 pages and visually checked for page breaks, figure placement, table clipping and label corruption.
