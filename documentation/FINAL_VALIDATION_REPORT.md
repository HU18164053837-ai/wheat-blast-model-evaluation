# Final validation report — 17 August 2026

## Execution

- `00_run_all.R` completed all 12 steps with exit code 0.
- The primary nested validation audit passed 15/15 checks.
- The extension audit passed 14/14 checks.
- The cross-workflow audit passed 36/36 checks.
- All LOYO and LOLO model/calibration strata contain 143 unique out-of-fold study predictions.
- All reported deployment-unit bootstrap summaries contain 2,000 valid replicates.

## Reviewer-requested corrections

- M1, M2 and M3 use the same three predictors in the primary comparison.
- Eight-predictor models are isolated as supplementary expanded-feature sensitivity analyses.
- LOYO uncertainty resamples years; LOLO uncertainty resamples locations.
- The same resampling logic is used for binary performance, paired contrasts, continuous incidence and cost-loss analyses.
- Nested recalibration is retained and estimated only from inner out-of-fold predictions; pooled calibration summaries are interpreted descriptively.
- Calibration, applicability-domain, cost-loss, Patos seasonality and Bolivia claims were restricted to the evidence supported by the design.
- Superseded location-year and eight-predictor outputs were preserved with explicit `_original.csv` names.

## Key reproduced values

- LOYO M1: ROC AUC 0.835; Brier score 0.167.
- LOLO M1: ROC AUC 0.790; Brier score 0.183.
- Bolivia: three of three nominal epidemic cases above the frozen threshold; 45 of 45 heading-date scenarios above the threshold; minimum scenario probability 0.602.

## Artifact QA

- Figure 1 preserves the co-author-supplied design with only two obsolete method statements replaced; Figures 2-4 were regenerated from analytical outputs. All four are supplied in SVG, PDF, TIFF and PNG-preview formats.
- Figure source-data tables were regenerated in `data/derived/`.
- The revised manuscript rendered to 41 pages and was visually checked.
- The reviewer guide/change record rendered to five pages and was visually checked.
- No clipped figures, overlapping panels, corrupted location labels or broken page layouts were observed.

## Non-fatal environment notes

- R emitted locale warnings because `C.UTF-8` is not a registered Windows locale; these did not affect calculations.
- Base Windows TIFF/PNG devices are used for non-ASCII package paths because some `ragg` builds cannot open such paths reliably.
- The Bolivia script may emit Arial font-database warnings on some Windows installations; vector PDF/SVG and raster outputs were generated successfully.
