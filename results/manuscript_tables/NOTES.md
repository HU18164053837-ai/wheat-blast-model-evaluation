# Reading the tables

The CSVs here are transcriptions of manuscript tables. Header superscripts
refer to manuscript footnotes. The notes below paraphrase those footnotes;
they are not estimated by the scripts. Generated tables use plain column names.

- **Table 1:** the unlabeled fourth column counts outbreaks (incidence ≥20%).
  Proportion is outbreaks divided by observations, truncated at two decimal
  places. Median, Q1 and Q3 are incidence percentages truncated at one decimal.
  Location and year are separate summaries of the same studies.
- **Table 2:** all three models use relative humidity, minimum temperature and
  rainfall. LOYO and LOLO hold out years and locations, respectively; 95%
  intervals resample the corresponding units. ROC AUC and precision–recall
  AUC measure discrimination. Lower Brier score (mean squared probability error)
  and log loss (cross-entropy) are better. Sensitivity and specificity refer
  to outbreaks and non-outbreaks at the selected cutoff. Calibration intercept
  (slope fixed at one) and slope have targets zero and one. ROC AUC, Brier
  and their intervals use three decimal places; other metrics use two.
- **Table S3:** full-data logistic coefficients and standard errors use all
  143 studies. Predictor effects are per standard deviation. Odds ratios are
  exponentiated coefficients. Bootstrap estimates are medians over 2,000
  location–year resamples with percentile 95% limits. Sign consistency is
  the fraction matching the full-fit sign for these terms. Estimates, standard
  errors, odds ratios and limits use three significant figures; sign fractions
  use three decimal places with half-up rounding. CSVs omit trailing zeros.
