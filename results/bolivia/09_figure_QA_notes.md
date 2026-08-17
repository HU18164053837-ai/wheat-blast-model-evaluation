# Figure QA notes

Core conclusion: the frozen Brazilian pre-heading risk-stratification model assigns high outbreak probabilities to the three published 2015 Bolivia natural epidemic cases, and this classification is stable to +/-7 days of heading-date uncertainty.

Evidence chain: each line is one Bolivia field location; x-axis perturbes the published Feekes 10.5 date; y-axis is the frozen M1 probability; dashed line is the frozen threshold; the open nominal marker is the published heading date.

Archetype: quantitative validation/stress-test chart.

Backend: R/ggplot2 only. No Python graphics backend was used.

Exports: PDF, SVG, TIFF, and PNG preview were produced from the same ggplot object.

Training-feature domain rule: outside domain if any primary feature lies outside the full 143-study training min/max or Mahalanobis D2 exceeds qchisq(0.95, df=3) = 7.815.

Statistical caveat: the Bolivia cases are all outbreak events and cannot estimate specificity, AUC, calibration, or false-positive behavior.
