# Bolivia 2015 external case-series stress test

## Technical summary

Using the frozen 143-study Brazilian M1 logistic model without refitting, retuning, recalibration, or threshold optimization, all three published 2015 Bolivia natural epidemic cases were classified above the frozen outbreak threshold of 0.367.

Across the +/-7-day phenological-alignment grid, 45 of 45 site-shift scenarios remained above the threshold. However, 1 of the 3 nominal cases and 25 of the 45 shift scenarios were flagged by the defined training-feature diagnostic, mainly because Cuatro Canadas had a 14-day rainfall total beyond the Brazilian training maximum. This shows only that the frozen model assigned above-threshold risk to these published positive cases across the alignment scenarios; it does not establish operational calibration, specificity, external decision utility, or a spray decision rule because the series contains no non-epidemic controls.

## Key findings with visual evidence

Nominal predicted probabilities were 0.956, 0.902, 0.811 for OK1, OK2, and CC, respectively.

The probability ranges across the +/-7-day phenological-alignment scenarios were OK1 0.926-0.969; OK2 0.626-0.953; CC 0.602-0.923.

Applicability-domain diagnostics flagged CC at the nominal heading date; OK1 crossed the domain boundary under some shifted heading-date assumptions, OK2 remained inside the domain across all shifts, and CC remained extrapolative under the rainfall-based domain rule.

See `figures/FigureS5_Bolivia_2015_stress_test.*` for the manuscript-ready stress-test figure.

## Scope, data, and metric definitions

External case source: Mills et al. (2021), Plant Disease, DOI 10.1094/PDIS-04-20-0876-RE. The study reported naturally infected wheat spike blast epidemics at Okinawa 1, Okinawa 2, and Cuatro Canadas near Santa Cruz de la Sierra, Bolivia, in 2015. A susceptible cultivar (Atlax) was grown and final mean spike blast incidence exceeded 20% at all three locations.

Weather source: NASA POWER Daily API, Local Solar Time, Agroclimatology community, parameters RH2M, T2M_MIN, and PRECTOTCORR.

Outcome mapping: each Bolivia location was treated as an event case because its published final spike blast incidence exceeded the frozen >=20% outbreak definition.

## Methodology

For each site, daily NASA POWER weather was downloaded for the period needed to cover the published Feekes 10.5 date +/-7 days. For every assumed heading date, the exact frozen feature window was reconstructed from days -14 to -1: mean relative humidity, mean minimum temperature, and cumulative precipitation.

The locked M1 linear predictor used the frozen standardized coefficients, centers, scales, and threshold exported from the original 143-study analysis. No Bolivia record was used to estimate any model parameter.

Applicability domain was flagged when a primary feature was outside the full training min/max or when the standardized three-feature Mahalanobis distance exceeded the 95% chi-square cutoff.

## Limitations, uncertainty, and robustness checks

This is an external case-series stress test, not a full external validation. Because all three Bolivia observations are epidemic cases, the analysis can only check whether known outbreaks are assigned high pre-heading risk. It cannot quantify false alarms, specificity, AUC, calibration slope, or operational utility.

The phenological-alignment grid examines uncertainty in aligning the published Feekes 10.5 observation to the heading reference used in the Brazilian analysis. It does not replace raw plot-level disease progress and on-site weather data. The CC case should be interpreted as an extrapolative stress test because its pre-heading cumulative rainfall exceeded the training maximum.

## Recommended next steps

Use this analysis as a supplementary external stress test if the manuscript needs more evidence beyond Brazil, while keeping the main conclusion centered on internal-external validation across Brazilian years and locations.

Seek true external datasets containing both outbreak and non-outbreak field-years from Bangladesh, Bolivia, Paraguay, Argentina, or China before claiming full geographic validation.

## Further questions

Would raw plot-level data from the Bolivia study allow a cleaner definition of event timing, and could nearby non-epidemic field-years be paired as external controls?
