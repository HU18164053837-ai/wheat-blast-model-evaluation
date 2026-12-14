# Performance of a pre-heading weather-based model for wheat head blast prediction across years and locations

Yi Hu, Ruiling Lü, and Emerson M. Del Ponte. Reproducibility materials for the revised Journal of Phytopathology manuscript.

The study compares logistic regression, elastic-net logistic regression, and random forest using 14 days of pre-heading weather. It evaluates transfer across years (LOYO) and locations (LOLO) in 143 Brazilian field observations from 11 locations, 9 years, and 42 location–year combinations.

## Data and license

See [data provenance](data/raw/SOURCE_README.md) for sources and citations. The input CSVs may be distributed in this repository. The MIT license covers analysis and figure-generation software, not third-party data; consult the data providers for terms governing other uses.

## Reproduction

Run from the repository root with R 4.4.1, Cairo graphics and Arial available.
Install dependencies once:

```sh
Rscript 00_install_packages.R
```

**Quick check** (no model fitting):

```sh
Rscript 00_reproduce_figures_tables.R
```

**Full analysis** (from the two input CSVs):

```sh
Rscript 00_run_all.R
```

Each command stages its inputs under `reproduced/quick/` or `reproduced/full/`.
Move the corresponding directory aside before repeating a run. Each module
runs in a fresh R process. Errors stop the workflow. Generated files never
replace the reference results.

### Analysis sequence

1. `01_nested_validation.R`: weather features, nested LOYO and LOLO, deployment-unit bootstrap, final fits.
2. `03_extension_analysis.R`: continuous incidence, applicability domain, coefficient stability.
3. `05_robustness_analyses.R`: heading dates, thresholds and location influence.
4. `06_patos_seasonality_diagnostic.R`: seasonal associations and adjusted fits.
5. `07_export_locked_model.R`: export the logistic model from `results/main/models/frozen_models.rds`.
6. `recalculate_patos_spearman.R`: heading day versus incidence at Patos de Minas.
7. Both workflows render the following outputs using scripts in `code/`.

| Output | Script | Source CSV prefixes under results/ |
|---|---|---|
| Figure 1 | figure1.R | main: 24, 26, 27 |
| Figure 2 | other_figures.R | main: 48, 50 |
| Figures S1, S2, S3 | other_figures.R | sensitivity: 61, 63, 64 |
| Table 1 | tables.R | main: 22 |
| Table 2 | tables.R | main: 24, 26 |
| Table S3 | tables.R | main: 31, 54 |

Compare generated `figures/` and `tables/` within each run with the reference
artwork in `figures/` and the typeset table extracts in `results/manuscript_tables/`.
The generated CSVs use descriptive column names and separate limits for Table S3.
Table 1 retains the manuscript's truncated proportions and incidence summaries.
The submitted document rescaled some images; native exports can differ in pixel
dimensions. Font rendering depends on the platform. Numerical results are in
`results/main/`, `results/sensitivity/` and `results/seasonality/`.

To verify the table bodies against the manuscript extracts, run
`Rscript code/check_tables.R quick` or `Rscript code/check_tables.R full`.
The check normalizes spaces and minus signs, splits the two Table S3 limits,
and ignores trailing zeros in numeric fields. A mismatch stops the check.
