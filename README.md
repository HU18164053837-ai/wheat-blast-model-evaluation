# Performance of a pre-heading weather-based model for wheat head blast prediction across years and locations

Yi Hu, Ruiling Lü, and Emerson M. Del Ponte. Reproducibility materials for the revised Journal of Phytopathology manuscript.

The study compares logistic regression, elastic-net logistic regression, and random forest using 14 days of pre-heading weather. It evaluates transfer across years (LOYO) and locations (LOLO) in 143 Brazilian field observations from 11 locations, 9 years, and 42 location–year combinations.

## Data and license

See [data provenance](data/raw/SOURCE_README.md) for sources and citations. The input CSVs may be distributed in this repository. The MIT license covers analysis and figure-generation software, not third-party data; consult the data providers for terms governing other uses.

## Reproduction

Use R 4.4.1. From the repository root:

```sh
Rscript 00_install_packages.R
Rscript code/figure1.R results/main figures/main
Rscript code/recalculate_patos_spearman.R results/main/22_frozen_features_14d.csv results/main/Spearman_Verification.txt
```

These commands reproduce Figure 1 and the Patos de Minas rank-correlation check from frozen outputs, without refitting. The analysis scripts under `code/` document feature construction, nested validation, bootstrap, applicability-domain, continuous-incidence, sensitivity, and seasonal diagnostics. The frozen tabular outputs are under `results/`; manuscript figures are under `figures/`.

To rerun the analysis from the input tables, use `Rscript 00_run_all.R` after installing dependencies. This overwrites generated results. The sequence is nested validation and deployment-unit bootstrap (`01`), continuous incidence, domain and coefficient diagnostics (`03`), robustness analyses (`05`), and seasonal diagnostics (`06`), followed by Figure 1 and the correlation check.

Figure 1 uses the performance, interval, and paired-contrast CSVs in `results/main/`. Figure 2 uses the location and domain diagnostics from scripts 01 and 03. Figures S1–S3 correspond to heading-date, outbreak-threshold, and location-removal results from script 05. Table S3 is the manuscript's standardized-coefficient and bootstrap table; its reported values are preserved in `results/manuscript_tables/TableS3.csv`. Figure 2 and Figures S1–S3 are provided as final manuscript artwork.
