options(stringsAsFactors = FALSE)
for (f in c("01_nested_validation.R", "03_extension_analysis.R",
            "05_robustness_analyses.R", "06_patos_seasonality_diagnostic.R")) {
  source(file.path("code", f), encoding = "UTF-8")
}
for (job in list(
  c("code/figure1.R", "results/main", "figures/main"),
  c("code/recalculate_patos_spearman.R", "results/main/22_frozen_features_14d.csv",
    "results/main/Spearman_Verification.txt"))) {
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(job))
  stopifnot(status == 0L)
}
