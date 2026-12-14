# Run from the repository root. Never write to the reference results.
source("code/run_helpers.R")
stage_run("full", c("data", "code"))
for (script in c("01_nested_validation", "03_extension_analysis",
                 "05_robustness_analyses", "06_patos_seasonality_diagnostic",
                 "07_export_locked_model")) {
  run(paste0("code/", script, ".R"))
}
run("code/recalculate_patos_spearman.R", "results/main/22_frozen_features_14d.csv",
    "results/main/Spearman_Verification.txt")
render_outputs()
