options(stringsAsFactors = FALSE)

root <- "."
main <- file.path(root, "results", "main")
bol <- file.path(root, "results", "bolivia")
out_file <- file.path(main, "58_emerson_revision_independent_audit.csv")

checks <- list()
add_check <- function(name, pass, detail) {
  checks[[length(checks) + 1L]] <<- data.frame(
    check = name, status = if (isTRUE(pass)) "PASS" else "FAIL",
    detail = as.character(detail), stringsAsFactors = FALSE)
}

features <- read.csv(file.path(main, "22_frozen_features_14d.csv"), check.names = FALSE)
oof <- read.csv(file.path(main, "23_nested_oof_predictions.csv"), check.names = FALSE)
tune <- read.csv(file.path(main, "25b_inner_tuning_results.csv"), check.names = FALSE)
boot <- read.csv(file.path(main, "26_cluster_bootstrap_ci.csv"), check.names = FALSE)
paired <- read.csv(file.path(main, "27_paired_model_differences.csv"), check.names = FALSE)
pars <- read.csv(file.path(main, "31_final_model_parameters.csv"), check.names = FALSE)
expanded <- read.csv(file.path(main, "37_expanded_feature_oof_predictions.csv"), check.names = FALSE)
cont <- read.csv(file.path(main, "44_continuous_incidence_oof.csv"), check.names = FALSE)
cont_tune <- read.csv(file.path(main, "44b_continuous_rf_tuning.csv"), check.names = FALSE)
cont_boot <- read.csv(file.path(main, "46_continuous_incidence_cluster_bootstrap.csv"), check.names = FALSE)
cost_boot <- read.csv(file.path(main, "52_cost_loss_cluster_bootstrap.csv"), check.names = FALSE)
bol_shift <- read.csv(file.path(bol, "03_bolivia_shift_level_predictions.csv"), check.names = FALSE)
bol_case <- read.csv(file.path(bol, "04_bolivia_case_level_summary.csv"), check.names = FALSE)
bol_agg <- read.csv(file.path(bol, "05_bolivia_aggregate_metrics.csv"), check.names = FALSE)
bol_meta <- read.csv(file.path(bol, "08_bolivia_source_and_method_metadata.csv"), check.names = FALSE)

primary <- c("rh_mean", "tmin_mean", "rain_sum")
add_check("primary_features_present", all(primary %in% names(features)), paste(primary, collapse = ", "))

for (s in c("LOYO", "LOLO")) for (m in c("M1_logistic", "M2_elastic_net", "M3_random_forest")) {
  z <- oof[oof$scheme == s & oof$model == m & oof$calibration == "raw", ]
  add_check(paste("OOF", s, m), nrow(z) == 143L && length(unique(z$study)) == 143L,
            paste("rows", nrow(z), "unique", length(unique(z$study))))
}

rf_mtry <- tune$mtry[tune$model == "M3_random_forest" & is.finite(tune$mtry)]
add_check("primary_RF_mtry_limited_to_three_predictors", length(rf_mtry) > 0L && all(rf_mtry %in% 1:3),
          paste(sort(unique(rf_mtry)), collapse = ","))
add_check("final_M2_uses_three_predictors", sum(pars$model == "M2_elastic_net" & pars$term %in% primary) == 3L,
          paste(pars$term[pars$model == "M2_elastic_net"], collapse = ", "))
add_check("final_M3_uses_three_predictors", sum(pars$model == "M3_random_forest" & pars$term %in% primary) == 3L,
          paste(pars$term[pars$model == "M3_random_forest"], collapse = ", "))

expected_unit <- c(LOYO = "year", LOLO = "location")
for (s in names(expected_unit)) {
  z <- boot[boot$scheme == s, ]
  add_check(paste("deployment_bootstrap_unit", s), nrow(z) > 0L && all(z$resampling_unit == expected_unit[[s]]),
            paste(unique(z$resampling_unit), collapse = ","))
  add_check(paste("deployment_bootstrap_iterations", s), nrow(z) > 0L && all(z$iterations == 2000L & z$valid_bootstrap == 2000L),
            paste(range(z$valid_bootstrap), collapse = "-"))
  p <- paired[paired$scheme == s, ]
  add_check(paste("paired_bootstrap_unit", s), nrow(p) > 0L && all(p$resampling_unit == expected_unit[[s]]),
            paste(unique(p$resampling_unit), collapse = ","))
}

expanded_counts <- aggregate(study ~ scheme + model + calibration, expanded, function(x) length(unique(x)))
add_check("expanded_eight_predictor_analysis_is_supplementary_and_complete",
          nrow(expanded_counts) == 8L && all(expanded_counts$study == 143L),
          paste("strata", nrow(expanded_counts), "counts", paste(unique(expanded_counts$study), collapse = ",")))

for (s in c("LOYO", "LOLO")) for (m in c("M1c_fractional_logit", "M3c_random_forest")) {
  z <- cont[cont$scheme == s & cont$model == m, ]
  add_check(paste("continuous_OOF", s, m), nrow(z) == 143L && length(unique(z$study)) == 143L,
            paste("rows", nrow(z), "unique", length(unique(z$study))))
}
add_check("continuous_RF_mtry_limited_to_three_predictors",
          all(cont_tune$mtry[is.finite(cont_tune$mtry)] %in% 1:3),
          paste(sort(unique(cont_tune$mtry[is.finite(cont_tune$mtry)])), collapse = ","))
for (s in names(expected_unit)) {
  z <- cont_boot[cont_boot$scheme == s, ]
  add_check(paste("continuous_bootstrap_unit", s), nrow(z) > 0L && all(z$resampling_unit == expected_unit[[s]]),
            paste(unique(z$resampling_unit), collapse = ","))
  q <- cost_boot[cost_boot$scheme == s, ]
  add_check(paste("cost_loss_bootstrap_unit", s), nrow(q) > 0L && all(q$resampling_unit == expected_unit[[s]]),
            paste(unique(q$resampling_unit), collapse = ","))
}

archived <- c("26b_location_year_bootstrap_sensitivity_original.csv",
              "44x_expanded_feature_continuous_oof_original.csv",
              "44y_expanded_feature_continuous_rf_tuning_original.csv",
              "45x_expanded_feature_continuous_metrics_original.csv",
              "46x_location_year_bootstrap_continuous_original.csv",
              "52x_location_year_bootstrap_cost_loss_original.csv")
add_check("superseded_results_preserved", all(file.exists(file.path(main, archived))),
          paste(archived[file.exists(file.path(main, archived))], collapse = "; "))

add_check("Bolivia_three_nominal_epidemic_cases_above_threshold",
          nrow(bol_case) == 3L && length(unique(bol_shift$frozen_threshold)) == 1L &&
            all(bol_case$nominal_probability > unique(bol_shift$frozen_threshold)),
          paste(round(bol_case$nominal_probability, 3), collapse = ", "))
add_check("Bolivia_all_45_heading_date_scenarios_above_threshold",
          nrow(bol_shift) == 45L && all(bol_shift$predicted_probability > bol_shift$frozen_threshold),
          paste("rows", nrow(bol_shift), "minimum p", round(min(bol_shift$predicted_probability), 3)))
add_check("Bolivia_outputs_do_not_label_positive_case_fraction_as_sensitivity",
          !"sensitivity" %in% names(bol_agg) &&
            "positive_case_classification_proportion" %in% names(bol_agg) &&
            !any(grepl("sensitivity", bol_agg$analysis, ignore.case = TRUE)),
          paste(names(bol_agg), collapse = ", "))
add_check("Bolivia_metadata_uses_phenological_alignment_terminology",
          any(bol_meta$field == "phenological_alignment_uncertainty") &&
            !any(grepl("sensitivity", bol_meta$field, ignore.case = TRUE)),
          paste(bol_meta$field, collapse = ", "))

readme_text <- paste(readLines(file.path(root, "README.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
add_check("README_describes_nested_recalibration_correctly",
          grepl("estimated exclusively from inner out-of-fold predictions", readme_text, fixed = TRUE) &&
            !grepl(paste("no fold-specific", "recalibration was applied"), readme_text, fixed = TRUE),
          "nested recalibration and pooled-calibration interpretation checked")
add_check("end_to_end_master_entry_point_present",
          file.exists(file.path(root, "00_run_complete.py")), "00_run_complete.py")

for (f in c("35_independent_audit.csv", "57_extension_independent_audit.csv")) {
  z <- read.csv(file.path(main, f), check.names = FALSE)
  add_check(paste0("all_checks_pass_in_", f), all(z$status == "PASS"), paste(table(z$status), collapse = "; "))
}
zb <- read.csv(file.path(bol, "11_bolivia_independent_audit.csv"), check.names = FALSE)
add_check("all_Bolivia_audit_checks_pass", all(zb$status == "PASS"), paste(table(zb$status), collapse = "; "))

audit <- do.call(rbind, checks)
write.csv(audit, out_file, row.names = FALSE, na = "")
print(audit)
if (any(audit$status != "PASS")) stop("Emerson revision independent audit failed. See: ", out_file)
message("Emerson revision independent audit passed: ", nrow(audit), "/", nrow(audit), " checks.")
