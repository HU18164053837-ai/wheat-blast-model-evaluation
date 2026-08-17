options(stringsAsFactors = FALSE)

out <- "results/main"
read_out <- function(name) read.csv(file.path(out, name), check.names = FALSE)
close_num <- function(a, b, tol = 1e-10) all(is.finite(a) == is.finite(b)) &&
  all(abs(a[is.finite(a)] - b[is.finite(b)]) <= tol)

sens <- read_out("42_sensitivity_extension_metrics.csv")
cont <- read_out("44_continuous_incidence_oof.csv")
cont_m <- read_out("45_continuous_incidence_metrics.csv")
app <- read_out("47_lolo_applicability_predictions.csv")
domain <- read_out("50_applicability_domain_summary.csv")
cost <- read_out("51_cost_loss_scenario.csv")
main <- read_out("23_nested_oof_predictions.csv")
stab <- read_out("53_outer_model_stability.csv")
stab_s <- read_out("54_stability_summary.csv")
checks0 <- read_out("56_extension_validation.csv")

audit <- list()
add <- function(check, expected, observed, pass) {
  audit[[length(audit) + 1L]] <<- data.frame(check = check, expected = as.character(expected),
                                             observed = as.character(observed), pass = isTRUE(pass))
}

add("upstream_validation_all_pass", "TRUE", all(checks0$pass), all(checks0$pass))
add("sensitivity_unique_columns", "TRUE", !anyDuplicated(names(sens)), !anyDuplicated(names(sens)))
add("sensitivity_rows", 7, nrow(sens), nrow(sens) == 7)
add("continuous_keys", 4, length(unique(paste(cont$scheme, cont$model))),
    length(unique(paste(cont$scheme, cont$model))) == 4)

metric_rows <- list()
for (key in unique(paste(cont$scheme, cont$model, sep = "|"))) {
  parts <- strsplit(key, "\\|")[[1]]
  x <- cont[cont$scheme == parts[1] & cont$model == parts[2], ]
  metric_rows[[length(metric_rows) + 1L]] <- data.frame(
    scheme = parts[1], model = parts[2], n = nrow(x),
    mae = mean(abs(x$observed - x$predicted)),
    rmse = sqrt(mean((x$observed - x$predicted)^2)),
    r2_oof = 1 - sum((x$observed - x$predicted)^2) / sum((x$observed - mean(x$observed))^2),
    spearman = suppressWarnings(cor(x$observed, x$predicted, method = "spearman")))
}
metric_recalc <- do.call(rbind, metric_rows)
metric_cmp <- merge(cont_m, metric_recalc, by = c("scheme", "model", "n"), suffixes = c("_file", "_recalc"))
metric_ok <- all(vapply(c("mae", "rmse", "r2_oof", "spearman"), function(v)
  close_num(metric_cmp[[paste0(v, "_file")]], metric_cmp[[paste0(v, "_recalc")]]), logical(1)))
add("continuous_metrics_recomputed", "TRUE", metric_ok, metric_ok)

m1lolo <- main[main$scheme == "LOLO" & main$model == "M1_logistic" & main$calibration == "raw", ]
pred_cmp <- merge(app[, c("study", "observed", "predicted")],
                  m1lolo[, c("study", "observed", "predicted")], by = "study", suffixes = c("_app", "_main"))
pred_ok <- nrow(pred_cmp) == 143 && all(pred_cmp$observed_app == pred_cmp$observed_main) &&
  close_num(pred_cmp$predicted_app, pred_cmp$predicted_main)
add("applicability_uses_frozen_lolo_oof", "TRUE", pred_ok, pred_ok)

domain_re <- do.call(rbind, lapply(split(app, app$outside_domain), function(x) data.frame(
  outside_domain = x$outside_domain[1], n = nrow(x), events = sum(x$observed),
  brier = mean((x$predicted - x$observed)^2),
  mae_probability = mean(abs(x$predicted - x$observed)))))
domain_cmp <- merge(domain[, c("outside_domain", "n", "events", "brier", "mae_probability")],
                    domain_re, by = c("outside_domain", "n", "events"), suffixes = c("_file", "_recalc"))
domain_ok <- nrow(domain_cmp) == 2 && close_num(domain_cmp$brier_file, domain_cmp$brier_recalc) &&
  close_num(domain_cmp$mae_probability_file, domain_cmp$mae_probability_recalc)
add("domain_metrics_recomputed", "TRUE", domain_ok, domain_ok)
add("domain_rule_consistent", "TRUE",
    all(app$outside_domain == (app$mahalanobis_sq > qchisq(.95, 3) | app$out_of_range_features > 0)),
    all(app$outside_domain == (app$mahalanobis_sq > qchisq(.95, 3) | app$out_of_range_features > 0)))

cost_ok <- TRUE
for (i in seq_len(nrow(cost))) {
  x <- main[main$scheme == cost$scheme[i] & main$model == "M1_logistic" & main$calibration == "raw", ]
  r <- cost$cost_loss_ratio[i]; action <- x$predicted >= r
  expense <- mean(ifelse(action, r, ifelse(x$observed == 1, 1, 0)))
  clim <- min(r, mean(x$observed)); perfect <- mean(x$observed) * r
  value <- if (clim > perfect) (clim - expense) / (clim - perfect) else NA_real_
  cost_ok <- cost_ok && close_num(cost$expected_expense[i], expense) && close_num(cost$relative_economic_value[i], value)
}
add("cost_loss_all_rows_recomputed", "TRUE", cost_ok, cost_ok)
add("cost_loss_grid_complete", "2x19", paste(length(unique(cost$scheme)), length(unique(cost$cost_loss_ratio)), sep = "x"),
    length(unique(cost$scheme)) == 2 && length(unique(cost$cost_loss_ratio)) == 19)

fold_counts <- with(stab, table(model, scheme))
fold_ok <- all(fold_counts[, "LOYO"] > 0) && all(fold_counts[, "LOLO"] > 0) &&
  length(unique(stab$outer_group[stab$scheme == "LOYO"])) == 9 &&
  length(unique(stab$outer_group[stab$scheme == "LOLO"])) == 11
add("stability_outer_folds", "9 LOYO; 11 LOLO", paste(length(unique(stab$outer_group[stab$scheme == "LOYO"])),
    length(unique(stab$outer_group[stab$scheme == "LOLO"])), sep = ";"), fold_ok)

coef_boot <- stab_s[stab_s$component == "cluster_bootstrap_coefficient", ]
add("coefficient_bootstrap_terms", 4, nrow(coef_boot), nrow(coef_boot) == 4 && all(coef_boot$n == 2000))
add("predictions_bounded", "[0,1]", sprintf("[%.6f,%.6f]", min(cont$predicted), max(cont$predicted)),
    min(cont$predicted) >= 0 && max(cont$predicted) <= 1)
add("no_missing_key_outputs", 0,
    sum(!complete.cases(cont[, c("study", "scheme", "model", "observed", "predicted")])) +
      sum(!complete.cases(app[, c("study", "observed", "predicted", "outside_domain")])) +
      sum(!complete.cases(cost[, c("scheme", "cost_loss_ratio", "expected_expense")])) ,
    sum(!complete.cases(cont[, c("study", "scheme", "model", "observed", "predicted")])) +
      sum(!complete.cases(app[, c("study", "observed", "predicted", "outside_domain")])) +
      sum(!complete.cases(cost[, c("scheme", "cost_loss_ratio", "expected_expense")])) == 0)

audit <- do.call(rbind, audit)
write.csv(metric_cmp, file.path(out, "57b_continuous_metric_recalculation.csv"), row.names = FALSE)
write.csv(audit, file.path(out, "57_extension_independent_audit.csv"), row.names = FALSE)
if (!all(audit$pass)) {
  print(audit[!audit$pass, ])
  stop("Independent extension audit failed")
}
cat(sprintf("Independent extension audit passed: %d/%d checks.\n", sum(audit$pass), nrow(audit)))
