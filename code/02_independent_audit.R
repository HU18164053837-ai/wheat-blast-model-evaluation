options(stringsAsFactors = FALSE)

out_dir <- "results/main"
pred <- read.csv(file.path(out_dir, "23_nested_oof_predictions.csv"), check.names = FALSE)
reported <- read.csv(file.path(out_dir, "24_nested_performance.csv"), check.names = FALSE)
boot <- read.csv(file.path(out_dir, "26_cluster_bootstrap_ci.csv"), check.names = FALSE)
diag <- read.csv(file.path(out_dir, "25_outer_fold_diagnostics.csv"), check.names = FALSE)
tune <- read.csv(file.path(out_dir, "25b_inner_tuning_results.csv"), check.names = FALSE)
checks <- read.csv(file.path(out_dir, "34_validation_checks.csv"), check.names = FALSE)

auc_independent <- function(y, p) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(rank(p, ties.method = "average")[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

logloss_independent <- function(y, p) {
  p <- pmin(pmax(p, 1e-15), 1 - 1e-15)
  -mean(y * log(p) + (1 - y) * log(1 - p))
}

keys <- unique(pred[, c("scheme", "model", "calibration")])
recalc <- list()
for (i in seq_len(nrow(keys))) {
  k <- keys[i, ]
  x <- pred[pred$scheme == k$scheme & pred$model == k$model & pred$calibration == k$calibration, ]
  recalc[[i]] <- data.frame(
    scheme = k$scheme, model = k$model, calibration = k$calibration,
    n_recalc = nrow(x), unique_studies = length(unique(x$study)),
    roc_auc_recalc = auc_independent(x$observed, x$predicted),
    brier_recalc = mean((x$predicted - x$observed)^2),
    log_loss_recalc = logloss_independent(x$observed, x$predicted)
  )
}
recalc <- do.call(rbind, recalc)
comparison <- merge(recalc, reported[, c("scheme", "model", "calibration", "roc_auc", "brier", "log_loss")],
                    by = c("scheme", "model", "calibration"), all.x = TRUE)
comparison$auc_abs_diff <- abs(comparison$roc_auc_recalc - comparison$roc_auc)
comparison$brier_abs_diff <- abs(comparison$brier_recalc - comparison$brier)
comparison$logloss_abs_diff <- abs(comparison$log_loss_recalc - comparison$log_loss)
write.csv(comparison, file.path(out_dir, "36_independent_metric_recalculation.csv"), row.names = FALSE)

pred$key <- paste(pred$scheme, pred$model, pred$calibration, sep = "|")
count_tab <- table(pred$key)
outer_match <- (pred$scheme == "LOYO" & as.character(pred$year) == as.character(pred$outer_group)) |
               (pred$scheme == "LOLO" & pred$location == pred$outer_group)

selected_is_min <- logical(nrow(diag))
for (i in seq_len(nrow(diag))) {
  d <- diag[i, ]
  if (d$model == "M1_logistic") {
    selected_is_min[i] <- d$selected_config %in% c("glm", "ridge_fallback")
    next
  }
  tt <- tune[tune$scheme == d$scheme & tune$outer_group == d$outer_group & tune$model == d$model, ]
  if (!nrow(tt)) { selected_is_min[i] <- FALSE; next }
  min_rows <- tt[abs(tt$brier - min(tt$brier, na.rm = TRUE)) < 1e-12, ]
  if (d$model == "M2_elastic_net") {
    cfg <- sprintf("alpha=%.3f;lambda=%.4f", min_rows$alpha, min_rows$lambda)
  } else {
    cfg <- sprintf("mtry=%d;nodesize=%d;ntree=%d", min_rows$mtry, min_rows$nodesize, min_rows$ntree)
  }
  selected_is_min[i] <- d$selected_config %in% cfg
}

final_models <- readRDS(file.path(out_dir, "models", "frozen_models_v1.rds"))
audit <- data.frame(
  audit_check = c(
    "16_prediction_strata_present", "143_rows_each_stratum", "unique_study_each_stratum",
    "outer_group_matches_heldout_unit", "diagnostic_fold_counts", "train_test_sum_143",
    "selected_config_min_inner_brier", "independent_auc_match", "independent_brier_match",
    "independent_logloss_match", "all_bootstrap_2000_valid", "all_bootstrap_ci_ordered",
    "primary_validation_checks_pass", "final_elastic_net_converged", "final_elastic_iterations"
  ),
  expected = c("16", "TRUE", "TRUE", "TRUE", "60", "TRUE", "TRUE", "<=1e-12", "<=1e-12",
               "<=1e-12", "TRUE", "TRUE", "TRUE", "TRUE", "<=10000"),
  observed = c(
    length(count_tab), all(count_tab == 143L), all(recalc$unique_studies == 143L), all(outer_match),
    nrow(diag), all(diag$n_train + diag$n_test == 143L), all(selected_is_min),
    format(max(comparison$auc_abs_diff), scientific = TRUE),
    format(max(comparison$brier_abs_diff), scientific = TRUE),
    format(max(comparison$logloss_abs_diff), scientific = TRUE),
    all(boot$valid_bootstrap == 2000L & boot$iterations == 2000L),
    all(boot$ci_low <= boot$estimate & boot$estimate <= boot$ci_high),
    all(checks$pass), final_models$M2$model$fit$converged, final_models$M2$model$fit$iterations
  ),
  pass = c(
    length(count_tab) == 16L, all(count_tab == 143L), all(recalc$unique_studies == 143L), all(outer_match),
    nrow(diag) == (9L + 11L) * 3L, all(diag$n_train + diag$n_test == 143L), all(selected_is_min),
    max(comparison$auc_abs_diff) <= 1e-12, max(comparison$brier_abs_diff) <= 1e-12,
    max(comparison$logloss_abs_diff) <= 1e-12,
    all(boot$valid_bootstrap == 2000L & boot$iterations == 2000L),
    all(boot$ci_low <= boot$estimate & boot$estimate <= boot$ci_high),
    all(checks$pass), isTRUE(final_models$M2$model$fit$converged),
    final_models$M2$model$fit$iterations <= 10000L
  )
)
write.csv(audit, file.path(out_dir, "35_independent_audit.csv"), row.names = FALSE)

if (!all(audit$pass)) {
  print(audit[!audit$pass, ])
  stop("Independent audit failed")
}
message("Independent audit passed: ", nrow(audit), "/", nrow(audit), " checks")
