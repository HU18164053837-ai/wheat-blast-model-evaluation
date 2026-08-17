options(stringsAsFactors = FALSE, warn = 1)

output_dir <- "results/main"
source_lines <- readLines(file.path("code", "01_nested_validation.R"), encoding = "UTF-8")
cut_at <- grep('message\\("Preparing frozen 14-day features"\\)', source_lines)[1]
if (is.na(cut_at)) stop("Execution marker not found")
eval(parse(text = source_lines[seq_len(cut_at - 1L)]), envir = .GlobalEnv)

dat14 <- prepare_data(14L, 20)
dat14$inc_prop <- dat14$inc_mean / 100

weather_joined <- merge(weather, disease[, c("study", "heading")], by = "study", sort = FALSE)
weather_joined$heading_date <- as.Date(weather_joined$heading, format = "%d-%m-%Y")
weather_joined$weather_date <- as.Date(weather_joined$YYYYMMDD)
weather_joined$relative_day <- as.integer(weather_joined$weather_date - weather_joined$heading_date)
w14 <- weather_joined[weather_joined$relative_day >= -14 & weather_joined$relative_day <= -1, ]
rain_ge1 <- aggregate(PRECTOTCORR ~ study, w14, function(x) sum(x >= 1))
names(rain_ge1)[2] <- "rain_days_ge1"
dat14 <- merge(dat14, rain_ge1, by = "study", all.x = TRUE, sort = FALSE)
dat14 <- dat14[order(dat14$study), ]

grouped_outer <- function(dat, scheme) {
  variable <- if (scheme == "LOYO") "year" else "location"
  lapply(unique(dat[[variable]]), function(g) list(
    group = as.character(g), train = which(dat[[variable]] != g), test = which(dat[[variable]] == g)))
}

fit_binary_features <- function(train, features) {
  fit <- fit_main_model(as.matrix(train[, features, drop = FALSE]), train$outbreak)
  fit$features <- features
  fit
}

predict_binary_features <- function(fit, test) {
  predict_main_model(fit, as.matrix(test[, fit$features, drop = FALSE]))
}

inner_binary_oof <- function(train, features, seed) {
  folds <- make_group_folds(train$site_year, train$outbreak, min(5L, length(unique(train$site_year))), seed)
  p <- rep(NA_real_, nrow(train))
  for (f in unique(folds)) {
    tr <- train[folds != f, ]; te <- train[folds == f, ]
    p[folds == f] <- predict_binary_features(fit_binary_features(tr, features), te)
  }
  p
}

run_binary_sensitivity <- function(dat, features, scheme, label, seed) {
  out <- list()
  for (i in seq_along(grouped_outer(dat, scheme))) {
    fold <- grouped_outer(dat, scheme)[[i]]
    train <- dat[fold$train, ]; test <- dat[fold$test, ]
    inner_p <- inner_binary_oof(train, features, seed + i * 13L)
    threshold <- choose_threshold(train$outbreak, inner_p)
    p <- predict_binary_features(fit_binary_features(train, features), test)
    out[[i]] <- data.frame(study = test$study, year = test$year, location = test$location,
                           site_year = test$site_year, scheme = scheme, outer_group = fold$group,
                           analysis = label, observed = test$outbreak, predicted = p,
                           threshold = threshold$threshold,
                           predicted_class = as.integer(p >= threshold$threshold))
  }
  do.call(rbind, out)
}

message("Running remaining binary sensitivity analyses")
sensitivity_sets <- list()
for (scheme in c("LOYO", "LOLO")) {
  sensitivity_sets[[length(sensitivity_sets) + 1L]] <- run_binary_sensitivity(
    dat14, c("rh_mean", "tmin_mean", "rain_days"), scheme, "rain_days_gt0", 20260811L)
  sensitivity_sets[[length(sensitivity_sets) + 1L]] <- run_binary_sensitivity(
    dat14, c("rh_mean", "tmin_mean", "rain_days_ge1"), scheme, "rain_days_ge1", 20261811L)
  sensitivity_sets[[length(sensitivity_sets) + 1L]] <- run_binary_sensitivity(
    dat14, c("rh90_days", "tmin_mean", "rain_sum"), scheme, "rh90_days_replaces_mean_rh", 20262811L)
}
patos <- dat14[dat14$location == "Patos de Minas", ]
sensitivity_sets[[length(sensitivity_sets) + 1L]] <- run_binary_sensitivity(
  patos, primary_features, "LOYO", "patos_internal_loyo", 20263811L)
sensitivity_predictions <- do.call(rbind, sensitivity_sets)
write.csv(sensitivity_predictions, file.path(output_dir, "41_sensitivity_extension_predictions.csv"), row.names = FALSE)

sensitivity_metrics <- list()
for (key in unique(paste(sensitivity_predictions$analysis, sensitivity_predictions$scheme, sep = "|"))) {
  parts <- strsplit(key, "\\|")[[1]]
  x <- sensitivity_predictions[sensitivity_predictions$analysis == parts[1] & sensitivity_predictions$scheme == parts[2], ]
  m <- probability_metrics(x$observed, x$predicted, x$predicted_class)
  sensitivity_metrics[[length(sensitivity_metrics) + 1L]] <- cbind(
    data.frame(analysis = parts[1], scheme = parts[2]), m)
}
sensitivity_metrics <- do.call(rbind, sensitivity_metrics)
write.csv(sensitivity_metrics, file.path(output_dir, "42_sensitivity_extension_metrics.csv"), row.names = FALSE)
write.csv(sensitivity_predictions[sensitivity_predictions$analysis == "patos_internal_loyo", ],
          file.path(output_dir, "43_patos_internal_loyo_predictions.csv"), row.names = FALSE)

fit_fractional <- function(train, features) {
  scaler <- make_scaler(as.matrix(train[, features, drop = FALSE]))
  z <- apply_scaler(as.matrix(train[, features, drop = FALSE]), scaler)
  fit <- glm(inc_prop ~ ., data = data.frame(inc_prop = train$inc_prop, z, check.names = FALSE),
             family = quasibinomial(link = "logit"))
  list(fit = fit, scaler = scaler, features = features)
}

predict_fractional <- function(object, test) {
  z <- apply_scaler(as.matrix(test[, object$features, drop = FALSE]), object$scaler)
  pmin(pmax(as.numeric(predict(object$fit, data.frame(z, check.names = FALSE), type = "response")), 0), 1)
}

select_rf_regression <- function(train, seed, features = primary_features) {
  folds <- make_group_folds(train$site_year, as.integer(train$inc_prop >= median(train$inc_prop)),
                            min(5L, length(unique(train$site_year))), seed)
  configs <- expand.grid(mtry = seq_len(length(features)), nodesize = c(1L, 5L), ntree = 500L)
  scores <- vector("list", nrow(configs)); preds <- vector("list", nrow(configs))
  for (i in seq_len(nrow(configs))) {
    p <- rep(NA_real_, nrow(train))
    for (f in unique(folds)) {
      tr <- train[folds != f, ]; te <- train[folds == f, ]
      scaler <- make_scaler(as.matrix(tr[, features]))
      xtr <- apply_scaler(as.matrix(tr[, features]), scaler)
      xte <- apply_scaler(as.matrix(te[, features]), scaler)
      set.seed(seed + i * 100L + f)
      fit <- randomForest(x = xtr, y = tr$inc_prop, mtry = configs$mtry[i],
                          nodesize = configs$nodesize[i], ntree = configs$ntree[i])
      p[folds == f] <- pmin(pmax(predict(fit, xte), 0), 1)
    }
    scores[[i]] <- data.frame(configs[i, ], rmse = sqrt(mean((p - train$inc_prop)^2)),
                              mae = mean(abs(p - train$inc_prop)))
    preds[[i]] <- p
  }
  tab <- do.call(rbind, scores); best <- order(tab$rmse, tab$mae, -tab$nodesize)[1]
  list(config = tab[best, ], tuning = tab, features = features)
}

fit_rf_regression <- function(train, config, seed, features = primary_features) {
  scaler <- make_scaler(as.matrix(train[, features]))
  x <- apply_scaler(as.matrix(train[, features]), scaler)
  set.seed(seed)
  fit <- randomForest(x = x, y = train$inc_prop, mtry = config$mtry,
                      nodesize = config$nodesize, ntree = config$ntree, importance = TRUE)
  list(fit = fit, scaler = scaler, features = features)
}

predict_rf_regression <- function(object, test) {
  x <- apply_scaler(as.matrix(test[, object$features]), object$scaler)
  pmin(pmax(as.numeric(predict(object$fit, x)), 0), 1)
}

message("Running continuous-incidence nested validation")
continuous_rows <- list(); continuous_tuning <- list()
for (scheme in c("LOYO", "LOLO")) {
  folds <- grouped_outer(dat14, scheme)
  for (i in seq_along(folds)) {
    fold <- folds[[i]]; train <- dat14[fold$train, ]; test <- dat14[fold$test, ]
    frac <- fit_fractional(train, primary_features)
    p1 <- predict_fractional(frac, test)
    continuous_rows[[length(continuous_rows) + 1L]] <- data.frame(
      study = test$study, year = test$year, location = test$location, site_year = test$site_year,
      scheme = scheme, outer_group = fold$group, model = "M1c_fractional_logit",
      observed = test$inc_prop, predicted = p1)
    sel <- select_rf_regression(train, 20270000L + i * 37L + ifelse(scheme == "LOLO", 1000L, 0L), primary_features)
    rf <- fit_rf_regression(train, sel$config, 20271000L + i * 41L, primary_features)
    p3 <- predict_rf_regression(rf, test)
    continuous_rows[[length(continuous_rows) + 1L]] <- data.frame(
      study = test$study, year = test$year, location = test$location, site_year = test$site_year,
      scheme = scheme, outer_group = fold$group, model = "M3c_random_forest",
      observed = test$inc_prop, predicted = p3)
    tt <- sel$tuning; tt$scheme <- scheme; tt$outer_group <- fold$group
    continuous_tuning[[length(continuous_tuning) + 1L]] <- tt
  }
}
continuous_oof <- do.call(rbind, continuous_rows)
write.csv(continuous_oof, file.path(output_dir, "44_continuous_incidence_oof.csv"), row.names = FALSE)
write.csv(do.call(rbind, continuous_tuning), file.path(output_dir, "44b_continuous_rf_tuning.csv"), row.names = FALSE)

continuous_metric <- function(y, p) data.frame(
  mae = mean(abs(y - p)), rmse = sqrt(mean((y - p)^2)),
  r2_oof = 1 - sum((y - p)^2) / sum((y - mean(y))^2),
  spearman = suppressWarnings(cor(y, p, method = "spearman")))
continuous_metrics <- do.call(rbind, lapply(split(continuous_oof, paste(continuous_oof$scheme, continuous_oof$model)), function(x) {
  cbind(data.frame(scheme = x$scheme[1], model = x$model[1], n = nrow(x)), continuous_metric(x$observed, x$predicted))
}))
write.csv(continuous_metrics, file.path(output_dir, "45_continuous_incidence_metrics.csv"), row.names = FALSE)

deployment_boot_continuous <- function(x, iterations = 2000L, seed = 1L) {
  resampling_unit <- if (x$scheme[1] == "LOYO") "year" else "location"
  set.seed(seed); clusters <- unique(x[[resampling_unit]]); vals <- matrix(NA_real_, iterations, 4)
  colnames(vals) <- c("mae", "rmse", "r2_oof", "spearman")
  for (b in seq_len(iterations)) {
    sampled <- sample(clusters, length(clusters), replace = TRUE)
    idx <- unlist(lapply(sampled, function(g) which(x[[resampling_unit]] == g)), use.names = FALSE)
    vals[b, ] <- unlist(continuous_metric(x$observed[idx], x$predicted[idx]))
  }
  point <- unlist(continuous_metric(x$observed, x$predicted))
  do.call(rbind, lapply(seq_along(point), function(j) data.frame(
    metric = names(point)[j], estimate = point[j], ci_low = quantile(vals[, j], .025, na.rm = TRUE),
    ci_high = quantile(vals[, j], .975, na.rm = TRUE), valid_bootstrap = sum(is.finite(vals[, j])),
    iterations = iterations, resampling_unit = resampling_unit)))
}
continuous_ci <- list()
for (key in unique(paste(continuous_oof$scheme, continuous_oof$model, sep = "|"))) {
  parts <- strsplit(key, "\\|")[[1]]; x <- continuous_oof[continuous_oof$scheme == parts[1] & continuous_oof$model == parts[2], ]
  z <- deployment_boot_continuous(x, 2000L, 20260811L + length(continuous_ci) * 101L)
  z$scheme <- parts[1]; z$model <- parts[2]; continuous_ci[[length(continuous_ci) + 1L]] <- z
}
continuous_ci <- do.call(rbind, continuous_ci)
write.csv(continuous_ci, file.path(output_dir, "46_continuous_incidence_cluster_bootstrap.csv"), row.names = FALSE)

message("Computing LOLO transportability and applicability domain")
main_pred <- read.csv(file.path(output_dir, "23_nested_oof_predictions.csv"), check.names = FALSE)
m1_lolo <- main_pred[main_pred$scheme == "LOLO" & main_pred$model == "M1_logistic" & main_pred$calibration == "raw", ]
app_rows <- list()
for (loc in unique(dat14$location)) {
  train <- dat14[dat14$location != loc, ]; test <- dat14[dat14$location == loc, ]
  scaler <- make_scaler(as.matrix(train[, primary_features]))
  xtr <- apply_scaler(as.matrix(train[, primary_features]), scaler)
  xte <- apply_scaler(as.matrix(test[, primary_features]), scaler)
  cv <- cov(xtr) + diag(1e-6, ncol(xtr)); inv <- solve(cv)
  md2 <- rowSums((xte %*% inv) * xte)
  nn <- apply(xte, 1, function(v) min(sqrt(rowSums((xtr - matrix(v, nrow(xtr), length(v), byrow = TRUE))^2))))
  mins <- apply(train[, primary_features], 2, min); maxs <- apply(train[, primary_features], 2, max)
  out_count <- rowSums(sweep(as.matrix(test[, primary_features]), 2, mins, "<") |
                         sweep(as.matrix(test[, primary_features]), 2, maxs, ">"))
  pp <- m1_lolo[m1_lolo$location == loc, c("study", "observed", "predicted")]
  z <- merge(test[, c("study", "year", "location", "site_year")], pp, by = "study")
  z$mahalanobis_sq <- md2[match(z$study, test$study)]
  z$nearest_neighbor_distance <- nn[match(z$study, test$study)]
  z$out_of_range_features <- out_count[match(z$study, test$study)]
  z$outside_domain <- z$mahalanobis_sq > qchisq(.95, df = length(primary_features)) | z$out_of_range_features > 0
  z$absolute_error <- abs(z$predicted - z$observed); z$squared_error <- (z$predicted - z$observed)^2
  app_rows[[length(app_rows) + 1L]] <- z
}
app_pred <- do.call(rbind, app_rows)
write.csv(app_pred, file.path(output_dir, "47_lolo_applicability_predictions.csv"), row.names = FALSE)

location_diag <- do.call(rbind, lapply(split(app_pred, app_pred$location), function(x) data.frame(
  location = x$location[1], n = nrow(x), events = sum(x$observed), prevalence = mean(x$observed),
  roc_auc = if (length(unique(x$observed)) == 2) auc_rank(x$observed, x$predicted) else NA_real_,
  brier = mean(x$squared_error), mae_probability = mean(x$absolute_error),
  mean_mahalanobis_sq = mean(x$mahalanobis_sq), max_mahalanobis_sq = max(x$mahalanobis_sq),
  mean_nn_distance = mean(x$nearest_neighbor_distance), outside_domain_rate = mean(x$outside_domain),
  mean_out_of_range_features = mean(x$out_of_range_features))))
write.csv(location_diag, file.path(output_dir, "48_location_transport_diagnostics.csv"), row.names = FALSE)

transport_cor <- do.call(rbind, lapply(c("mean_mahalanobis_sq", "mean_nn_distance", "outside_domain_rate", "n"), function(v) data.frame(
  predictor = v, outcome = "location_brier", n_locations = nrow(location_diag),
  spearman = suppressWarnings(cor(location_diag[[v]], location_diag$brier, method = "spearman")),
  p_value = suppressWarnings(cor.test(location_diag[[v]], location_diag$brier, method = "spearman", exact = FALSE)$p.value))))
write.csv(transport_cor, file.path(output_dir, "49_transport_correlations.csv"), row.names = FALSE)

domain_summary <- do.call(rbind, lapply(split(app_pred, app_pred$outside_domain), function(x) data.frame(
  outside_domain = x$outside_domain[1], n = nrow(x), events = sum(x$observed),
  brier = mean(x$squared_error), mae_probability = mean(x$absolute_error),
  roc_auc = if (length(unique(x$observed)) == 2) auc_rank(x$observed, x$predicted) else NA_real_)))
write.csv(domain_summary, file.path(output_dir, "50_applicability_domain_summary.csv"), row.names = FALSE)

support <- do.call(rbind, lapply(primary_features, function(v) data.frame(
  feature = v, min = min(dat14[[v]]), p025 = quantile(dat14[[v]], .025), median = median(dat14[[v]]),
  p975 = quantile(dat14[[v]], .975), max = max(dat14[[v]]))))
write.csv(support, file.path(output_dir, "50b_final_model_support_ranges.csv"), row.names = FALSE)

message("Running cost-loss scenario analysis")
cost_rows <- list(); cost_ci <- list(); ratios <- seq(.05, .95, .05)
for (scheme in c("LOYO", "LOLO")) {
  x <- main_pred[main_pred$scheme == scheme & main_pred$model == "M1_logistic" & main_pred$calibration == "raw", ]
  for (ratio in ratios) {
    action <- x$predicted >= ratio
    expense <- mean(ifelse(action, ratio, ifelse(x$observed == 1, 1, 0)))
    climatology <- min(ratio, mean(x$observed)); perfect <- mean(x$observed) * ratio
    value <- if (climatology > perfect) (climatology - expense) / (climatology - perfect) else NA_real_
    cost_rows[[length(cost_rows) + 1L]] <- data.frame(
      scheme = scheme, cost_loss_ratio = ratio, expected_expense = expense,
      always_treat_expense = ratio, never_treat_expense = mean(x$observed), perfect_expense = perfect,
      relative_economic_value = value, action_rate = mean(action),
      miss_rate = sum(!action & x$observed == 1) / sum(x$observed == 1),
      unnecessary_action_rate = sum(action & x$observed == 0) / max(sum(action), 1))
    resampling_unit <- if (scheme == "LOYO") "year" else "location"
    clusters <- unique(x[[resampling_unit]]); bootv <- rep(NA_real_, 2000L); set.seed(20260811L + round(ratio * 100) + ifelse(scheme == "LOLO", 1000L, 0L))
    for (b in seq_len(2000L)) {
      sampled <- sample(clusters, length(clusters), replace = TRUE)
      idx <- unlist(lapply(sampled, function(g) which(x[[resampling_unit]] == g)), use.names = FALSE)
      yb <- x$observed[idx]; pb <- x$predicted[idx]; ab <- pb >= ratio
      eb <- mean(ifelse(ab, ratio, ifelse(yb == 1, 1, 0)))
      cb <- min(ratio, mean(yb)); per <- mean(yb) * ratio
      if (cb > per) bootv[b] <- (cb - eb) / (cb - per)
    }
    cost_ci[[length(cost_ci) + 1L]] <- data.frame(
      scheme = scheme, cost_loss_ratio = ratio, estimate = value,
      ci_low = quantile(bootv, .025, na.rm = TRUE), ci_high = quantile(bootv, .975, na.rm = TRUE),
      valid_bootstrap = sum(is.finite(bootv)), iterations = 2000L,
      resampling_unit = resampling_unit)
  }
}
cost_rows <- do.call(rbind, cost_rows); cost_ci <- do.call(rbind, cost_ci)
write.csv(cost_rows, file.path(output_dir, "51_cost_loss_scenario.csv"), row.names = FALSE)
write.csv(cost_ci, file.path(output_dir, "52_cost_loss_cluster_bootstrap.csv"), row.names = FALSE)

message("Running outer-fold and cluster-bootstrap stability analyses")
diag_main <- read.csv(file.path(output_dir, "25_outer_fold_diagnostics.csv"), check.names = FALSE)
stability_rows <- list()
for (scheme in c("LOYO", "LOLO")) {
  folds <- grouped_outer(dat14, scheme)
  for (i in seq_along(folds)) {
    fold <- folds[[i]]; train <- dat14[fold$train, ]
    m1 <- fit_binary_features(train, primary_features)
    if (m1$type == "glm") co <- coef(m1$fit) else co <- c("(Intercept)" = m1$fit$intercept, m1$fit$coefficients)
    stability_rows[[length(stability_rows) + 1L]] <- data.frame(
      scheme = scheme, outer_group = fold$group, model = "M1_logistic", term = names(co), estimate = as.numeric(co),
      selected_config = m1$type, stringsAsFactors = FALSE)
    d2 <- diag_main[diag_main$scheme == scheme & diag_main$outer_group == fold$group & diag_main$model == "M2_elastic_net", ]
    alpha <- as.numeric(sub(".*alpha=([0-9.]+);.*", "\\1", d2$selected_config))
    lambda <- as.numeric(sub(".*lambda=([0-9.]+).*", "\\1", d2$selected_config))
    m2 <- fit_elastic_final(train, data.frame(alpha = alpha, lambda = lambda))
    co2 <- c("(Intercept)" = m2$fit$intercept, m2$fit$coefficients)
    stability_rows[[length(stability_rows) + 1L]] <- data.frame(
      scheme = scheme, outer_group = fold$group, model = "M2_elastic_net", term = names(co2), estimate = as.numeric(co2),
      selected_config = d2$selected_config, stringsAsFactors = FALSE)
    d3 <- diag_main[diag_main$scheme == scheme & diag_main$outer_group == fold$group & diag_main$model == "M3_random_forest", ]
    mtry <- as.integer(sub(".*mtry=([0-9]+);.*", "\\1", d3$selected_config))
    nodesize <- as.integer(sub(".*nodesize=([0-9]+);.*", "\\1", d3$selected_config))
    m3 <- fit_rf_final(train, data.frame(mtry = mtry, nodesize = nodesize, ntree = 500L), 20280000L + i)
    imp <- importance(m3$fit)[, "MeanDecreaseGini"]
    stability_rows[[length(stability_rows) + 1L]] <- data.frame(
      scheme = scheme, outer_group = fold$group, model = "M3_random_forest", term = names(imp), estimate = as.numeric(imp),
      selected_config = d3$selected_config, stringsAsFactors = FALSE)
  }
}
outer_stability <- do.call(rbind, stability_rows)
write.csv(outer_stability, file.path(output_dir, "53_outer_model_stability.csv"), row.names = FALSE)

set.seed(20260811L); clusters <- unique(dat14$site_year); boot_coef <- matrix(NA_real_, 2000L, 4)
colnames(boot_coef) <- c("(Intercept)", primary_features); fallback <- logical(2000L)
for (b in seq_len(2000L)) {
  sampled <- sample(clusters, length(clusters), replace = TRUE)
  idx <- unlist(lapply(sampled, function(g) which(dat14$site_year == g)), use.names = FALSE)
  train <- dat14[idx, ]
  fit <- fit_binary_features(train, primary_features)
  fallback[b] <- fit$type != "glm"
  co <- if (fit$type == "glm") coef(fit$fit) else c(fit$fit$intercept, fit$fit$coefficients)
  boot_coef[b, ] <- co
}
coef_summary <- do.call(rbind, lapply(seq_len(ncol(boot_coef)), function(j) data.frame(
  model = "M1_logistic", component = "cluster_bootstrap_coefficient", term = colnames(boot_coef)[j],
  estimate = median(boot_coef[, j], na.rm = TRUE), lower = quantile(boot_coef[, j], .025, na.rm = TRUE),
  upper = quantile(boot_coef[, j], .975, na.rm = TRUE),
  sign_consistency = max(mean(boot_coef[, j] >= 0, na.rm = TRUE), mean(boot_coef[, j] <= 0, na.rm = TRUE)),
  n = sum(is.finite(boot_coef[, j])), detail = sprintf("fallback_rate=%.4f", mean(fallback)))))

outer_summary <- do.call(rbind, lapply(split(outer_stability, paste(outer_stability$scheme, outer_stability$model, outer_stability$term)), function(x) data.frame(
  model = x$model[1], component = paste0(x$scheme[1], "_outer_fold"), term = x$term[1],
  estimate = median(x$estimate), lower = quantile(x$estimate, .025), upper = quantile(x$estimate, .975),
  sign_consistency = max(mean(x$estimate >= 0), mean(x$estimate <= 0)), n = nrow(x), detail = "outer-fold distribution")))

diagnostic_summary <- do.call(rbind, lapply(split(diag_main, paste(diag_main$scheme, diag_main$model)), function(x) data.frame(
  model = x$model[1], component = paste0(x$scheme[1], "_threshold_calibration"), term = c("threshold_raw", "calibration_slope"),
  estimate = c(median(x$threshold_raw), median(x$calibration_slope)),
  lower = c(quantile(x$threshold_raw, .025), quantile(x$calibration_slope, .025)),
  upper = c(quantile(x$threshold_raw, .975), quantile(x$calibration_slope, .975)),
  sign_consistency = NA_real_, n = nrow(x), detail = "outer-fold distribution")))
stability_summary <- rbind(coef_summary, outer_summary, diagnostic_summary)
write.csv(stability_summary, file.path(output_dir, "54_stability_summary.csv"), row.names = FALSE)

location_metrics <- read.csv(file.path(output_dir, "28_lolo_location_metrics.csv"), check.names = FALSE)
macro_rows <- list()
for (model in unique(location_metrics$model)) for (calibration in unique(location_metrics$calibration)) {
  x <- location_metrics[location_metrics$model == model & location_metrics$calibration == calibration, ]
  for (metric in c("roc_auc", "pr_auc", "brier", "log_loss", "sensitivity", "specificity")) {
    good <- is.finite(x[[metric]])
    macro_rows[[length(macro_rows) + 1L]] <- data.frame(
      model = model, calibration = calibration, metric = metric,
      macro_mean = if (any(good)) mean(x[[metric]][good]) else NA_real_,
      macro_median = if (any(good)) median(x[[metric]][good]) else NA_real_,
      locations_available = sum(good), locations_total = nrow(x))
  }
}
macro <- do.call(rbind, macro_rows)
write.csv(macro, file.path(output_dir, "55_lolo_macro_metrics.csv"), row.names = FALSE)

checks <- data.frame(
  check = c("sensitivity_strata", "patos_oof_rows", "continuous_oof_per_scheme_model",
            "continuous_prob_range", "applicability_rows", "transport_locations", "cost_loss_rows",
            "cost_loss_bootstrap", "outer_stability_models", "m1_bootstrap_coefficients",
            "lolo_macro_locations"),
  expected = c("7", "103", "143", "[0,1]", "143", "11", "38", "2000", "3", "2000", "11"),
  observed = c(length(unique(paste(sensitivity_predictions$analysis, sensitivity_predictions$scheme))),
               sum(sensitivity_predictions$analysis == "patos_internal_loyo"),
               paste(sort(unique(as.integer(table(paste(continuous_oof$scheme, continuous_oof$model))))), collapse = ","),
               sprintf("[%.6f,%.6f]", min(continuous_oof$predicted), max(continuous_oof$predicted)),
               nrow(app_pred), nrow(location_diag), nrow(cost_rows), min(cost_ci$valid_bootstrap),
               length(unique(outer_stability$model)), nrow(boot_coef),
               min(macro$locations_total)),
  pass = c(length(unique(paste(sensitivity_predictions$analysis, sensitivity_predictions$scheme))) == 7L,
           sum(sensitivity_predictions$analysis == "patos_internal_loyo") == 103L,
           all(table(paste(continuous_oof$scheme, continuous_oof$model)) == 143L),
           min(continuous_oof$predicted) >= 0 && max(continuous_oof$predicted) <= 1,
           nrow(app_pred) == 143L, nrow(location_diag) == 11L, nrow(cost_rows) == 38L,
           min(cost_ci$valid_bootstrap) >= 1900L, length(unique(outer_stability$model)) == 3L,
           nrow(boot_coef) == 2000L, min(macro$locations_total) == 11L)
)
write.csv(checks, file.path(output_dir, "56_extension_validation.csv"), row.names = FALSE)
if (!all(checks$pass)) { print(checks[!checks$pass, ]); stop("Extension validation failed") }
message("Extension analysis completed")
