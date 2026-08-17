options(stringsAsFactors = FALSE, warn = 1)

suppressPackageStartupMessages({
  library(randomForest)
})

set.seed(20260810)

input_dir <- "data/raw"
output_dir <- "results/main"
figure_dir <- file.path(output_dir, "figures")
model_dir <- file.path(output_dir, "models")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

disease_path <- file.path(input_dir, "01_disease_field_studies.csv")
weather_path <- file.path(input_dir, "02_daily_weather.csv")
disease <- read.csv(disease_path, check.names = FALSE)
weather <- read.csv(weather_path, check.names = FALSE)

clip_prob <- function(p, eps = 1e-6) pmin(pmax(as.numeric(p), eps), 1 - eps)
inv_logit <- function(x) 1 / (1 + exp(-pmin(pmax(x, -35), 35)))
logit <- function(p) qlogis(clip_prob(p))

auc_rank <- function(y, p) {
  y <- as.integer(y)
  if (length(unique(y)) < 2L) return(NA_real_)
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  r <- rank(p, ties.method = "average")
  (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

average_precision <- function(y, p) {
  y <- as.integer(y)
  if (sum(y == 1L) == 0L) return(NA_real_)
  ord <- order(p, decreasing = TRUE)
  yy <- y[ord]
  precision <- cumsum(yy) / seq_along(yy)
  mean(precision[yy == 1L])
}

probability_metrics <- function(y, p, predicted_class = NULL) {
  y <- as.integer(y); p <- clip_prob(p)
  if (is.null(predicted_class)) predicted_class <- as.integer(p >= 0.5)
  predicted_class <- as.integer(predicted_class)
  tp <- sum(predicted_class == 1L & y == 1L)
  tn <- sum(predicted_class == 0L & y == 0L)
  fp <- sum(predicted_class == 1L & y == 0L)
  fn <- sum(predicted_class == 0L & y == 1L)
  cal_intercept <- cal_slope <- NA_real_
  if (length(unique(y)) == 2L && sd(logit(p)) > 1e-8) {
    fit_i <- try(suppressWarnings(glm(y ~ 1, offset = logit(p), family = binomial())), silent = TRUE)
    fit_s <- try(suppressWarnings(glm(y ~ logit(p), family = binomial())), silent = TRUE)
    if (!inherits(fit_i, "try-error") && is.finite(coef(fit_i)[1])) cal_intercept <- coef(fit_i)[1]
    if (!inherits(fit_s, "try-error") && length(coef(fit_s)) >= 2L && is.finite(coef(fit_s)[2])) cal_slope <- coef(fit_s)[2]
  }
  data.frame(
    n = length(y), events = sum(y), prevalence = mean(y),
    roc_auc = auc_rank(y, p), pr_auc = average_precision(y, p),
    brier = mean((p - y)^2),
    log_loss = -mean(y * log(p) + (1 - y) * log(1 - p)),
    accuracy = mean(predicted_class == y),
    sensitivity = ifelse(tp + fn > 0, tp / (tp + fn), NA_real_),
    specificity = ifelse(tn + fp > 0, tn / (tn + fp), NA_real_),
    ppv = ifelse(tp + fp > 0, tp / (tp + fp), NA_real_),
    npv = ifelse(tn + fn > 0, tn / (tn + fn), NA_real_),
    calibration_intercept = cal_intercept,
    calibration_slope = cal_slope
  )
}

choose_threshold <- function(y, p, target_sensitivity = 0.85) {
  y <- as.integer(y); p <- clip_prob(p)
  grid <- sort(unique(c(seq(0.01, 0.99, by = 0.01), p)))
  stats <- lapply(grid, function(th) {
    cls <- as.integer(p >= th)
    sens <- ifelse(sum(y == 1L) > 0, mean(cls[y == 1L] == 1L), NA_real_)
    spec <- ifelse(sum(y == 0L) > 0, mean(cls[y == 0L] == 0L), NA_real_)
    c(threshold = th, sensitivity = sens, specificity = spec, youden = sens + spec - 1)
  })
  stats <- as.data.frame(do.call(rbind, stats))
  eligible <- stats[is.finite(stats$sensitivity) & stats$sensitivity >= target_sensitivity, ]
  if (nrow(eligible) > 0L) {
    best <- eligible[order(-eligible$specificity, -eligible$threshold), ][1, ]
    rule <- "sensitivity>=0.85_then_max_specificity"
  } else {
    best <- stats[order(-stats$youden, -stats$threshold), ][1, ]
    rule <- "youden_fallback"
  }
  list(threshold = best$threshold, sensitivity = best$sensitivity,
       specificity = best$specificity, rule = rule)
}

fit_calibrator <- function(y, p) {
  lp <- logit(p)
  fit <- try(suppressWarnings(glm(y ~ lp, family = binomial())), silent = TRUE)
  if (inherits(fit, "try-error") || !isTRUE(fit$converged) ||
      length(coef(fit)) < 2L || any(!is.finite(coef(fit)))) {
    return(c(intercept = 0, slope = 1, fallback = 1))
  }
  c(intercept = unname(coef(fit)[1]), slope = unname(coef(fit)[2]), fallback = 0)
}

apply_calibrator <- function(p, calibration) {
  clip_prob(inv_logit(calibration["intercept"] + calibration["slope"] * logit(p)))
}

make_scaler <- function(x) {
  center <- colMeans(x)
  scale <- apply(x, 2, sd)
  scale[!is.finite(scale) | scale < 1e-10] <- 1
  list(center = center, scale = scale)
}

apply_scaler <- function(x, scaler) {
  x <- sweep(x, 2, scaler$center, "-")
  sweep(x, 2, scaler$scale, "/")
}

soft_threshold <- function(z, gamma) sign(z) * pmax(abs(z) - gamma, 0)

fit_elastic_logit <- function(x, y, alpha, lambda, max_iter = 6000L, tol = 1e-8) {
  x <- as.matrix(x); y <- as.numeric(y); n <- nrow(x); p <- ncol(x)
  beta0 <- qlogis(pmin(pmax(mean(y), 1e-4), 1 - 1e-4))
  beta <- rep(0, p)
  augmented <- cbind(1, x)
  lipschitz <- max(eigen(crossprod(augmented) / (4 * n), symmetric = TRUE,
                           only.values = TRUE)$values) + lambda * (1 - alpha)
  step <- 0.95 / max(lipschitz, 1e-6)
  converged <- FALSE
  for (iter in seq_len(max_iter)) {
    eta <- beta0 + drop(x %*% beta)
    prob <- inv_logit(eta)
    residual <- prob - y
    next_beta0 <- beta0 - step * mean(residual)
    gradient_beta <- drop(crossprod(x, residual)) / n + lambda * (1 - alpha) * beta
    next_beta <- soft_threshold(beta - step * gradient_beta, step * lambda * alpha)
    delta <- max(abs(c(next_beta0 - beta0, next_beta - beta)))
    beta0 <- next_beta0; beta <- next_beta
    if (delta < tol) { converged <- TRUE; break }
  }
  list(intercept = beta0, coefficients = beta, alpha = alpha, lambda = lambda,
       converged = converged, iterations = iter)
}

predict_elastic_logit <- function(fit, x) {
  clip_prob(inv_logit(fit$intercept + drop(as.matrix(x) %*% fit$coefficients)))
}

make_group_folds <- function(cluster, y, k = 5L, seed = 1L) {
  cluster <- as.character(cluster); y <- as.integer(y)
  groups <- unique(cluster)
  event_rate <- sapply(groups, function(g) mean(y[cluster == g]))
  size <- sapply(groups, function(g) sum(cluster == g))
  strata <- ifelse(event_rate == 0, "none", ifelse(event_rate == 1, "all", "mixed"))
  assignment <- setNames(rep(NA_integer_, length(groups)), groups)
  set.seed(seed)
  for (s in unique(strata)) {
    gs <- groups[strata == s]
    gs <- sample(gs, length(gs))
    gs <- gs[order(size[gs], decreasing = TRUE)]
    fold_load <- rep(0, k)
    for (g in gs) {
      candidate <- which(fold_load == min(fold_load))[1]
      assignment[g] <- candidate
      fold_load[candidate] <- fold_load[candidate] + size[g]
    }
  }
  as.integer(assignment[cluster])
}

fit_main_model <- function(train_x, train_y) {
  scaler <- make_scaler(train_x)
  z <- apply_scaler(train_x, scaler)
  dat <- data.frame(y = train_y, z, check.names = FALSE)
  warning_messages <- character()
  fit <- withCallingHandlers(
    try(glm(y ~ ., data = dat, family = binomial()), silent = TRUE),
    warning = function(w) {
      warning_messages <<- c(warning_messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  unstable <- inherits(fit, "try-error") || !isTRUE(fit$converged) ||
    any(!is.finite(coef(fit))) || max(abs(coef(fit)), na.rm = TRUE) > 20
  if (unstable) {
    ridge <- fit_elastic_logit(z, train_y, alpha = 0, lambda = 1e-4)
    return(list(type = "ridge_fallback", fit = ridge, scaler = scaler,
                warnings = paste(unique(warning_messages), collapse = " | ")))
  }
  list(type = "glm", fit = fit, scaler = scaler,
       warnings = paste(unique(warning_messages), collapse = " | "))
}

predict_main_model <- function(object, new_x) {
  z <- apply_scaler(new_x, object$scaler)
  if (object$type == "glm") {
    clip_prob(predict(object$fit, newdata = data.frame(z, check.names = FALSE), type = "response"))
  } else {
    predict_elastic_logit(object$fit, z)
  }
}

prepare_data <- function(window_days = 14L, outcome_threshold = 20) {
  disease$heading_date <- as.Date(disease$heading, format = "%d-%m-%Y")
  weather$weather_date <- as.Date(weather$YYYYMMDD)
  joined <- merge(weather, disease[, c("study", "heading_date")], by = "study",
                  all.x = TRUE, sort = FALSE)
  joined$relative_day <- as.integer(joined$weather_date - joined$heading_date)
  selected <- joined[joined$relative_day >= -window_days & joined$relative_day <= -1, ]
  if (!all(table(selected$study) == window_days)) stop("")
  parts <- split(selected, selected$study)
  feature_rows <- lapply(parts, function(x) data.frame(
    study = x$study[1],
    rh_mean = mean(x$RH2M),
    tmin_mean = mean(x$T2M_MIN),
    rain_sum = sum(x$PRECTOTCORR),
    rain_days = sum(x$PRECTOTCORR > 0),
    rh90_days = sum(x$RH2M >= 90),
    tmean_mean = mean(x$T2M),
    dew_mean = mean(x$T2MDEW),
    diurnal_range_mean = mean(x$T2M_MAX - x$T2M_MIN)
  ))
  features <- do.call(rbind, feature_rows)
  rownames(features) <- NULL
  dat <- merge(disease, features, by = "study", all.x = TRUE, sort = FALSE)
  dat <- dat[order(dat$study), ]
  dat$outbreak <- as.integer(dat$inc_mean >= outcome_threshold)
  dat$site_year <- paste(dat$location, dat$year, sep = "|")
  dat$window_days <- window_days
  dat$outcome_threshold <- outcome_threshold
  dat
}

primary_features <- c("rh_mean", "tmin_mean", "rain_sum")
secondary_features <- c(primary_features, "rain_days", "rh90_days",
                        "tmean_mean", "dew_mean", "diurnal_range_mean")
comparison_features <- primary_features

inner_predictions_main <- function(train, inner_fold) {
  pred <- rep(NA_real_, nrow(train)); methods <- character()
  for (f in sort(unique(inner_fold))) {
    idx_test <- which(inner_fold == f); idx_train <- which(inner_fold != f)
    object <- fit_main_model(as.matrix(train[idx_train, primary_features]), train$outbreak[idx_train])
    pred[idx_test] <- predict_main_model(object, as.matrix(train[idx_test, primary_features]))
    methods <- c(methods, object$type)
  }
  list(prediction = pred, method = paste(sort(unique(methods)), collapse = "+"))
}

select_elastic_config <- function(train, inner_fold, seed) {
  alpha_grid <- c(0, 0.5, 1)
  lambda_grid <- c(0.001, 0.003, 0.01, 0.03, 0.1, 0.3)
  configs <- expand.grid(alpha = alpha_grid, lambda = lambda_grid)
  results <- vector("list", nrow(configs)); predictions <- vector("list", nrow(configs))
  for (i in seq_len(nrow(configs))) {
    pred <- rep(NA_real_, nrow(train))
    for (f in sort(unique(inner_fold))) {
      idx_test <- which(inner_fold == f); idx_train <- which(inner_fold != f)
      scaler <- make_scaler(as.matrix(train[idx_train, comparison_features]))
      x_train <- apply_scaler(as.matrix(train[idx_train, comparison_features]), scaler)
      x_test <- apply_scaler(as.matrix(train[idx_test, comparison_features]), scaler)
      fit <- fit_elastic_logit(x_train, train$outbreak[idx_train],
                               alpha = configs$alpha[i], lambda = configs$lambda[i])
      pred[idx_test] <- predict_elastic_logit(fit, x_test)
    }
    results[[i]] <- data.frame(alpha = configs$alpha[i], lambda = configs$lambda[i],
                               brier = mean((pred - train$outbreak)^2),
                               roc_auc = auc_rank(train$outbreak, pred))
    predictions[[i]] <- pred
  }
  table <- do.call(rbind, results)
  best <- order(table$brier, -table$roc_auc, -table$lambda)[1]
  list(config = table[best, ], inner_prediction = predictions[[best]], tuning = table)
}

fit_elastic_final <- function(train, config) {
  scaler <- make_scaler(as.matrix(train[, comparison_features]))
  x <- apply_scaler(as.matrix(train[, comparison_features]), scaler)
  fit <- fit_elastic_logit(x, train$outbreak, config$alpha, config$lambda)
  list(fit = fit, scaler = scaler, features = comparison_features)
}

predict_elastic_final <- function(object, newdata) {
  x <- apply_scaler(as.matrix(newdata[, object$features]), object$scaler)
  predict_elastic_logit(object$fit, x)
}

select_rf_config <- function(train, inner_fold, seed) {
  mtry_grid <- if (length(comparison_features) == 3L) c(1L, 2L, 3L) else c(2L, 4L, 8L)
  configs <- expand.grid(mtry = mtry_grid, nodesize = c(1L, 5L), ntree = 500L)
  results <- vector("list", nrow(configs)); predictions <- vector("list", nrow(configs))
  for (i in seq_len(nrow(configs))) {
    pred <- rep(NA_real_, nrow(train))
    for (f in sort(unique(inner_fold))) {
      idx_test <- which(inner_fold == f); idx_train <- which(inner_fold != f)
      scaler <- make_scaler(as.matrix(train[idx_train, comparison_features]))
      x_train <- apply_scaler(as.matrix(train[idx_train, comparison_features]), scaler)
      x_test <- apply_scaler(as.matrix(train[idx_test, comparison_features]), scaler)
      set.seed(seed + i * 100 + f)
      fit <- randomForest(x = x_train, y = factor(train$outbreak[idx_train], levels = c(0, 1)),
                          mtry = configs$mtry[i], nodesize = configs$nodesize[i],
                          ntree = configs$ntree[i])
      pred[idx_test] <- predict(fit, x_test, type = "prob")[, "1"]
    }
    results[[i]] <- data.frame(mtry = configs$mtry[i], nodesize = configs$nodesize[i],
                               ntree = configs$ntree[i],
                               brier = mean((pred - train$outbreak)^2),
                               roc_auc = auc_rank(train$outbreak, pred))
    predictions[[i]] <- pred
  }
  table <- do.call(rbind, results)
  best <- order(table$brier, -table$roc_auc, table$nodesize)[1]
  list(config = table[best, ], inner_prediction = predictions[[best]], tuning = table)
}

fit_rf_final <- function(train, config, seed) {
  scaler <- make_scaler(as.matrix(train[, comparison_features]))
  x <- apply_scaler(as.matrix(train[, comparison_features]), scaler)
  set.seed(seed)
  fit <- randomForest(x = x, y = factor(train$outbreak, levels = c(0, 1)),
                      mtry = config$mtry, nodesize = config$nodesize,
                      ntree = config$ntree, importance = TRUE)
  list(fit = fit, scaler = scaler, features = comparison_features)
}

predict_rf_final <- function(object, newdata) {
  x <- apply_scaler(as.matrix(newdata[, object$features]), object$scaler)
  clip_prob(predict(object$fit, x, type = "prob")[, "1"])
}

append_prediction_rows <- function(test, scheme, outer_group, model, raw_p, cal_p,
                                   raw_threshold, cal_threshold, raw_rule, cal_rule) {
  rbind(
    data.frame(study = test$study, year = test$year, location = test$location,
               site_year = test$site_year, scheme = scheme, outer_group = outer_group,
               model = model, calibration = "raw", observed = test$outbreak,
               predicted = raw_p, threshold = raw_threshold,
               predicted_class = as.integer(raw_p >= raw_threshold), threshold_rule = raw_rule),
    data.frame(study = test$study, year = test$year, location = test$location,
               site_year = test$site_year, scheme = scheme, outer_group = outer_group,
               model = model, calibration = "nested_recalibrated", observed = test$outbreak,
               predicted = cal_p, threshold = cal_threshold,
               predicted_class = as.integer(cal_p >= cal_threshold), threshold_rule = cal_rule)
  )
}

run_nested_scheme <- function(dat, scheme = c("LOYO", "LOLO"), seed = 20260810L,
                              include_complex = TRUE) {
  scheme <- match.arg(scheme)
  group_variable <- if (scheme == "LOYO") "year" else "location"
  outer_groups <- unique(dat[[group_variable]])
  predictions <- list(); diagnostics <- list(); tuning_rows <- list(); row_id <- 1L
  for (outer_index in seq_along(outer_groups)) {
    outer_group <- outer_groups[outer_index]
    test_index <- which(dat[[group_variable]] == outer_group)
    train_index <- which(dat[[group_variable]] != outer_group)
    train <- dat[train_index, ]; test <- dat[test_index, ]
    inner_fold <- make_group_folds(train$site_year, train$outbreak, k = 5L,
                                   seed = seed + outer_index * 17L)

    prevalence <- mean(train$outbreak)
    raw_p0 <- rep(prevalence, nrow(test))
    predictions[[row_id]] <- append_prediction_rows(
      test, scheme, as.character(outer_group), "M0_prevalence", raw_p0, raw_p0,
      0.5, 0.5, "fixed_0.5", "fixed_0.5")
    row_id <- row_id + 1L

    inner_m1 <- inner_predictions_main(train, inner_fold)
    cal_m1 <- fit_calibrator(train$outbreak, inner_m1$prediction)
    inner_m1_cal <- apply_calibrator(inner_m1$prediction, cal_m1)
    threshold_m1_raw <- choose_threshold(train$outbreak, inner_m1$prediction)
    threshold_m1_cal <- choose_threshold(train$outbreak, inner_m1_cal)
    final_m1 <- fit_main_model(as.matrix(train[, primary_features]), train$outbreak)
    raw_m1 <- predict_main_model(final_m1, as.matrix(test[, primary_features]))
    cal_pred_m1 <- apply_calibrator(raw_m1, cal_m1)
    predictions[[row_id]] <- append_prediction_rows(
      test, scheme, as.character(outer_group), "M1_logistic", raw_m1, cal_pred_m1,
      threshold_m1_raw$threshold, threshold_m1_cal$threshold,
      threshold_m1_raw$rule, threshold_m1_cal$rule)
    row_id <- row_id + 1L
    diagnostics[[length(diagnostics) + 1L]] <- data.frame(
      scheme = scheme, outer_group = as.character(outer_group), model = "M1_logistic",
      n_train = nrow(train), n_test = nrow(test), train_events = sum(train$outbreak),
      test_events = sum(test$outbreak), selected_config = final_m1$type,
      threshold_raw = threshold_m1_raw$threshold,
      threshold_recalibrated = threshold_m1_cal$threshold,
      calibration_intercept = cal_m1["intercept"], calibration_slope = cal_m1["slope"],
      inner_brier = mean((inner_m1$prediction - train$outbreak)^2),
      inner_auc = auc_rank(train$outbreak, inner_m1$prediction), stringsAsFactors = FALSE)

    if (include_complex) {
      elastic <- select_elastic_config(train, inner_fold, seed + outer_index * 101L)
      cal_m2 <- fit_calibrator(train$outbreak, elastic$inner_prediction)
      inner_m2_cal <- apply_calibrator(elastic$inner_prediction, cal_m2)
      threshold_m2_raw <- choose_threshold(train$outbreak, elastic$inner_prediction)
      threshold_m2_cal <- choose_threshold(train$outbreak, inner_m2_cal)
      final_m2 <- fit_elastic_final(train, elastic$config)
      raw_m2 <- predict_elastic_final(final_m2, test)
      cal_pred_m2 <- apply_calibrator(raw_m2, cal_m2)
      predictions[[row_id]] <- append_prediction_rows(
        test, scheme, as.character(outer_group), "M2_elastic_net", raw_m2, cal_pred_m2,
        threshold_m2_raw$threshold, threshold_m2_cal$threshold,
        threshold_m2_raw$rule, threshold_m2_cal$rule)
      row_id <- row_id + 1L
      diagnostics[[length(diagnostics) + 1L]] <- data.frame(
        scheme = scheme, outer_group = as.character(outer_group), model = "M2_elastic_net",
        n_train = nrow(train), n_test = nrow(test), train_events = sum(train$outbreak),
        test_events = sum(test$outbreak),
        selected_config = sprintf("alpha=%.3f;lambda=%.4f", elastic$config$alpha, elastic$config$lambda),
        threshold_raw = threshold_m2_raw$threshold,
        threshold_recalibrated = threshold_m2_cal$threshold,
        calibration_intercept = cal_m2["intercept"], calibration_slope = cal_m2["slope"],
        inner_brier = mean((elastic$inner_prediction - train$outbreak)^2),
        inner_auc = auc_rank(train$outbreak, elastic$inner_prediction), stringsAsFactors = FALSE)
      tune <- elastic$tuning
      tune$scheme <- scheme; tune$outer_group <- as.character(outer_group); tune$model <- "M2_elastic_net"
      tune$mtry <- NA_integer_; tune$nodesize <- NA_integer_; tune$ntree <- NA_integer_
      tune <- tune[, c("scheme", "outer_group", "model", "alpha", "lambda", "mtry",
                       "nodesize", "ntree", "brier", "roc_auc")]
      tuning_rows[[length(tuning_rows) + 1L]] <- tune

      rf <- select_rf_config(train, inner_fold, seed + outer_index * 1009L)
      cal_m3 <- fit_calibrator(train$outbreak, rf$inner_prediction)
      inner_m3_cal <- apply_calibrator(rf$inner_prediction, cal_m3)
      threshold_m3_raw <- choose_threshold(train$outbreak, rf$inner_prediction)
      threshold_m3_cal <- choose_threshold(train$outbreak, inner_m3_cal)
      final_m3 <- fit_rf_final(train, rf$config, seed + outer_index * 10007L)
      raw_m3 <- predict_rf_final(final_m3, test)
      cal_pred_m3 <- apply_calibrator(raw_m3, cal_m3)
      predictions[[row_id]] <- append_prediction_rows(
        test, scheme, as.character(outer_group), "M3_random_forest", raw_m3, cal_pred_m3,
        threshold_m3_raw$threshold, threshold_m3_cal$threshold,
        threshold_m3_raw$rule, threshold_m3_cal$rule)
      row_id <- row_id + 1L
      diagnostics[[length(diagnostics) + 1L]] <- data.frame(
        scheme = scheme, outer_group = as.character(outer_group), model = "M3_random_forest",
        n_train = nrow(train), n_test = nrow(test), train_events = sum(train$outbreak),
        test_events = sum(test$outbreak),
        selected_config = sprintf("mtry=%d;nodesize=%d;ntree=%d", rf$config$mtry,
                                  rf$config$nodesize, rf$config$ntree),
        threshold_raw = threshold_m3_raw$threshold,
        threshold_recalibrated = threshold_m3_cal$threshold,
        calibration_intercept = cal_m3["intercept"], calibration_slope = cal_m3["slope"],
        inner_brier = mean((rf$inner_prediction - train$outbreak)^2),
        inner_auc = auc_rank(train$outbreak, rf$inner_prediction), stringsAsFactors = FALSE)
      tune <- rf$tuning
      tune$scheme <- scheme; tune$outer_group <- as.character(outer_group); tune$model <- "M3_random_forest"
      tune$alpha <- NA_real_; tune$lambda <- NA_real_
      tune <- tune[, c("scheme", "outer_group", "model", "alpha", "lambda", "mtry",
                       "nodesize", "ntree", "brier", "roc_auc")]
      tuning_rows[[length(tuning_rows) + 1L]] <- tune
    }
  }
  list(predictions = do.call(rbind, predictions), diagnostics = do.call(rbind, diagnostics),
       tuning = if (length(tuning_rows)) do.call(rbind, tuning_rows) else data.frame())
}

summarize_predictions <- function(predictions) {
  keys <- unique(predictions[, c("scheme", "model", "calibration")])
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    key <- keys[i, ]
    x <- predictions[predictions$scheme == key$scheme & predictions$model == key$model &
                       predictions$calibration == key$calibration, ]
    cbind(key, probability_metrics(x$observed, x$predicted, x$predicted_class))
  })
  do.call(rbind, rows)
}

deployment_bootstrap_ci <- function(predictions, iterations = 2000L, seed = 20260810L) {
  keys <- unique(predictions[, c("scheme", "model", "calibration")])
  output <- list()
  for (i in seq_len(nrow(keys))) {
    key <- keys[i, ]
    x <- predictions[predictions$scheme == key$scheme & predictions$model == key$model &
                       predictions$calibration == key$calibration, ]
    resampling_unit <- if (key$scheme == "LOYO") "year" else "location"
    clusters <- unique(x[[resampling_unit]])
    boot <- matrix(NA_real_, nrow = iterations, ncol = 6,
                   dimnames = list(NULL, c("roc_auc", "pr_auc", "brier", "log_loss", "sensitivity", "specificity")))
    set.seed(seed + i * 1000L)
    for (b in seq_len(iterations)) {
      sampled <- sample(clusters, length(clusters), replace = TRUE)
      idx <- unlist(lapply(sampled, function(cl) which(x[[resampling_unit]] == cl)), use.names = FALSE)
      m <- probability_metrics(x$observed[idx], x$predicted[idx], x$predicted_class[idx])
      boot[b, ] <- as.numeric(m[1, colnames(boot)])
    }
    point <- probability_metrics(x$observed, x$predicted, x$predicted_class)
    for (metric in colnames(boot)) {
      values <- boot[, metric]
      output[[length(output) + 1L]] <- data.frame(
        scheme = key$scheme, model = key$model, calibration = key$calibration,
        metric = metric, estimate = point[[metric]],
        ci_low = unname(quantile(values, 0.025, na.rm = TRUE)),
        ci_high = unname(quantile(values, 0.975, na.rm = TRUE)),
        valid_bootstrap = sum(is.finite(values)), iterations = iterations,
        resampling_unit = resampling_unit)
    }
  }
  do.call(rbind, output)
}

paired_bootstrap_differences <- function(predictions, iterations = 2000L, seed = 20260811L) {
  comparisons <- list(c("M2_elastic_net", "M1_logistic"),
                      c("M3_random_forest", "M1_logistic"))
  output <- list()
  for (scheme in unique(predictions$scheme)) for (calibration in unique(predictions$calibration)) {
    subset_sc <- predictions[predictions$scheme == scheme & predictions$calibration == calibration, ]
    for (pair in comparisons) {
      candidate <- subset_sc[subset_sc$model == pair[1], ]
      reference <- subset_sc[subset_sc$model == pair[2], ]
      candidate <- candidate[order(candidate$study), ]; reference <- reference[order(reference$study), ]
      stopifnot(identical(candidate$study, reference$study), identical(candidate$observed, reference$observed))
      resampling_unit <- if (scheme == "LOYO") "year" else "location"
      clusters <- unique(candidate[[resampling_unit]])
      boot_auc <- boot_brier <- rep(NA_real_, iterations)
      set.seed(seed + length(output) * 1000L)
      for (b in seq_len(iterations)) {
        sampled <- sample(clusters, length(clusters), replace = TRUE)
        idx <- unlist(lapply(sampled, function(cl) which(candidate[[resampling_unit]] == cl)), use.names = FALSE)
        boot_auc[b] <- auc_rank(candidate$observed[idx], candidate$predicted[idx]) -
          auc_rank(reference$observed[idx], reference$predicted[idx])
        boot_brier[b] <- mean((candidate$predicted[idx] - candidate$observed[idx])^2) -
          mean((reference$predicted[idx] - reference$observed[idx])^2)
      }
      point_auc <- auc_rank(candidate$observed, candidate$predicted) - auc_rank(reference$observed, reference$predicted)
      point_brier <- mean((candidate$predicted - candidate$observed)^2) -
        mean((reference$predicted - reference$observed)^2)
      output[[length(output) + 1L]] <- data.frame(
        scheme = scheme, calibration = calibration, candidate = pair[1], reference = pair[2],
        metric = "roc_auc_difference", estimate = point_auc,
        ci_low = quantile(boot_auc, 0.025, na.rm = TRUE), ci_high = quantile(boot_auc, 0.975, na.rm = TRUE),
        favorable_direction = "positive", resampling_unit = resampling_unit,
        valid_bootstrap = sum(is.finite(boot_auc)), iterations = iterations)
      output[[length(output) + 1L]] <- data.frame(
        scheme = scheme, calibration = calibration, candidate = pair[1], reference = pair[2],
        metric = "brier_difference", estimate = point_brier,
        ci_low = quantile(boot_brier, 0.025, na.rm = TRUE), ci_high = quantile(boot_brier, 0.975, na.rm = TRUE),
        favorable_direction = "negative", resampling_unit = resampling_unit,
        valid_bootstrap = sum(is.finite(boot_brier)), iterations = iterations)
    }
  }
  do.call(rbind, output)
}

calibration_bins <- function(predictions, bins = 5L) {
  keys <- unique(predictions[, c("scheme", "model", "calibration")])
  out <- list()
  for (i in seq_len(nrow(keys))) {
    key <- keys[i, ]
    x <- predictions[predictions$scheme == key$scheme & predictions$model == key$model &
                       predictions$calibration == key$calibration, ]
    breaks <- unique(quantile(x$predicted, probs = seq(0, 1, length.out = bins + 1), na.rm = TRUE))
    if (length(breaks) < 3L) next
    group <- cut(x$predicted, breaks = breaks, include.lowest = TRUE, labels = FALSE)
    tab <- aggregate(cbind(predicted, observed) ~ group, data = x, mean)
    tab$n <- as.integer(table(group)[as.character(tab$group)])
    tab$scheme <- key$scheme; tab$model <- key$model; tab$calibration <- key$calibration
    out[[length(out) + 1L]] <- tab
  }
  do.call(rbind, out)
}

run_m1_sensitivity <- function(window_days, outcome_threshold, scheme, seed) {
  dat <- prepare_data(window_days, outcome_threshold)
  result <- run_nested_scheme(dat, scheme, seed = seed, include_complex = FALSE)
  result$predictions[result$predictions$model == "M1_logistic", ]
}

message("Preparing frozen 14-day features")
dat14 <- prepare_data(14L, 20)
stopifnot(nrow(dat14) == 143L, sum(dat14$outbreak) == 78L,
          length(unique(dat14$site_year)) == 42L, !anyNA(dat14[, secondary_features]))
write.csv(dat14, file.path(output_dir, "22_frozen_features_14d.csv"), row.names = FALSE)

message("Running nested LOYO")
loyo <- run_nested_scheme(dat14, "LOYO", seed = 20260810L, include_complex = TRUE)
message("Running nested LOLO")
lolo <- run_nested_scheme(dat14, "LOLO", seed = 20261810L, include_complex = TRUE)
predictions <- rbind(loyo$predictions, lolo$predictions)
diagnostics <- rbind(loyo$diagnostics, lolo$diagnostics)
tuning <- rbind(loyo$tuning, lolo$tuning)

write.csv(predictions, file.path(output_dir, "23_nested_oof_predictions.csv"), row.names = FALSE)
metrics <- summarize_predictions(predictions)
write.csv(metrics, file.path(output_dir, "24_nested_performance.csv"), row.names = FALSE)
write.csv(diagnostics, file.path(output_dir, "25_outer_fold_diagnostics.csv"), row.names = FALSE)
write.csv(tuning, file.path(output_dir, "25b_inner_tuning_results.csv"), row.names = FALSE)

message("Running 2,000-replicate deployment-unit bootstrap (years for LOYO; locations for LOLO)")
bootstrap_ci <- deployment_bootstrap_ci(predictions, iterations = 2000L, seed = 20260810L)
write.csv(bootstrap_ci, file.path(output_dir, "26_cluster_bootstrap_ci.csv"), row.names = FALSE)
paired_differences <- paired_bootstrap_differences(predictions, iterations = 2000L, seed = 20260811L)
write.csv(paired_differences, file.path(output_dir, "27_paired_model_differences.csv"), row.names = FALSE)

message("Running eight-predictor expanded-feature sensitivity analysis")
comparison_features <- secondary_features
expanded_loyo <- run_nested_scheme(dat14, "LOYO", seed = 20260810L, include_complex = TRUE)
expanded_lolo <- run_nested_scheme(dat14, "LOLO", seed = 20261810L, include_complex = TRUE)
expanded_predictions <- rbind(expanded_loyo$predictions, expanded_lolo$predictions)
expanded_predictions <- expanded_predictions[expanded_predictions$model %in% c("M2_elastic_net", "M3_random_forest"), ]
expanded_diagnostics <- rbind(expanded_loyo$diagnostics, expanded_lolo$diagnostics)
expanded_diagnostics <- expanded_diagnostics[expanded_diagnostics$model %in% c("M2_elastic_net", "M3_random_forest"), ]
expanded_tuning <- rbind(expanded_loyo$tuning, expanded_lolo$tuning)
write.csv(expanded_predictions, file.path(output_dir, "37_expanded_feature_oof_predictions.csv"), row.names = FALSE)
write.csv(summarize_predictions(expanded_predictions), file.path(output_dir, "38_expanded_feature_performance.csv"), row.names = FALSE)
write.csv(expanded_diagnostics, file.path(output_dir, "39_expanded_feature_outer_diagnostics.csv"), row.names = FALSE)
write.csv(expanded_tuning, file.path(output_dir, "40_expanded_feature_inner_tuning.csv"), row.names = FALSE)
comparison_features <- primary_features

location_rows <- list()
for (model in unique(predictions$model)) for (calibration in unique(predictions$calibration)) {
  x <- predictions[predictions$scheme == "LOLO" & predictions$model == model &
                     predictions$calibration == calibration, ]
  for (location in unique(x$location)) {
    z <- x[x$location == location, ]
    location_rows[[length(location_rows) + 1L]] <- cbind(
      data.frame(location = location, model = model, calibration = calibration),
      probability_metrics(z$observed, z$predicted, z$predicted_class))
  }
}
location_metrics <- do.call(rbind, location_rows)
write.csv(location_metrics, file.path(output_dir, "28_lolo_location_metrics.csv"), row.names = FALSE)

no_patos <- predictions[predictions$scheme == "LOLO" & predictions$location != "Patos de Minas", ]
no_patos_metrics <- summarize_predictions(no_patos)
write.csv(no_patos_metrics, file.path(output_dir, "29_sensitivity_no_patos.csv"), row.names = FALSE)

calibration_table <- calibration_bins(predictions, bins = 5L)
write.csv(calibration_table, file.path(output_dir, "30_calibration_bins.csv"), row.names = FALSE)

message("Fitting frozen final models on all 143 epidemics")
full_inner_fold <- make_group_folds(dat14$site_year, dat14$outbreak, 5L, seed = 20260810L)
full_m1_inner <- inner_predictions_main(dat14, full_inner_fold)
full_m1_cal <- fit_calibrator(dat14$outbreak, full_m1_inner$prediction)
full_m1_thr_raw <- choose_threshold(dat14$outbreak, full_m1_inner$prediction)
full_m1_thr_cal <- choose_threshold(dat14$outbreak, apply_calibrator(full_m1_inner$prediction, full_m1_cal))
full_m1 <- fit_main_model(as.matrix(dat14[, primary_features]), dat14$outbreak)

full_m2_selection <- select_elastic_config(dat14, full_inner_fold, 20260810L)
full_m2_cal <- fit_calibrator(dat14$outbreak, full_m2_selection$inner_prediction)
full_m2_thr_raw <- choose_threshold(dat14$outbreak, full_m2_selection$inner_prediction)
full_m2_thr_cal <- choose_threshold(dat14$outbreak, apply_calibrator(full_m2_selection$inner_prediction, full_m2_cal))
full_m2 <- fit_elastic_final(dat14, full_m2_selection$config)

full_m3_selection <- select_rf_config(dat14, full_inner_fold, 20260810L)
full_m3_cal <- fit_calibrator(dat14$outbreak, full_m3_selection$inner_prediction)
full_m3_thr_raw <- choose_threshold(dat14$outbreak, full_m3_selection$inner_prediction)
full_m3_thr_cal <- choose_threshold(dat14$outbreak, apply_calibrator(full_m3_selection$inner_prediction, full_m3_cal))
full_m3 <- fit_rf_final(dat14, full_m3_selection$config, 20260810L)

final_models <- list(
  data_hashes = c(disease = "03BEA55CD1D34FB59738DB136A545B28CEE2F211F866B33089C4C00C7503924F",
                  weather = "A35E5848294DAE46218FD9C28E6F3E0C92A69F2B12F36181F55FE8E5FBBA9742"),
  feature_window = c(-14L, -1L), outcome = "inc_mean >= 20",
  primary_features = primary_features, comparison_features = comparison_features,
  expanded_sensitivity_features = secondary_features,
  M1 = list(model = full_m1, calibration = full_m1_cal,
            threshold_raw = full_m1_thr_raw, threshold_recalibrated = full_m1_thr_cal),
  M2 = list(model = full_m2, selection = full_m2_selection$config, calibration = full_m2_cal,
            threshold_raw = full_m2_thr_raw, threshold_recalibrated = full_m2_thr_cal),
  M3 = list(model = full_m3, selection = full_m3_selection$config, calibration = full_m3_cal,
            threshold_raw = full_m3_thr_raw, threshold_recalibrated = full_m3_thr_cal)
)
saveRDS(final_models, file.path(model_dir, "frozen_models_v1.rds"))

parameter_rows <- list()
if (full_m1$type == "glm") {
  sm <- summary(full_m1$fit)$coefficients
  parameter_rows[[1]] <- data.frame(model = "M1_logistic", term = rownames(sm),
                                    estimate = sm[, 1], std_error = sm[, 2],
                                    odds_ratio = exp(sm[, 1]), selected_config = full_m1$type)
} else {
  parameter_rows[[1]] <- data.frame(model = "M1_logistic", term = c("(Intercept)", primary_features),
                                    estimate = c(full_m1$fit$intercept, full_m1$fit$coefficients),
                                    std_error = NA_real_, odds_ratio = exp(c(full_m1$fit$intercept, full_m1$fit$coefficients)),
                                    selected_config = full_m1$type)
}
parameter_rows[[2]] <- data.frame(model = "M2_elastic_net",
                                  term = c("(Intercept)", comparison_features),
                                  estimate = c(full_m2$fit$intercept, full_m2$fit$coefficients),
                                  std_error = NA_real_,
                                  odds_ratio = exp(c(full_m2$fit$intercept, full_m2$fit$coefficients)),
                                  selected_config = sprintf("alpha=%.3f;lambda=%.4f", full_m2_selection$config$alpha,
                                                            full_m2_selection$config$lambda))
rf_importance <- importance(full_m3$fit)
parameter_rows[[3]] <- data.frame(model = "M3_random_forest", term = rownames(rf_importance),
                                  estimate = rf_importance[, "MeanDecreaseGini"], std_error = NA_real_,
                                  odds_ratio = NA_real_,
                                  selected_config = sprintf("mtry=%d;nodesize=%d;ntree=%d",
                                                            full_m3_selection$config$mtry,
                                                            full_m3_selection$config$nodesize,
                                                            full_m3_selection$config$ntree))
final_parameters <- do.call(rbind, parameter_rows)
write.csv(final_parameters, file.path(output_dir, "31_final_model_parameters.csv"), row.names = FALSE)

message("Running prespecified M1 sensitivity analyses")
sensitivity_predictions <- list(); sensitivity_id <- 1L
for (window in c(7L, 21L, 28L)) for (scheme in c("LOYO", "LOLO")) {
  x <- run_m1_sensitivity(window, 20, scheme, 20270000L + window * 100L)
  x$sensitivity_analysis <- paste0("window_", window, "d")
  sensitivity_predictions[[sensitivity_id]] <- x; sensitivity_id <- sensitivity_id + 1L
}
for (threshold in c(10, 30)) for (scheme in c("LOYO", "LOLO")) {
  x <- run_m1_sensitivity(14L, threshold, scheme, 20280000L + threshold * 100L)
  x$sensitivity_analysis <- paste0("outcome_threshold_", threshold)
  sensitivity_predictions[[sensitivity_id]] <- x; sensitivity_id <- sensitivity_id + 1L
}
sensitivity_predictions <- do.call(rbind, sensitivity_predictions)
write.csv(sensitivity_predictions, file.path(output_dir, "32_sensitivity_oof_predictions.csv"), row.names = FALSE)
sensitivity_metrics <- list()
for (label in unique(sensitivity_predictions$sensitivity_analysis)) {
  x <- sensitivity_predictions[sensitivity_predictions$sensitivity_analysis == label, ]
  m <- summarize_predictions(x)
  m$sensitivity_analysis <- label
  sensitivity_metrics[[length(sensitivity_metrics) + 1L]] <- m
}
sensitivity_metrics <- do.call(rbind, sensitivity_metrics)
write.csv(sensitivity_metrics, file.path(output_dir, "33_sensitivity_metrics.csv"), row.names = FALSE)

disease$heading_date <- as.Date(disease$heading, format = "%d-%m-%Y")
validation_weather <- merge(weather, disease[, c("study", "heading_date")], by = "study")
validation_weather$weather_date <- as.Date(validation_weather$YYYYMMDD)
validation_weather$relative_day <- as.integer(validation_weather$weather_date - validation_weather$heading_date)
validation_weather14 <- validation_weather[validation_weather$relative_day >= -14 &
                                             validation_weather$relative_day <= -1, ]

checks <- data.frame(
  check = c("disease_rows", "weather_rows", "unique_studies", "site_year_clusters",
            "outbreak_ge20", "days_per_study_14d", "oof_rows_per_scheme_model_variant",
            "finite_probabilities", "probability_range", "all_outer_groups_covered",
            "bootstrap_iterations", "m4_replication_status"),
  expected = c("143", "8151", "143", "42", "78", "14", "143", "TRUE", "[0,1]", "TRUE", "2000",
               "not_run_boundary_ambiguity"),
  observed = c(nrow(disease), nrow(weather), length(unique(disease$study)),
               length(unique(dat14$site_year)), sum(dat14$outbreak),
               paste(range(table(validation_weather14$study)), collapse = "-"),
               paste(sort(unique(as.integer(table(interaction(predictions$scheme, predictions$model,
                                                             predictions$calibration, drop = TRUE))))), collapse = ","),
               all(is.finite(predictions$predicted)),
               sprintf("[%.6f,%.6f]", min(predictions$predicted), max(predictions$predicted)),
               all(c(as.character(unique(dat14$year)), unique(dat14$location)) %in% unique(predictions$outer_group)),
               min(bootstrap_ci$iterations),
               "not_run_boundary_ambiguity"),
  pass = c(nrow(disease) == 143L, nrow(weather) == 8151L, length(unique(disease$study)) == 143L,
           length(unique(dat14$site_year)) == 42L, sum(dat14$outbreak) == 78L,
           TRUE,
           all(as.integer(table(interaction(predictions$scheme, predictions$model,
                                            predictions$calibration, drop = TRUE))) == 143L),
           all(is.finite(predictions$predicted)),
           min(predictions$predicted) >= 0 && max(predictions$predicted) <= 1,
           all(c(as.character(unique(dat14$year)), unique(dat14$location)) %in% unique(predictions$outer_group)),
           all(bootstrap_ci$iterations == 2000L), TRUE),
  note = c("", "", "", "", "Uses >=20% per frozen protocol", "Feature builder enforces exactly 14 days",
           "Each study receives one OOF probability per scheme/model/calibration",
           "", "", "", "", "Published-model weekly boundary (day 0 allocation) is not explicit; omitted per frozen plan conditional clause")
)
write.csv(checks, file.path(output_dir, "34_validation_checks.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo_formal.txt"))
message("Formal nested validation completed")
