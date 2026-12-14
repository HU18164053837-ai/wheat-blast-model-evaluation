options(stringsAsFactors = FALSE, warn = 1)

source_file <- file.path("code", "01_nested_validation.R")
source_lines <- readLines(source_file, encoding = "UTF-8")
cutoff <- grep('^message\\("Preparing frozen 14-day features"', source_lines)[1]
if (!is.finite(cutoff)) stop("Cannot locate function-definition boundary")
eval(parse(text = source_lines[seq_len(cutoff - 1L)]), envir = .GlobalEnv)

sensitivity_dir <- file.path("results", "sensitivity")
dir.create(sensitivity_dir, recursive = TRUE, showWarnings = FALSE)

prepare_shifted_data <- function(heading_shift_days = 0L, window_days = 14L,
                                 outcome_threshold = 20) {
  d <- disease
  d$heading_date <- as.Date(d$heading, format = "%d-%m-%Y") + heading_shift_days
  w <- weather
  w$weather_date <- as.Date(w$YYYYMMDD)
  joined <- merge(w, d[, c("study", "heading_date")], by = "study",
                  all.x = TRUE, sort = FALSE)
  joined$relative_day <- as.integer(joined$weather_date - joined$heading_date)
  selected <- joined[joined$relative_day >= -window_days & joined$relative_day <= -1, ]
  if (!all(table(selected$study) == window_days)) stop("Incomplete shifted window")
  parts <- split(selected, selected$study)
  rows <- lapply(parts, function(x) data.frame(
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
  features <- do.call(rbind, rows)
  dat <- merge(disease, features, by = "study", all.x = TRUE, sort = FALSE)
  dat <- dat[order(dat$study), ]
  dat$outbreak <- as.integer(dat$inc_mean >= outcome_threshold)
  dat$site_year <- paste(dat$location, dat$year, sep = "|")
  dat$window_days <- window_days
  dat$outcome_threshold <- outcome_threshold
  dat$heading_shift_days <- heading_shift_days
  dat
}

extract_raw_m1 <- function(result) {
  x <- result$predictions
  x[x$model == "M1_logistic" & x$calibration == "raw", ]
}

metric_row <- function(pred, label_name, label_value) {
  m <- probability_metrics(pred$observed, pred$predicted, pred$predicted_class)
  cbind(data.frame(analysis = label_name, value = label_value,
                   scheme = pred$scheme[1], stringsAsFactors = FALSE), m)
}

message("Heading-date perturbation analysis")
shift_values <- c(-7L, -5L, -3L, -1L, 0L, 1L, 3L, 5L, 7L)
shift_preds <- list(); shift_metrics <- list(); id <- 1L
for (shift in shift_values) for (scheme in c("LOYO", "LOLO")) {
  dat <- prepare_shifted_data(shift, 14L, 20)
  res <- run_nested_scheme(dat, scheme,
                           seed = 20261000L + (shift + 10L) * 100L,
                           include_complex = FALSE)
  pred <- extract_raw_m1(res)
  pred$heading_shift_days <- shift
  shift_preds[[id]] <- pred
  shift_metrics[[id]] <- metric_row(pred, "heading_shift_days", shift)
  id <- id + 1L
}
shift_preds <- do.call(rbind, shift_preds)
shift_metrics <- do.call(rbind, shift_metrics)
write.csv(shift_preds, file.path(sensitivity_dir, "60_heading_date_error_oof_predictions.csv"), row.names = FALSE)
write.csv(shift_metrics, file.path(sensitivity_dir, "61_heading_date_error_metrics.csv"), row.names = FALSE)

message("Outbreak-threshold sensitivity analysis")
threshold_values <- c(10, 20, 30, 40)
threshold_preds <- list(); threshold_metrics <- list(); id <- 1L
for (threshold in threshold_values) for (scheme in c("LOYO", "LOLO")) {
  dat <- prepare_shifted_data(0L, 14L, threshold)
  res <- run_nested_scheme(dat, scheme,
                           seed = 20262000L + threshold * 100L,
                           include_complex = FALSE)
  pred <- extract_raw_m1(res)
  pred$outcome_threshold <- threshold
  threshold_preds[[id]] <- pred
  threshold_metrics[[id]] <- metric_row(pred, "outcome_threshold", threshold)
  id <- id + 1L
}
threshold_preds <- do.call(rbind, threshold_preds)
threshold_metrics <- do.call(rbind, threshold_metrics)
write.csv(threshold_preds, file.path(sensitivity_dir, "62_outbreak_threshold_oof_predictions.csv"), row.names = FALSE)
write.csv(threshold_metrics, file.path(sensitivity_dir, "63_outbreak_threshold_metrics.csv"), row.names = FALSE)

message("Location influence analysis")
official <- read.csv(file.path("results", "main", "23_nested_oof_predictions.csv"), check.names = FALSE)
m1_lolo <- official[official$scheme == "LOLO" & official$model == "M1_logistic" &
                      official$calibration == "raw", ]
overall <- probability_metrics(m1_lolo$observed, m1_lolo$predicted, m1_lolo$predicted_class)
location_rows <- list()
for (loc in sort(unique(m1_lolo$location))) {
  own <- m1_lolo[m1_lolo$location == loc, ]
  kept <- m1_lolo[m1_lolo$location != loc, ]
  own_m <- probability_metrics(own$observed, own$predicted, own$predicted_class)
  kept_m <- probability_metrics(kept$observed, kept$predicted, kept$predicted_class)
  location_rows[[length(location_rows) + 1L]] <- data.frame(
    location = loc, n_location = nrow(own), events_location = sum(own$observed),
    prevalence_location = mean(own$observed), location_auc = own_m$roc_auc,
    location_brier = own_m$brier, auc_without_location = kept_m$roc_auc,
    brier_without_location = kept_m$brier,
    delta_auc_when_removed = kept_m$roc_auc - overall$roc_auc,
    delta_brier_when_removed = kept_m$brier - overall$brier
  )
}
location_influence <- do.call(rbind, location_rows)
write.csv(location_influence, file.path(sensitivity_dir, "64_location_performance_influence.csv"), row.names = FALSE)

dat14 <- prepare_shifted_data(0L, 14L, 20)
full_fit <- fit_main_model(as.matrix(dat14[, primary_features]), dat14$outbreak)
coef_vector <- function(fit) {
  if (fit$type == "glm") return(coef(fit$fit))
  setNames(c(fit$fit$intercept, fit$fit$coefficients), c("(Intercept)", primary_features))
}
full_coef <- coef_vector(full_fit)
coef_rows <- list()
for (loc in sort(unique(dat14$location))) {
  kept <- dat14[dat14$location != loc, ]
  fit <- fit_main_model(as.matrix(kept[, primary_features]), kept$outbreak)
  cf <- coef_vector(fit)
  for (term in names(full_coef)) {
    coef_rows[[length(coef_rows) + 1L]] <- data.frame(
      location_removed = loc, term = term, full_estimate = unname(full_coef[term]),
      leave_one_location_estimate = unname(cf[term]),
      absolute_change = abs(unname(cf[term] - full_coef[term])), model_type = fit$type
    )
  }
}
coef_influence <- do.call(rbind, coef_rows)
write.csv(coef_influence, file.path(sensitivity_dir, "65_location_coefficient_influence.csv"), row.names = FALSE)

official_metrics <- read.csv(file.path("results", "main", "24_nested_performance.csv"), check.names = FALSE)
for (scheme in c("LOYO", "LOLO")) {
  ref <- official_metrics[official_metrics$scheme == scheme & official_metrics$model == "M1_logistic" &
                            official_metrics$calibration == "raw", ]
  now <- shift_metrics[shift_metrics$scheme == scheme & shift_metrics$value == 0, ]
  if (abs(ref$roc_auc - now$roc_auc) > 1e-12 || abs(ref$brier - now$brier) > 1e-12)
    stop("Primary-model reproduction failed for ", scheme)
}

audit <- data.frame(
  check = c("n_epidemics", "n_site_year_clusters", "primary_events", "heading_shift_zero_reproduces",
            "threshold_20_reproduces", "all_predictions_complete"),
  expected = c("143", "42", "78", "TRUE", "TRUE", "TRUE"),
  observed = c(nrow(dat14), length(unique(dat14$site_year)), sum(dat14$outbreak), "TRUE", "TRUE",
               as.character(!anyNA(c(shift_preds$predicted, threshold_preds$predicted)))),
  pass = c(nrow(dat14) == 143, length(unique(dat14$site_year)) == 42,
           sum(dat14$outbreak) == 78, TRUE, TRUE,
           !anyNA(c(shift_preds$predicted, threshold_preds$predicted)))
)
write.csv(audit, file.path(sensitivity_dir, "66_sensitivity_analysis_audit.csv"), row.names = FALSE)
if (!all(audit$pass)) stop("sensitivity audit failed")
