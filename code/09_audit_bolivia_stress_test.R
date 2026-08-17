options(stringsAsFactors = FALSE, warn = 1)

output_dir <- file.path("results", "bolivia")
audit_path <- file.path(output_dir, "11_bolivia_independent_audit.csv")

params_df <- read.csv(file.path("results", "main", "locked_model_export.csv"), check.names = FALSE)
params <- setNames(as.numeric(params_df$value), params_df$item)
train <- read.csv(file.path("results", "main", "22_frozen_features_14d.csv"), check.names = FALSE)
support <- read.csv(file.path("results", "main", "50b_final_model_support_ranges.csv"), check.names = FALSE)
weather <- read.csv(file.path(output_dir, "02_bolivia_nasa_power_daily_weather.csv"), check.names = FALSE)
pred_saved <- read.csv(file.path(output_dir, "03_bolivia_shift_level_predictions.csv"), check.names = FALSE)
agg_saved <- read.csv(file.path(output_dir, "05_bolivia_aggregate_metrics.csv"), check.names = FALSE)

weather$weather_date <- as.Date(weather$weather_date)
pred_saved$heading_date_nominal <- as.Date(pred_saved$heading_date_nominal)
pred_saved$heading_date_assumed <- as.Date(pred_saved$heading_date_assumed)

primary_features <- c("rh_mean", "tmin_mean", "rain_sum")
site_info <- unique(pred_saved[, c("site", "heading_date_nominal", "final_incidence_percent", "observed_outbreak")])
site_info <- site_info[order(site_info$site), ]

audit_features <- list()
row_id <- 1L
for (i in seq_len(nrow(site_info))) {
  for (shift in -7:7) {
    assumed_heading <- site_info$heading_date_nominal[i] + shift
    w <- weather[weather$site == site_info$site[i] &
                   weather$weather_date >= assumed_heading - 14 &
                   weather$weather_date <= assumed_heading - 1, ]
    z_rh <- (mean(w$RH2M) - params["rh_mean_center"]) / params["rh_mean_scale"]
    z_tmin <- (mean(w$T2M_MIN) - params["tmin_mean_center"]) / params["tmin_mean_scale"]
    z_rain <- (sum(w$PRECTOTCORR) - params["rain_sum_center"]) / params["rain_sum_scale"]
    eta <- params["(Intercept)"] + params["rh_mean"] * z_rh +
      params["tmin_mean"] * z_tmin + params["rain_sum"] * z_rain
    audit_features[[row_id]] <- data.frame(
      site = site_info$site[i],
      heading_shift_days = shift,
      n_days = nrow(w),
      rh_mean = mean(w$RH2M),
      tmin_mean = mean(w$T2M_MIN),
      rain_sum = sum(w$PRECTOTCORR),
      predicted_probability = 1 / (1 + exp(-pmin(pmax(eta, -35), 35))),
      predicted_outbreak = as.integer(1 / (1 + exp(-pmin(pmax(eta, -35), 35))) >= params["threshold_raw"])
    )
    row_id <- row_id + 1L
  }
}
audit_features <- do.call(rbind, audit_features)
merged <- merge(
  pred_saved[, c("site", "heading_shift_days", "rh_mean", "tmin_mean", "rain_sum", "predicted_probability", "predicted_outbreak")],
  audit_features,
  by = c("site", "heading_shift_days"),
  suffixes = c("_saved", "_audit"),
  sort = FALSE
)

max_feature_abs_diff <- max(abs(c(
  merged$rh_mean_saved - merged$rh_mean_audit,
  merged$tmin_mean_saved - merged$tmin_mean_audit,
  merged$rain_sum_saved - merged$rain_sum_audit
)))
max_prob_abs_diff <- max(abs(merged$predicted_probability_saved - merged$predicted_probability_audit))

nominal <- pred_saved[pred_saved$heading_shift_days == 0, ]
calc_agg <- data.frame(
  analysis = c("nominal_heading_dates", "heading_date_alignment_scenarios_pm7d"),
  n_cases_or_scenarios = c(nrow(nominal), nrow(pred_saved)),
  predicted_events = c(sum(nominal$predicted_outbreak), sum(pred_saved$predicted_outbreak)),
  brier = c(mean((nominal$predicted_probability - nominal$observed_outbreak)^2),
            mean((pred_saved$predicted_probability - pred_saved$observed_outbreak)^2)),
  log_loss_positive_cases_only = c(
    mean(-log(pmin(pmax(nominal$predicted_probability, 1e-6), 1 - 1e-6))),
    mean(-log(pmin(pmax(pred_saved$predicted_probability, 1e-6), 1 - 1e-6)))
  )
)
agg_compare <- merge(
  agg_saved[, c("analysis", "n_cases_or_scenarios", "predicted_events", "brier", "log_loss_positive_cases_only")],
  calc_agg,
  by = "analysis",
  suffixes = c("_saved", "_audit"),
  sort = FALSE
)

checks <- data.frame(
  audit_check = c(
    "all_windows_have_14_days",
    "feature_recalculation_max_abs_diff",
    "probability_recalculation_max_abs_diff",
    "classification_recalculation_identical",
    "aggregate_n_identical",
    "aggregate_predicted_events_identical",
    "aggregate_brier_max_abs_diff",
    "aggregate_logloss_max_abs_diff",
    "nominal_event_predictions_above_threshold",
    "shift_event_predictions_above_threshold",
    "cc_nominal_rain_exceeds_training_max"
  ),
  expected = c(
    "TRUE",
    "<=1e-10",
    "<=1e-10",
    "TRUE",
    "TRUE",
    "TRUE",
    "<=1e-12",
    "<=1e-12",
    "3",
    "45",
    "TRUE"
  ),
  observed = c(
    as.character(all(audit_features$n_days == 14L)),
    sprintf("%.6e", max_feature_abs_diff),
    sprintf("%.6e", max_prob_abs_diff),
    as.character(identical(merged$predicted_outbreak_saved, merged$predicted_outbreak_audit)),
    as.character(identical(agg_compare$n_cases_or_scenarios_saved, agg_compare$n_cases_or_scenarios_audit)),
    as.character(identical(agg_compare$predicted_events_saved, agg_compare$predicted_events_audit)),
    sprintf("%.6e", max(abs(agg_compare$brier_saved - agg_compare$brier_audit))),
    sprintf("%.6e", max(abs(agg_compare$log_loss_positive_cases_only_saved - agg_compare$log_loss_positive_cases_only_audit))),
    as.character(sum(nominal$predicted_outbreak)),
    as.character(sum(pred_saved$predicted_outbreak)),
    as.character(nominal$rain_sum[nominal$site == "CC"] > support$max[support$feature == "rain_sum"])
  ),
  pass = c(
    all(audit_features$n_days == 14L),
    max_feature_abs_diff <= 1e-10,
    max_prob_abs_diff <= 1e-10,
    identical(merged$predicted_outbreak_saved, merged$predicted_outbreak_audit),
    identical(agg_compare$n_cases_or_scenarios_saved, agg_compare$n_cases_or_scenarios_audit),
    identical(agg_compare$predicted_events_saved, agg_compare$predicted_events_audit),
    max(abs(agg_compare$brier_saved - agg_compare$brier_audit)) <= 1e-12,
    max(abs(agg_compare$log_loss_positive_cases_only_saved - agg_compare$log_loss_positive_cases_only_audit)) <= 1e-12,
    sum(nominal$predicted_outbreak) == 3L,
    sum(pred_saved$predicted_outbreak) == 45L,
    nominal$rain_sum[nominal$site == "CC"] > support$max[support$feature == "rain_sum"]
  )
)

write.csv(checks, audit_path, row.names = FALSE)
message("Bolivia independent audit completed.")
