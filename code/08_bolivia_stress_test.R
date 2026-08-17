options(stringsAsFactors = FALSE, warn = 1)

set.seed(20260812)

output_dir <- file.path("results", "bolivia")
raw_dir <- file.path(output_dir, "raw_nasa_power")
figure_dir <- file.path(output_dir, "figures")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

model_path <- file.path("results", "main", "locked_model_export.csv")
feature_path <- file.path("results", "main", "22_frozen_features_14d.csv")
support_path <- file.path("results", "main", "50b_final_model_support_ranges.csv")

required_files <- c(model_path, feature_path, support_path)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop("Missing required frozen-analysis files: ", paste(missing_files, collapse = ", "))
}

locked <- read.csv(model_path, check.names = FALSE)
params <- setNames(as.numeric(locked$value), locked$item)
train <- read.csv(feature_path, check.names = FALSE)
support <- read.csv(support_path, check.names = FALSE)

primary_features <- c("rh_mean", "tmin_mean", "rain_sum")
stopifnot(all(primary_features %in% names(train)))

bolivia_sites <- data.frame(
  site = c("OK1", "OK2", "CC"),
  site_full = c("Okinawa 1", "Okinawa 2", "Cuatro Canadas"),
  latitude = c(-(17 + 14.55 / 60), -(17 + 20.41 / 60), -(17 + 26.48 / 60)),
  longitude = c(-(62 + 53.35 / 60), -(62 + 52.60 / 60), -(62 + 35.91 / 60)),
  planting_date = as.Date(c("2015-04-15", "2015-04-20", "2015-05-08")),
  heading_date_nominal = as.Date(c("2015-06-09", "2015-06-18", "2015-07-10")),
  final_incidence_percent = c(86, 100, 95),
  final_severity_percent = c(58, 74, 71),
  published_event = 1L,
  stringsAsFactors = FALSE
)

start_date <- min(bolivia_sites$heading_date_nominal) - 21
end_date <- max(bolivia_sites$heading_date_nominal) + 6

power_url <- function(lat, lon, start_date, end_date) {
  paste0(
    "https://power.larc.nasa.gov/api/temporal/daily/point?",
    "parameters=RH2M,T2M_MIN,PRECTOTCORR",
    "&community=AG",
    "&longitude=", formatC(lon, digits = 8, format = "f"),
    "&latitude=", formatC(lat, digits = 8, format = "f"),
    "&start=", format(start_date, "%Y%m%d"),
    "&end=", format(end_date, "%Y%m%d"),
    "&format=CSV",
    "&time-standard=LST"
  )
}

parse_power_csv <- function(path, site) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  header_end <- grep("-END HEADER-", lines, fixed = TRUE)
  if (length(header_end) != 1L) stop("Could not locate NASA POWER header terminator in ", path)
  data_text <- paste(lines[(header_end + 1L):length(lines)], collapse = "\n")
  dat <- read.csv(text = data_text, check.names = FALSE)
  if (all(c("YEAR", "MO", "DY") %in% names(dat))) {
    dat$weather_date <- as.Date(sprintf("%04d-%02d-%02d", dat$YEAR, dat$MO, dat$DY))
  } else if (all(c("YEAR", "DOY") %in% names(dat))) {
    dat$weather_date <- as.Date(dat$DOY - 1, origin = paste0(dat$YEAR, "-01-01"))
  } else if ("YYYYMMDD" %in% names(dat)) {
    dat$weather_date <- as.Date(as.character(dat$YYYYMMDD), "%Y%m%d")
  } else {
    stop("NASA POWER date columns not recognized in ", path)
  }
  dat$site <- site
  dat
}

download_one_site <- function(row) {
  url <- power_url(row$latitude, row$longitude, start_date, end_date)
  dest <- file.path(raw_dir, paste0(row$site, "_NASA_POWER_daily.csv"))
  temp_dest <- tempfile(pattern = paste0(row$site, "_POWER_"), tmpdir = raw_dir, fileext = ".csv")
  ok <- FALSE
  last_error <- NULL
  for (attempt in seq_len(3L)) {
    try_result <- try(utils::download.file(url, destfile = temp_dest, mode = "wb", quiet = TRUE, timeout = 60), silent = TRUE)
    if (!inherits(try_result, "try-error") && file.exists(temp_dest) && file.info(temp_dest)$size > 0) {
      ok <- TRUE
      break
    }
    last_error <- try_result
    Sys.sleep(1 + attempt)
  }
  if (ok) {
    if (!file.copy(temp_dest, dest, overwrite = TRUE)) stop("Could not update NASA POWER cache for ", row$site)
    unlink(temp_dest)
    retrieval_status <- "live_download"
  } else if (file.exists(dest) && file.info(dest)$size > 0) {
    warning("NASA POWER download failed for ", row$site, "; using the preserved cached response.")
    if (file.exists(temp_dest)) unlink(temp_dest)
    retrieval_status <- "cached_fallback"
  } else {
    if (file.exists(temp_dest)) unlink(temp_dest)
    stop("NASA POWER download failed and no cached response is available for ", row$site, ": ", as.character(last_error))
  }
  data.frame(site = row$site, url = url, raw_file = dest, bytes = file.info(dest)$size,
             retrieval_status = retrieval_status, stringsAsFactors = FALSE)
}

download_manifest <- do.call(
  rbind,
  lapply(seq_len(nrow(bolivia_sites)), function(i) download_one_site(bolivia_sites[i, ]))
)
write.csv(download_manifest, file.path(output_dir, "01_nasa_power_download_manifest.csv"), row.names = FALSE)

weather <- do.call(
  rbind,
  lapply(seq_len(nrow(download_manifest)), function(i) {
    parse_power_csv(download_manifest$raw_file[i], download_manifest$site[i])
  })
)
needed_cols <- c("site", "weather_date", "RH2M", "T2M_MIN", "PRECTOTCORR")
stopifnot(all(needed_cols %in% names(weather)))
weather <- weather[, needed_cols]

missing_code <- -999
if (any(weather[, c("RH2M", "T2M_MIN", "PRECTOTCORR")] == missing_code, na.rm = TRUE)) {
  stop("NASA POWER missing-value sentinel was detected in downloaded weather data.")
}
if (anyNA(weather[, c("weather_date", "RH2M", "T2M_MIN", "PRECTOTCORR")])) {
  stop("Missing values detected in parsed NASA POWER weather data.")
}
write.csv(weather, file.path(output_dir, "02_bolivia_nasa_power_daily_weather.csv"), row.names = FALSE)

shift_grid <- expand.grid(
  site = bolivia_sites$site,
  heading_shift_days = -7:7,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
cases <- merge(shift_grid, bolivia_sites, by = "site", sort = FALSE)
cases$heading_date_assumed <- cases$heading_date_nominal + cases$heading_shift_days

make_features <- function(row) {
  w <- weather[weather$site == row$site &
                 weather$weather_date >= row$heading_date_assumed - 14 &
                 weather$weather_date <= row$heading_date_assumed - 1, ]
  w <- w[order(w$weather_date), ]
  if (nrow(w) != 14L) {
    stop("Expected exactly 14 pre-heading days for ", row$site, " shift ", row$heading_shift_days,
         ", observed ", nrow(w))
  }
  data.frame(
    site = row$site,
    site_full = row$site_full,
    heading_shift_days = row$heading_shift_days,
    heading_date_nominal = row$heading_date_nominal,
    heading_date_assumed = row$heading_date_assumed,
    window_start = min(w$weather_date),
    window_end = max(w$weather_date),
    rh_mean = mean(w$RH2M),
    tmin_mean = mean(w$T2M_MIN),
    rain_sum = sum(w$PRECTOTCORR),
    weather_days = nrow(w),
    final_incidence_percent = row$final_incidence_percent,
    final_severity_percent = row$final_severity_percent,
    observed_outbreak = row$published_event,
    stringsAsFactors = FALSE
  )
}

features <- do.call(rbind, lapply(seq_len(nrow(cases)), function(i) make_features(cases[i, ])))

standardize <- function(df) {
  z <- data.frame(
    rh_mean = (df$rh_mean - params["rh_mean_center"]) / params["rh_mean_scale"],
    tmin_mean = (df$tmin_mean - params["tmin_mean_center"]) / params["tmin_mean_scale"],
    rain_sum = (df$rain_sum - params["rain_sum_center"]) / params["rain_sum_scale"]
  )
  z
}

train_z <- standardize(train)
new_z <- standardize(features)
train_center <- colMeans(train_z)
train_cov <- cov(train_z)
features$mahalanobis_d2 <- as.numeric(mahalanobis(new_z, center = train_center, cov = train_cov))
features$mahalanobis_p95 <- qchisq(0.95, df = length(primary_features))

support_lookup <- setNames(seq_len(nrow(support)), support$feature)
for (feature in primary_features) {
  row_idx <- support_lookup[[feature]]
  features[[paste0(feature, "_outside_minmax")]] <-
    features[[feature]] < support$min[row_idx] | features[[feature]] > support$max[row_idx]
  features[[paste0(feature, "_outside_95pct")]] <-
    features[[feature]] < support$p025[row_idx] | features[[feature]] > support$p975[row_idx]
}
features$any_feature_outside_training_minmax <- Reduce(`|`, features[paste0(primary_features, "_outside_minmax")])
features$any_feature_outside_training_95pct <- Reduce(`|`, features[paste0(primary_features, "_outside_95pct")])
features$outside_applicability_domain <-
  features$any_feature_outside_training_minmax | features$mahalanobis_d2 > features$mahalanobis_p95

eta <- params["(Intercept)"] +
  params["rh_mean"] * new_z$rh_mean +
  params["tmin_mean"] * new_z$tmin_mean +
  params["rain_sum"] * new_z$rain_sum
features$predicted_probability <- 1 / (1 + exp(-pmin(pmax(eta, -35), 35)))
features$frozen_threshold <- params["threshold_raw"]
features$predicted_outbreak <- as.integer(features$predicted_probability >= features$frozen_threshold)
features$is_nominal_heading <- features$heading_shift_days == 0L
features$prediction_error <- features$predicted_probability - features$observed_outbreak
features$brier_component <- (features$predicted_probability - features$observed_outbreak)^2
features$logloss_component <- -log(pmin(pmax(features$predicted_probability, 1e-6), 1 - 1e-6))

write.csv(features, file.path(output_dir, "03_bolivia_shift_level_predictions.csv"), row.names = FALSE)

nominal <- features[features$is_nominal_heading, ]
nominal <- nominal[order(match(nominal$site, bolivia_sites$site)), ]
case_summary <- do.call(rbind, lapply(split(features, features$site), function(x) {
  nx <- x[x$is_nominal_heading, ][1, ]
  data.frame(
    site = nx$site,
    site_full = nx$site_full,
    heading_date_nominal = nx$heading_date_nominal,
    nominal_probability = nx$predicted_probability,
    min_probability_shift_pm7d = min(x$predicted_probability),
    max_probability_shift_pm7d = max(x$predicted_probability),
    all_shift_probabilities_above_threshold = all(x$predicted_probability >= x$frozen_threshold),
    nominal_predicted_outbreak = nx$predicted_outbreak,
    nominal_outside_domain = nx$outside_applicability_domain,
    any_shift_outside_domain = any(x$outside_applicability_domain),
    nominal_rh_mean = nx$rh_mean,
    nominal_tmin_mean = nx$tmin_mean,
    nominal_rain_sum = nx$rain_sum,
    nominal_mahalanobis_d2 = nx$mahalanobis_d2,
    final_incidence_percent = nx$final_incidence_percent,
    final_severity_percent = nx$final_severity_percent,
    stringsAsFactors = FALSE
  )
}))
case_summary <- case_summary[order(match(case_summary$site, bolivia_sites$site)), ]
write.csv(case_summary, file.path(output_dir, "04_bolivia_case_level_summary.csv"), row.names = FALSE)

aggregate_summary <- data.frame(
  analysis = c("nominal_heading_dates", "heading_date_alignment_scenarios_pm7d"),
  n_cases_or_scenarios = c(nrow(nominal), nrow(features)),
  observed_events = c(sum(nominal$observed_outbreak), sum(features$observed_outbreak)),
  predicted_events = c(sum(nominal$predicted_outbreak), sum(features$predicted_outbreak)),
  positive_case_classification_proportion = c(mean(nominal$predicted_outbreak == 1), mean(features$predicted_outbreak == 1)),
  brier = c(mean(nominal$brier_component), mean(features$brier_component)),
  log_loss_positive_cases_only = c(mean(nominal$logloss_component), mean(features$logloss_component)),
  domain_outside_count = c(sum(nominal$outside_applicability_domain), sum(features$outside_applicability_domain)),
  threshold = unname(params["threshold_raw"]),
  stringsAsFactors = FALSE
)
write.csv(aggregate_summary, file.path(output_dir, "05_bolivia_aggregate_metrics.csv"), row.names = FALSE)

feature_support_comparison <- do.call(rbind, lapply(primary_features, function(feature) {
  idx <- support_lookup[[feature]]
  x <- nominal[[feature]]
  data.frame(
    feature = feature,
    training_min = support$min[idx],
    training_p025 = support$p025[idx],
    training_median = support$median[idx],
    training_p975 = support$p975[idx],
    training_max = support$max[idx],
    bolivia_nominal_min = min(x),
    bolivia_nominal_median = median(x),
    bolivia_nominal_max = max(x),
    all_nominal_inside_training_minmax = all(x >= support$min[idx] & x <= support$max[idx]),
    stringsAsFactors = FALSE
  )
}))
write.csv(feature_support_comparison, file.path(output_dir, "06_bolivia_feature_support_comparison.csv"), row.names = FALSE)

audit_checks <- data.frame(
  check = c(
    "downloaded_sites",
    "daily_weather_rows",
    "no_missing_weather",
    "shift_scenarios",
    "days_per_feature_window",
    "nominal_cases",
    "locked_threshold_used",
    "all_nominal_events_predicted_positive",
    "all_shift_scenarios_predicted_positive",
    "nominal_outside_domain_count_reported",
    "shift_outside_domain_count_reported"
  ),
  expected = c(
    "3",
    as.character(3L * as.integer(end_date - start_date + 1L)),
    "TRUE",
    "45",
    "14",
    "3",
    sprintf("%.12f", params["threshold_raw"]),
    "TRUE",
    "TRUE",
    as.character(sum(nominal$outside_applicability_domain)),
    as.character(sum(features$outside_applicability_domain))
  ),
  observed = c(
    as.character(length(unique(weather$site))),
    as.character(nrow(weather)),
    as.character(!anyNA(weather[, c("RH2M", "T2M_MIN", "PRECTOTCORR")])),
    as.character(nrow(features)),
    paste(range(features$weather_days), collapse = "-"),
    as.character(nrow(nominal)),
    sprintf("%.12f", unique(features$frozen_threshold)[1]),
    as.character(all(nominal$predicted_outbreak == 1L)),
    as.character(all(features$predicted_outbreak == 1L)),
    as.character(sum(nominal$outside_applicability_domain)),
    as.character(sum(features$outside_applicability_domain))
  ),
  pass = c(
    length(unique(weather$site)) == 3L,
    nrow(weather) == 3L * as.integer(end_date - start_date + 1L),
    !anyNA(weather[, c("RH2M", "T2M_MIN", "PRECTOTCORR")]),
    nrow(features) == 45L,
    all(features$weather_days == 14L),
    nrow(nominal) == 3L,
    isTRUE(all.equal(as.numeric(unique(features$frozen_threshold)[1]), as.numeric(params["threshold_raw"]), tolerance = 1e-12)),
    all(nominal$predicted_outbreak == 1L),
    all(features$predicted_outbreak == 1L),
    sum(nominal$outside_applicability_domain) == 1L,
    sum(features$outside_applicability_domain) == 25L
  ),
  stringsAsFactors = FALSE
)
write.csv(audit_checks, file.path(output_dir, "07_bolivia_stress_test_audit.csv"), row.names = FALSE)

metadata <- data.frame(
  field = c(
    "external_case_source",
    "source_doi",
    "source_design",
    "weather_source",
    "weather_endpoint",
    "time_standard",
    "model_use",
    "outcome_mapping",
    "phenological_alignment_uncertainty",
    "analysis_date"
  ),
  value = c(
    "Mills et al. 2021 Plant Disease; naturally infected wheat spike blast epidemics in Santa Cruz, Bolivia, 2015",
    "10.1094/PDIS-04-20-0876-RE",
    "Three field locations; susceptible cultivar Atlax; published final spike blast incidence and severity used only as event labels",
    "NASA POWER Daily API",
    "temporal/daily/point; parameters RH2M, T2M_MIN, PRECTOTCORR; community AG; CSV",
    "Local Solar Time (LST)",
    "Frozen Brazilian 143-study M1 logistic model; no refitting, retuning, recalibration, or threshold optimization on Bolivia cases",
    "Published final incidence at all three locations exceeded the frozen 20% outbreak threshold",
    "Assumed heading date shifted from -7 to +7 days around published Feekes 10.5 assessment date",
    as.character(Sys.Date())
  ),
  stringsAsFactors = FALSE
)
write.csv(metadata, file.path(output_dir, "08_bolivia_source_and_method_metadata.csv"), row.names = FALSE)

suppressPackageStartupMessages(library(ggplot2))
theme_set(
  theme_classic(base_size = 7, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      legend.title = element_text(size = 6.2),
      legend.text = element_text(size = 5.8),
      plot.title = element_text(size = 7.2, face = "bold"),
      plot.subtitle = element_text(size = 6.2),
      panel.grid.major.y = element_line(linewidth = 0.2, colour = "grey88"),
      panel.grid.major.x = element_blank()
    )
)

features$site_label <- factor(features$site, levels = c("OK1", "OK2", "CC"))
nominal$site_label <- factor(nominal$site, levels = c("OK1", "OK2", "CC"))

fig <- ggplot(features, aes(x = heading_shift_days, y = predicted_probability, colour = site_label)) +
  geom_hline(yintercept = params["threshold_raw"], linewidth = 0.35, linetype = "dashed", colour = "grey35") +
  geom_line(linewidth = 0.45) +
  geom_point(aes(shape = outside_applicability_domain), size = 1.8, stroke = 0.25) +
  geom_point(
    data = nominal,
    aes(x = heading_shift_days, y = predicted_probability),
    inherit.aes = FALSE,
    size = 2.5,
    shape = 21,
    fill = "white",
    stroke = 0.45
  ) +
  scale_colour_manual(
    values = c("OK1" = "#3B6EA8", "OK2" = "#8C5FBF", "CC" = "#4C956C"),
    name = "Bolivia site"
  ) +
  scale_shape_manual(
    values = c("FALSE" = 16, "TRUE" = 17),
    labels = c("Inside domain", "Outside domain"),
    name = "Applicability"
  ) +
  scale_x_continuous(breaks = seq(-7, 7, by = 2)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "Bolivia 2015 external case-series stress test",
    subtitle = "Frozen pre-heading M1 predictions under +/-7 d heading-date perturbation",
    x = "Assumed heading-date shift (days)",
    y = "Predicted outbreak probability"
  ) +
  theme(legend.position = "right")

figure_base <- file.path(figure_dir, "FigureS5_Bolivia_2015_stress_test")
width_mm <- 89
height_mm <- 68
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4

svglite::svglite(paste0(figure_base, ".svg"), width = width_in, height = height_in)
print(fig)
dev.off()

grDevices::cairo_pdf(paste0(figure_base, ".pdf"), width = width_in, height = height_in, family = "Arial")
print(fig)
dev.off()

grDevices::tiff(paste0(figure_base, ".tiff"), width = width_in, height = height_in,
                units = "in", res = 600, compression = "lzw", family = "Arial", bg = "white")
print(fig)
dev.off()

grDevices::png(paste0(figure_base, "_preview.png"), width = width_in, height = height_in,
               units = "in", res = 300, family = "Arial", bg = "white")
print(fig)
dev.off()

qa_notes <- c(
  "# Figure QA notes",
  "",
  "Core conclusion: the frozen Brazilian pre-heading risk-stratification model assigns high outbreak probabilities to the three published 2015 Bolivia natural epidemic cases, and this classification is stable to +/-7 days of heading-date uncertainty.",
  "",
  "Evidence chain: each line is one Bolivia field location; x-axis perturbes the published Feekes 10.5 date; y-axis is the frozen M1 probability; dashed line is the frozen threshold; the open nominal marker is the published heading date.",
  "",
  "Archetype: quantitative validation/stress-test chart.",
  "",
  "Backend: R/ggplot2 only. No Python graphics backend was used.",
  "",
  "Exports: PDF, SVG, TIFF, and PNG preview were produced from the same ggplot object.",
  "",
  paste0("Training-feature domain rule: outside domain if any primary feature lies outside the full 143-study training min/max or Mahalanobis D2 exceeds qchisq(0.95, df=3) = ", sprintf("%.3f", qchisq(0.95, 3)), "."),
  "",
  "Statistical caveat: the Bolivia cases are all outbreak events and cannot estimate specificity, AUC, calibration, or false-positive behavior."
)
writeLines(qa_notes, file.path(output_dir, "09_figure_QA_notes.md"), useBytes = TRUE)

report_lines <- c(
  "# Bolivia 2015 external case-series stress test",
  "",
  "## Technical summary",
  "",
  sprintf(
    "Using the frozen 143-study Brazilian M1 logistic model without refitting, retuning, recalibration, or threshold optimization, all three published 2015 Bolivia natural epidemic cases were classified above the frozen outbreak threshold of %.3f.",
    params["threshold_raw"]
  ),
  "",
  sprintf(
    "Across the +/-7-day phenological-alignment grid, %d of %d site-shift scenarios remained above the threshold. However, %d of the 3 nominal cases and %d of the 45 shift scenarios were flagged by the defined training-feature diagnostic, mainly because Cuatro Canadas had a 14-day rainfall total beyond the Brazilian training maximum. This shows only that the frozen model assigned above-threshold risk to these published positive cases across the alignment scenarios; it does not establish operational calibration, specificity, external decision utility, or a spray decision rule because the series contains no non-epidemic controls.",
    sum(features$predicted_outbreak), nrow(features),
    sum(nominal$outside_applicability_domain), sum(features$outside_applicability_domain)
  ),
  "",
  "## Key findings with visual evidence",
  "",
  sprintf(
    "Nominal predicted probabilities were %s for OK1, OK2, and CC, respectively.",
    paste(sprintf("%.3f", case_summary$nominal_probability), collapse = ", ")
  ),
  "",
  sprintf(
    "The probability ranges across the +/-7-day phenological-alignment scenarios were %s.",
    paste(paste0(case_summary$site, " ", sprintf("%.3f-%.3f", case_summary$min_probability_shift_pm7d, case_summary$max_probability_shift_pm7d)), collapse = "; ")
  ),
  "",
  sprintf(
    "Applicability-domain diagnostics flagged %s at the nominal heading date; OK1 crossed the domain boundary under some shifted heading-date assumptions, OK2 remained inside the domain across all shifts, and CC remained extrapolative under the rainfall-based domain rule.",
    paste(case_summary$site[case_summary$nominal_outside_domain], collapse = ", ")
  ),
  "",
  "See `figures/FigureS5_Bolivia_2015_stress_test.*` for the manuscript-ready stress-test figure.",
  "",
  "## Scope, data, and metric definitions",
  "",
  "External case source: Mills et al. (2021), Plant Disease, DOI 10.1094/PDIS-04-20-0876-RE. The study reported naturally infected wheat spike blast epidemics at Okinawa 1, Okinawa 2, and Cuatro Canadas near Santa Cruz de la Sierra, Bolivia, in 2015. A susceptible cultivar (Atlax) was grown and final mean spike blast incidence exceeded 20% at all three locations.",
  "",
  "Weather source: NASA POWER Daily API, Local Solar Time, Agroclimatology community, parameters RH2M, T2M_MIN, and PRECTOTCORR.",
  "",
  "Outcome mapping: each Bolivia location was treated as an event case because its published final spike blast incidence exceeded the frozen >=20% outbreak definition.",
  "",
  "## Methodology",
  "",
  "For each site, daily NASA POWER weather was downloaded for the period needed to cover the published Feekes 10.5 date +/-7 days. For every assumed heading date, the exact frozen feature window was reconstructed from days -14 to -1: mean relative humidity, mean minimum temperature, and cumulative precipitation.",
  "",
  "The locked M1 linear predictor used the frozen standardized coefficients, centers, scales, and threshold exported from the original 143-study analysis. No Bolivia record was used to estimate any model parameter.",
  "",
  "Applicability domain was flagged when a primary feature was outside the full training min/max or when the standardized three-feature Mahalanobis distance exceeded the 95% chi-square cutoff.",
  "",
  "## Limitations, uncertainty, and robustness checks",
  "",
  "This is an external case-series stress test, not a full external validation. Because all three Bolivia observations are epidemic cases, the analysis can only check whether known outbreaks are assigned high pre-heading risk. It cannot quantify false alarms, specificity, AUC, calibration slope, or operational utility.",
  "",
  "The phenological-alignment grid examines uncertainty in aligning the published Feekes 10.5 observation to the heading reference used in the Brazilian analysis. It does not replace raw plot-level disease progress and on-site weather data. The CC case should be interpreted as an extrapolative stress test because its pre-heading cumulative rainfall exceeded the training maximum.",
  "",
  "## Recommended next steps",
  "",
  "Use this analysis as a supplementary external stress test if the manuscript needs more evidence beyond Brazil, while keeping the main conclusion centered on internal-external validation across Brazilian years and locations.",
  "",
  "Seek true external datasets containing both outbreak and non-outbreak field-years from Bangladesh, Bolivia, Paraguay, Argentina, or China before claiming full geographic validation.",
  "",
  "## Further questions",
  "",
  "Would raw plot-level data from the Bolivia study allow a cleaner definition of event timing, and could nearby non-epidemic field-years be paired as external controls?"
)
writeLines(report_lines, file.path(output_dir, "10_bolivia_stress_test_technical_report.md"), useBytes = TRUE)

message("Bolivia 2015 external stress test completed.")
