options(stringsAsFactors = FALSE)
case_path <- file.path("results", "bolivia", "04_bolivia_case_level_summary.csv")
if (!file.exists(case_path)) stop("Run from the package root; Bolivia case summary not found.")
x <- read.csv(case_path, check.names = FALSE)
planting <- c(OK1 = "2015-04-15", OK2 = "2015-04-20", CC = "2015-05-08")
coordinates <- c(
  OK1 = "17 deg 14.55 min S; 62 deg 53.35 min W",
  OK2 = "17 deg 20.41 min S; 62 deg 52.60 min W",
  CC = "17 deg 26.48 min S; 62 deg 35.91 min W"
)
out <- data.frame(
  site = x$site,
  site_full = x$site_full,
  coordinates = unname(coordinates[x$site]),
  planting_date = unname(planting[x$site]),
  nominal_heading_date = x$heading_date_nominal,
  published_final_incidence_percent = x$final_incidence_percent,
  published_final_severity_percent = x$final_severity_percent,
  nasa_power_preheading_rh_percent = x$nominal_rh_mean,
  nasa_power_preheading_tmin_c = x$nominal_tmin_mean,
  nasa_power_preheading_rain_mm = x$nominal_rain_sum,
  locked_model_probability = x$nominal_probability,
  probability_range_heading_shift_pm7d = sprintf("%.3f-%.3f", x$min_probability_shift_pm7d, x$max_probability_shift_pm7d),
  nominal_outside_applicability_domain = x$nominal_outside_domain,
  disease_source_doi = "10.1094/PDIS-04-20-0876-RE",
  weather_source = "NASA POWER Daily API (LST; days -14 to -1)",
  stringsAsFactors = FALSE
)
dir.create(file.path("data", "derived"), recursive = TRUE, showWarnings = FALSE)
write.csv(out, file.path("data", "derived", "Table4_Bolivia_site_data_and_predictions.csv"), row.names = FALSE)
message("Table 4 source data written.")
