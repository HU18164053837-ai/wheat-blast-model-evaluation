options(stringsAsFactors = FALSE)

root <- "."
disease_path <- file.path(root, "data", "raw", "01_disease_field_studies.csv")
weather_path <- file.path(root, "data", "raw", "02_daily_weather.csv")
out_dir <- file.path(root, "results", "seasonality")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(disease_path, check.names = FALSE)
w <- read.csv(weather_path, check.names = FALSE)
d$heading_date <- as.Date(d$heading, format = "%d-%m-%Y")
d$heading_doy <- as.integer(format(d$heading_date, "%j"))
d$outbreak <- as.integer(d$inc_mean >= 20)
d$site_year <- paste(d$location, d$year, sep = "|")
d$domain_group <- ifelse(d$location == "Patos de Minas", "Patos de Minas", "Other locations")
w$weather_date <- as.Date(w$YYYYMMDD)

j <- merge(w, d[, c("study", "heading_date")], by = "study", all.x = TRUE, sort = FALSE)
j$relative_day <- as.integer(j$weather_date - j$heading_date)
j <- j[j$relative_day >= -14 & j$relative_day <= -1, ]
stopifnot(all(table(j$study) == 14))

parts <- split(j, j$study)
features <- do.call(rbind, lapply(parts, function(x) data.frame(
  study = x$study[1],
  rh_mean = mean(x$RH2M),
  tmin_mean = mean(x$T2M_MIN),
  rain_sum = sum(x$PRECTOTCORR)
)))
dat <- merge(d, features, by = "study", all.x = TRUE, sort = FALSE)
dat <- dat[order(dat$study), ]
stopifnot(nrow(dat) == 143, sum(dat$outbreak) == 78, sum(dat$location == "Patos de Minas") == 103)

qtxt <- function(x) sprintf("%.1f (%.1f-%.1f)", median(x), quantile(x, .25), quantile(x, .75))
group_summary <- do.call(rbind, lapply(split(dat, dat$domain_group), function(x) data.frame(
  group = x$domain_group[1], n = nrow(x), outbreaks = sum(x$outbreak),
  outbreak_percent = 100 * mean(x$outbreak), locations = length(unique(x$location)),
  years = length(unique(x$year)), location_year_clusters = length(unique(x$site_year)),
  heading_DOY_median_IQR = qtxt(x$heading_doy), tmin_C_median_IQR = qtxt(x$tmin_mean),
  incidence_percent_median_IQR = qtxt(x$inc_mean)
)))
write.csv(group_summary, file.path(out_dir, "70_patos_vs_other_summary.csv"), row.names = FALSE)

loc_summary <- do.call(rbind, lapply(split(dat, dat$location), function(x) data.frame(
  location = x$location[1], n = nrow(x), outbreaks = sum(x$outbreak),
  outbreak_percent = 100 * mean(x$outbreak), years = length(unique(x$year)),
  location_year_clusters = length(unique(x$site_year)),
  heading_DOY_min = min(x$heading_doy), heading_DOY_max = max(x$heading_doy),
  heading_DOY_span = max(x$heading_doy) - min(x$heading_doy)
)))
loc_summary <- loc_summary[order(-loc_summary$n), ]
write.csv(loc_summary, file.path(out_dir, "71_location_sampling_structure.csv"), row.names = FALSE)

sy_summary <- do.call(rbind, lapply(split(dat, dat$site_year), function(x) data.frame(
  location = x$location[1], year = x$year[1], site_year = x$site_year[1], n = nrow(x),
  outbreaks = sum(x$outbreak), heading_DOY_min = min(x$heading_doy),
  heading_DOY_max = max(x$heading_doy), heading_DOY_span = max(x$heading_doy) - min(x$heading_doy)
)))
sy_summary <- sy_summary[order(sy_summary$location, sy_summary$year), ]
write.csv(sy_summary, file.path(out_dir, "72_location_year_sequential_planting.csv"), row.names = FALSE)

safe_cor <- function(x, y) {
  z <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  c(rho = unname(z$estimate), p = z$p.value)
}
assoc_rows <- list()
for (g in c("All studies", "Patos de Minas", "Other locations")) {
  x <- if (g == "All studies") dat else dat[dat$domain_group == g, ]
  c1 <- safe_cor(x$heading_doy, x$tmin_mean)
  c2 <- safe_cor(x$heading_doy, x$inc_mean)
  c3 <- safe_cor(x$tmin_mean, x$inc_mean)
  fit <- lm(tmin_mean ~ heading_doy, data = x)
  assoc_rows[[g]] <- data.frame(
    group = g, n = nrow(x), rho_DOY_Tmin = c1["rho"], p_DOY_Tmin = c1["p"],
    Tmin_change_C_per_10d = 10 * coef(fit)["heading_doy"], R2_DOY_Tmin = summary(fit)$r.squared,
    rho_DOY_incidence = c2["rho"], p_DOY_incidence = c2["p"],
    rho_Tmin_incidence = c3["rho"], p_Tmin_incidence = c3["p"]
  )
}
assoc <- do.call(rbind, assoc_rows)
write.csv(assoc, file.path(out_dir, "73_seasonality_associations.csv"), row.names = FALSE)

scale_df <- function(x, cols) {
  z <- x
  for (nm in cols) z[[paste0(nm, "_z")]] <- as.numeric(scale(z[[nm]]))
  z
}
coef_extract <- function(fit, group, model) {
  sm <- summary(fit)$coefficients
  terms <- intersect(rownames(sm), c("rh_mean_z", "tmin_mean_z", "rain_sum_z", "heading_doy_z"))
  data.frame(group = group, model = model, term = terms,
             estimate = sm[terms, "Estimate"], se = sm[terms, "Std. Error"],
             odds_ratio = exp(sm[terms, "Estimate"]),
             ci_low = exp(sm[terms, "Estimate"] - 1.96 * sm[terms, "Std. Error"]),
             ci_high = exp(sm[terms, "Estimate"] + 1.96 * sm[terms, "Std. Error"]),
             p = sm[terms, "Pr(>|z|)"], row.names = NULL)
}
coef_rows <- list()
for (g in c("All studies", "Patos de Minas", "Other locations")) {
  x <- if (g == "All studies") dat else dat[dat$domain_group == g, ]
  x <- scale_df(x, c("rh_mean", "tmin_mean", "rain_sum", "heading_doy"))
  fits <- list(
    M1 = glm(outbreak ~ rh_mean_z + tmin_mean_z + rain_sum_z, family = binomial(), data = x),
    M1_plus_heading_DOY = glm(outbreak ~ rh_mean_z + tmin_mean_z + rain_sum_z + heading_doy_z,
                              family = binomial(), data = x)
  )
  for (m in names(fits)) coef_rows[[paste(g, m)]] <- coef_extract(fits[[m]], g, m)
}
coef_table <- do.call(rbind, coef_rows)
write.csv(coef_table, file.path(out_dir, "74_doy_adjusted_logistic_coefficients.csv"), row.names = FALSE)

auc_rank <- function(y, p) {
  pos <- p[y == 1]; neg <- p[y == 0]
  if (!length(pos) || !length(neg)) return(NA_real_)
  (sum(rank(c(pos, neg))[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) /
    (length(pos) * length(neg))
}
clip <- function(p) pmin(pmax(p, 1e-6), 1 - 1e-6)
loyo_predict <- function(x, features, label) {
  p <- rep(NA_real_, nrow(x))
  for (yr in sort(unique(x$year))) {
    tr <- x$year != yr; te <- !tr
    mus <- sapply(x[tr, features, drop = FALSE], mean)
    sds <- sapply(x[tr, features, drop = FALSE], sd); sds[sds == 0] <- 1
    xtr <- as.data.frame(scale(x[tr, features, drop = FALSE], center = mus, scale = sds))
    xte <- as.data.frame(scale(x[te, features, drop = FALSE], center = mus, scale = sds))
    names(xtr) <- names(xte) <- features
    fit <- suppressWarnings(glm(x$outbreak[tr] ~ ., family = binomial(), data = xtr))
    p[te] <- clip(suppressWarnings(predict(fit, newdata = xte, type = "response")))
  }
  data.frame(study = x$study, year = x$year, outcome = x$outbreak, model = label, probability = p)
}
patos <- dat[dat$location == "Patos de Minas", ]
patos_pred <- rbind(
  loyo_predict(patos, c("rh_mean", "tmin_mean", "rain_sum"), "M1"),
  loyo_predict(patos, c("rh_mean", "tmin_mean", "rain_sum", "heading_doy"), "M1 + heading DOY")
)
patos_metrics <- do.call(rbind, lapply(split(patos_pred, patos_pred$model), function(x) data.frame(
  model = x$model[1], n = nrow(x), events = sum(x$outcome), AUC = auc_rank(x$outcome, x$probability),
  Brier = mean((x$probability - x$outcome)^2),
  log_loss = -mean(x$outcome * log(x$probability) + (1 - x$outcome) * log(1 - x$probability))
)))
write.csv(patos_pred, file.path(out_dir, "75_patos_loyo_predictions_with_doy.csv"), row.names = FALSE)
write.csv(patos_metrics, file.path(out_dir, "76_patos_loyo_metrics_with_doy.csv"), row.names = FALSE)

sensitivity_note <- data.frame(
  quantity = c("Patos share of records", "Other-location median records per site", "Patos location-years",
               "Patos median plantings per location-year", "Patos maximum plantings in one location-year",
               "Other-site-years with one record"),
  value = c(mean(dat$location == "Patos de Minas"), median(loc_summary$n[loc_summary$location != "Patos de Minas"]),
            sum(sy_summary$location == "Patos de Minas"), median(sy_summary$n[sy_summary$location == "Patos de Minas"]),
            max(sy_summary$n[sy_summary$location == "Patos de Minas"]),
            sum(sy_summary$n == 1 & sy_summary$location != "Patos de Minas"))
)
write.csv(sensitivity_note, file.path(out_dir, "77_design_diagnostic_key_numbers.csv"), row.names = FALSE)

audit <- data.frame(
  check = c("n_records", "n_outbreaks", "patos_n", "complete_primary_features", "patos_predictions_complete"),
  observed = c(nrow(dat), sum(dat$outbreak), sum(dat$location == "Patos de Minas"),
               sum(complete.cases(dat[, c("rh_mean", "tmin_mean", "rain_sum", "heading_doy")])),
               sum(is.finite(patos_pred$probability))),
  expected = c(143, 78, 103, 143, 206)
)
audit$pass <- as.character(audit$observed) == as.character(audit$expected)
write.csv(audit, file.path(out_dir, "78_seasonality_audit.csv"), row.names = FALSE)
stopifnot(all(audit$pass))

cat("Seasonality diagnostic completed\n")
print(group_summary)
print(assoc)
print(patos_metrics)
