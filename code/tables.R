# Compute tables from numeric outputs; manuscript CSVs are not inputs.
read_main <- function(name) read.csv(file.path("results/main", name), fileEncoding="UTF-8")
save_table <- function(x, id) {
  stopifnot(!anyNA(x))
  write.csv(x, paste0("tables/Table", id, ".csv"), row.names=FALSE, fileEncoding="UTF-8")
}
d <- read_main("22_frozen_features_14d.csv")
stopifnot(nrow(d)==143, sum(d$outbreak)==78, length(unique(d$site_year))==42)
summ <- function(z, group, level) {
  q <- quantile(z$inc_mean, c(.5,.25,.75), names=FALSE)
  # Manuscript descriptive statistics were truncated, not rounded.
  q <- floor(q*10 + 1e-9)/10
  data.frame(Stratum=group, Level=level, n=nrow(z), Outbreaks=sum(z$outbreak),
             Proportion=floor(100*mean(z$outbreak))/100,
             Median=q[1], Q1=q[2], Q3=q[3])
}
by_group <- function(col, label) {
  groups <- split(d, d[[col]])
  do.call(rbind, lapply(names(groups), function(k) summ(groups[[k]], label, k)))
}
save_table(rbind(summ(d,"Overall","All studies"), by_group("location","Location"),
                 by_group("year","Year")), "1")

p <- read_main("24_nested_performance.csv")
ci <- read_main("26_cluster_bootstrap_ci.csv")
models <- c(M1_logistic="Logistic regression", M2_elastic_net="Elastic-net logistic regression",
            M3_random_forest="Random Forest")
p <- subset(p, calibration=="raw" & model %in% names(models))
p <- p[order(p$scheme, p$model),]
key <- function(z) paste(z$scheme, z$model)
stopifnot(nrow(p)==6, !anyDuplicated(key(p)))
interval <- function(m) {
  z <- ci[ci$metric==m & ci$calibration=="raw",]
  stopifnot(!anyDuplicated(key(z)))
  z <- z[match(key(p), key(z)),]
  stopifnot(max(abs(z$estimate-p[[m]])) < 1e-10)
  sprintf("%.3f (%.3f–%.3f)", p[[m]], z$ci_low, z$ci_high)
}
pair <- function(a,b) sprintf("%.2f / %.2f", a,b)
save_table(data.frame(Scheme=p$scheme, Model=unname(models[p$model]),
  ROC_AUC_95CI=interval("roc_auc"), PR_AUC=sprintf("%.2f",p$pr_auc),
  Brier_95CI=interval("brier"), Log_loss=sprintf("%.2f",p$log_loss),
  Sensitivity_Specificity=pair(p$sensitivity,p$specificity),
  Calibration_intercept_slope=pair(p$calibration_intercept,p$calibration_slope)), "2")

terms <- c("(Intercept)", "rain_sum", "rh_mean", "tmin_mean")
fit <- subset(read_main("31_final_model_parameters.csv"), model=="M1_logistic")
boot <- subset(read_main("54_stability_summary.csv"), component=="cluster_bootstrap_coefficient")
fit <- fit[match(terms,fit$term),]
boot <- boot[match(terms,boot$term),]
stopifnot(all(boot$n==2000), identical(fit$term, terms), identical(boot$term,terms))
save_table(data.frame(Term=c("Intercept","Cumulative rainfall","Mean relative humidity",
  "Mean minimum temperature"), Estimate=signif(fit$estimate,3), SE=signif(fit$std_error,3),
  Odds_ratio=signif(fit$odds_ratio,3), Bootstrap=signif(boot$estimate,3),
  Lower=signif(boot$lower,3), Upper=signif(boot$upper,3),
  Sign_consistency=floor(boot$sign_consistency*1000+0.5)/1000), "S3")
