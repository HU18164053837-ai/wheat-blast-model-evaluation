m <- readRDS(file.path("results", "main", "models", "frozen_models_v1.rds"))
sc <- m$M1$model$scaler
co <- if (m$M1$model$type == "glm") coef(m$M1$model$fit) else c("(Intercept)"=m$M1$model$fit$intercept, m$M1$model$fit$coefficients)
out <- data.frame(
  item = c(names(co), paste0(names(sc$center), "_center"), paste0(names(sc$scale), "_scale"), "threshold_raw"),
  value = c(as.numeric(co), as.numeric(sc$center), as.numeric(sc$scale), m$M1$threshold_raw$threshold)
)
write.csv(out, file.path("results", "main", "locked_model_export.csv"), row.names=FALSE)
print(out)
