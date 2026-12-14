required <- c("randomForest", "svglite")
needed <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if (length(needed)) install.packages(needed, repos="https://cloud.r-project.org")
stopifnot(all(vapply(required, requireNamespace, logical(1), quietly=TRUE)), capabilities("cairo"))
message("Package check complete.")
