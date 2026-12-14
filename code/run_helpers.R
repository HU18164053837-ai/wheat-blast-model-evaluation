run <- function(script, ...) {
  message("Running ", script)
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(c("--vanilla", script, ...)))
  if (status != 0L) stop(script, " exited with status ", status)
}

stage_run <- function(mode, inputs) {
  root <- file.path("reproduced", mode)
  if (dir.exists(root)) stop("Move the existing ", root, " aside before rerunning.")
  stopifnot(dir.create(root, recursive = TRUE))
  for (item in inputs) {
    stopifnot(file.copy(item, root, recursive = TRUE))
  }
  message("Output: ", normalizePath(root))
  setwd(root)
}

render_outputs <- function() {
  for (folder in c("figures/main", "figures/supplementary", "tables"))
    stopifnot(dir.create(folder, recursive = TRUE))
  run("code/figure1.R", "results/main", "figures/main")
  run("code/figure2.R")
  run("code/supplementary_figures.R")
  run("code/tables.R")
  writeLines(c(capture.output(sessionInfo()),
    paste("Cairo:", capabilities("cairo")),
    vapply(c("randomForest","svglite"), function(p) paste(p,packageDescription(p)$Version), "")),
    "sessionInfo.txt")
}
