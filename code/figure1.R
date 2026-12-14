#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript Figure1_revised_50pct_font.R <results_main_dir> <output_dir>")
}

src <- normalizePath(args[[1]], mustWork = TRUE)
out <- normalizePath(args[[2]], mustWork = TRUE)

read_result <- function(name) {
  read.csv(file.path(src, name), check.names = FALSE)
}

perf <- read_result("24_nested_performance.csv")
boot <- read_result("26_cluster_bootstrap_ci.csv")
paired <- read_result("27_paired_model_differences.csv")

COL <- c(
  ink = "#24343D", navy = "#3E6B89", coral = "#D98C79",
  grey = "#7D8B91", white = "#FFFFFF"
)
scheme_cols <- setNames(unname(COL[c("navy", "coral")]), c("LOYO", "LOLO"))

main_models <- c("M1_logistic", "M2_elastic_net", "M3_random_forest")
model_ids <- c("M1", "M2", "M3")
mm <- perf[
  perf$calibration == "raw" & perf$model %in% main_models,
]

metric_ci <- function(metric) {
  value <- matrix(NA_real_, 2, 3, dimnames = list(c("LOYO", "LOLO"), main_models))
  lower <- upper <- value
  for (scheme in rownames(value)) {
    for (model in colnames(value)) {
      value[scheme, model] <- mm[[metric]][mm$scheme == scheme & mm$model == model]
      z <- boot[
        boot$scheme == scheme & boot$model == model &
          boot$calibration == "raw" & boot$metric == metric,
      ]
      lower[scheme, model] <- z$ci_low
      upper[scheme, model] <- z$ci_high
    }
  }
  list(value = value, lower = lower, upper = upper)
}

panel_tag <- function(label) {
  usr <- par("usr")
  mtext(label, side = 3, line = 0.52, at = usr[1] - 0.06 * diff(usr[1:2]), font = 2,
        cex = 1.58, col = COL[["ink"]])
}

panel_title <- function(label) {
  mtext(label, side = 3, line = 0.02, adj = 0.5, font = 2,
        cex = 1.35, col = COL[["ink"]])
}

draw_model_axis <- function(x) {
  axis(1, x, labels = FALSE, tick = FALSE)
  mtext(model_ids, side = 1, at = x, line = 0.8, cex = 0.95, font = 2)
  mtext(c("Logistic", "Elastic net", "Random forest"), side = 1,
        at = x, line = 1.9, cex = 0.91)
  mtext("regression", side = 1, at = x[1], line = 2.9, cex = 0.91)
}

draw_figure1 <- function() {
  layout(rbind(c(4,4,4),1:3), widths = c(1, 1, 1.10), heights = c(0.13,0.87))

  par(
    mar = c(4.2, 5.4, 4.4, 0.8), oma = c(0.2, 0.2, 0.2, 0.2),
    mgp = c(3.5, 0.8, 0), tcl = -0.25, las = 1, family = "Arial",
    cex.axis = 1.32, cex.lab = 1.42, col.axis = COL[["ink"]],
    col.lab = COL[["ink"]], fg = COL[["ink"]], bty = "l"
  )

  auc <- metric_ci("roc_auc")
  x <- 1:3
  plot(
    NA, xlim = c(0.65, 3.35), ylim = c(0.20, 1.0), xaxt = "n",
    xlab = "", ylab = "ROC AUC"
  )
  draw_model_axis(x)
  abline(h = 0.5, lty = 3, lwd = 0.6, col = COL[["grey"]])
  for (i in 1:2) {
    xx <- x + c(-0.10, 0.10)[i]
    segments(xx, auc$lower[i, ], xx, auc$upper[i, ], lwd = 1.95, col = scheme_cols[i])
    points(xx, auc$value[i, ], pch = 16, cex = 1.65, col = scheme_cols[i])
  }
  panel_tag("a")
  panel_title("Discrimination")

  par(
    mar = c(4.2, 5.8, 4.4, 0.8), mgp = c(4.0, 0.8, 0),
    cex.axis = 1.32, cex.lab = 1.42
  )
  brier <- metric_ci("brier")
  plot(
    NA, xlim = c(0.65, 3.35), ylim = c(0.08, 0.44), xaxt = "n",
    xlab = "", ylab = "Brier score"
  )
  draw_model_axis(x)
  for (i in 1:2) {
    xx <- x + c(-0.10, 0.10)[i]
    segments(xx, brier$lower[i, ], xx, brier$upper[i, ], lwd = 1.95, col = scheme_cols[i])
    points(xx, brier$value[i, ], pch = 16, cex = 1.65, col = scheme_cols[i])
  }
  panel_tag("b")
  panel_title("Probabilistic error")

  comparison <- paired[
    paired$calibration == "raw" & paired$metric == "roc_auc_difference",
  ]
  labels <- paste(
    comparison$scheme,
    ifelse(comparison$candidate == "M2_elastic_net", "M2 - M1", "M3 - M1")
  )
  y <- rev(seq_len(nrow(comparison)))
  par(
    mar = c(4.2, 8.5, 4.4, 0.8), mgp = c(2.6, 0.8, 0),
    cex.axis = 1.32, cex.lab = 1.26
  )
  plot(
    comparison$estimate, y, xlim = c(-0.40, 0.13),
    ylim = c(0.5, nrow(comparison) + 0.5), yaxt = "n",
    xlab = "Paired difference in ROC AUC", ylab = "", pch = 16, cex = 1.60,
    col = scheme_cols[comparison$scheme]
  )
  segments(
    comparison$ci_low, y, comparison$ci_high, y,
    lwd = 2.05, col = scheme_cols[comparison$scheme]
  )
  abline(v = 0, lty = 3, lwd = 0.6, col = COL[["grey"]])
  axis(2, y, labels, las = 1, cex.axis = 1.02)
  panel_tag("c")
  panel_title("Model contrasts")
  par(mar=rep(0,4))
  plot.new()
  legend("center", legend=names(scheme_cols), col=scheme_cols,
         pch=16, bty="n", horiz=TRUE, cex=1.50, text.col=COL[["ink"]])
}

width_mm <- 183
height_mm <- 92
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4

if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(
    file.path(out, "Figure1_revised.svg"), width = width_in,
    height = height_in, pointsize = 8
  )
} else {
  svg(
    file.path(out, "Figure1_revised.svg"), width = width_in,
    height = height_in, family = "Arial", pointsize = 8
  )
}
draw_figure1()
dev.off()

cairo_pdf(
  file.path(out, "Figure1_revised.pdf"), width = width_in,
  height = height_in, family = "Arial", pointsize = 8
)
draw_figure1()
dev.off()

png(
  file.path(out, "Figure1_revised_600dpi.png"), width = width_in,
  height = height_in, units = "in", res = 600, type = "cairo",
  family = "Arial", pointsize = 8, bg = "white"
)
draw_figure1()
dev.off()

png(
  file.path(out, "Figure1_revised_preview.png"), width = 6.21,
  height = 6.21 * height_in / width_in, units = "in", res = 300, type = "cairo",
  family = "Arial", pointsize = 8 * 6.21 / width_in, bg = "white"
)
draw_figure1()
dev.off()

cat("Figure 1 exported from locked analysis results.\n")
