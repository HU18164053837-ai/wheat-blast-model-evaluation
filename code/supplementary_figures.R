if (.Platform$OS.type == "windows")
  windowsFonts(Arial=windowsFont("TT Arial"))
out_dir <- "figures/supplementary"
shift_metrics <- read.csv("results/sensitivity/61_heading_date_error_metrics.csv")
threshold_metrics <- read.csv("results/sensitivity/63_outbreak_threshold_metrics.csv")
shift_values <- sort(unique(shift_metrics$value))
threshold_values <- sort(unique(threshold_metrics$value))
cols <- c(LOYO = "#0072B2", LOLO = "#D55E00")
fig_width_mm = 183
base_size = 9
plot_shift <- function() {
  par(mar = c(4.3, 4.6, 1.0, 0.6), mgp = c(2.6, 0.8, 0), las = 1,
      family = "Arial", ps = base_size)
  plot(range(shift_values), range(shift_metrics$roc_auc), type = "n",
       xlab = "Assumed heading-date error (days)", ylab = "ROC AUC", xaxt = "n")
  axis(1, at = shift_values)
  abline(v = 0, lty = 3, col = "grey55")
  for (s in names(cols)) {
    z <- shift_metrics[shift_metrics$scheme == s, ]; z <- z[order(z$value), ]
    lines(z$value, z$roc_auc, type = "b", pch = ifelse(s == "LOYO", 16, 17),
          lwd = 2, col = cols[s])
  }
  legend("bottomleft", legend = names(cols), col = cols, pch = c(16, 17), lwd = 2, bty = "n")
}
plot_threshold <- function() {
  par(mar = c(4.3, 4.6, 1.0, 0.6), mgp = c(2.6, 0.8, 0), las = 1,
      family = "Arial", ps = base_size)
  plot(range(threshold_values), range(threshold_metrics$roc_auc), type = "n",
       xlab = "Outbreak threshold (incidence, %)", ylab = "ROC AUC", xaxt = "n")
  axis(1, at = threshold_values)
  abline(v = 20, lty = 3, col = "grey55")
  for (s in names(cols)) {
    z <- threshold_metrics[threshold_metrics$scheme == s, ]; z <- z[order(z$value), ]
    lines(z$value, z$roc_auc, type = "b", pch = ifelse(s == "LOYO", 16, 17),
          lwd = 2, col = cols[s])
  }
  legend("bottomright", legend = names(cols), col = cols, pch = c(16, 17), lwd = 2, bty = "n")
}
for (i in 1:2) {
  png(file.path(out_dir, paste0("FigureS", i, ".png")), width=183/25.4,
      height=4.8, units="in", res=300, bg="white")
  if (i == 1) plot_shift() else plot_threshold()
  dev.off()
}

input <- "results/sensitivity/64_location_performance_influence.csv"
dat <- read.csv(input, fileEncoding = "UTF-8", check.names = FALSE)
stopifnot(nrow(dat) == 11L, all(c("location", "delta_brier_when_removed") %in% names(dat)))

dat$label <- dat$location
dat$label[grepl("^Campo Mour", dat$location)] <- "Campo Mourao"
dat$label[grepl("^Itaber", dat$location)] <- "Itabera"
if (anyNA(dat$label)) stop("Unmapped location label")
dat <- dat[order(dat$delta_brier_when_removed), ]

plot_s3 <- function() {
  op <- par(
    mar = c(4.8, 7.3, 0.5, 0.7),
    mgp = c(2.8, 0.8, 0),
    las = 1,
    family = "Arial",
    ps = 10,
    xaxs = "i",
    yaxs = "i"
  )
  on.exit(par(op))
  y <- seq_len(nrow(dat))
  x <- dat$delta_brier_when_removed
  lim <- range(c(x, 0))
  pad <- diff(lim) * 0.10
  lim <- lim + c(-pad, pad)
  plot(
    x, y,
    type = "n",
    xlim = lim,
    ylim = c(0.4, nrow(dat) + 0.6),
    yaxt = "n",
    ylab = "",
    xlab = "Change in pooled Brier score after removing location",
    bty = "l"
  )
  axis(2, at = y, labels = dat$label, tick = FALSE, line = -0.2, cex.axis = 0.90)
  abline(v = 0, lty = 3, col = "#8C8C8C", lwd = 0.8)
  segments(0, y, x, y, col = "#73B8AA", lwd = 3, lend = "round")
  points(x, y, pch = 21, bg = "#2A8F7E", col = "white", cex = 1.15, lwd = 0.5)
}

width_in <- 183 / 25.4
height_in <- 120 / 25.4

png(file.path(out_dir, "FigureS3.png"), width = width_in, height = height_in,
    units = "in", res = 300, bg = "white")
plot_s3()
dev.off()

# Additional vector exports of the same panels.
vector_plot <- function(stem, draw, height, pointsize=12) {
  width <- 183/25.4
  svglite::svglite(paste0(stem, ".svg"), width, height, pointsize=pointsize)
  draw()
  dev.off()
  cairo_pdf(paste0(stem, ".pdf"), width, height, pointsize=pointsize)
  draw()
  dev.off()
}
vector_plot("figures/supplementary/FigureS1", plot_shift, 4.8)
vector_plot("figures/supplementary/FigureS2", plot_threshold, 4.8)
vector_plot("figures/supplementary/FigureS3", plot_s3, height_in)
