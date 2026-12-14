if (.Platform$OS.type == "windows")
  windowsFonts(Arial=windowsFont("TT Arial"))
src <- "results/main"
r <- function(x) read.csv(file.path(src, x), check.names = FALSE)
loc <- r("48_location_transport_diagnostics.csv"); domain <- r("50_applicability_domain_summary.csv")
COL <- c(ink="#24343D", navy="#3E6B89", sky="#8EB9C7", teal="#5A9F91",
         mint="#CFE4DD", coral="#D98C79", peach="#F2D5CA", sand="#E8D7AF",
         grey="#7D8B91", light="#E7ECEE", pale_blue="#DCEAF0", white="#FFFFFF")
tag <- function(x) mtext(x,side=3,line=1.15,adj=0,font=2,cex=1.47,col=COL["ink"])
title_small <- function(x) mtext(x,side=3,line=-.05,adj=.5,font=2,cex=1.15,col=COL["ink"])
draw2 <- function() {
  location_label <- function(x) {
    x <- iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT")
    x[is.na(x)] <- loc$location[is.na(x)]
    x
  }
  layout(matrix(1:2,1,2),widths=c(1.15,.85))
  par(mar=c(4.2,5.8,2.7,.8),mgp=c(2.4,.72,0),tcl=-.22,las=1,family="Arial",cex.axis=1.06,cex.lab=1.15,col.axis=COL["ink"],col.lab=COL["ink"],fg=COL["ink"],bty="l")
  z<-loc[order(loc$brier),]; yy<-seq_len(nrow(z));plot(z$brier,yy,type="n",yaxt="n",xlim=c(0,.78),xlab="Location Brier score",ylab="")
  segments(0,yy,z$brier,yy,lwd=5,col=COL["pale_blue"]);points(z$brier,yy,pch=21,bg=COL["navy"],col="white",cex=.65+.12*sqrt(z$n))
  axis(2,yy,location_label(z$location),las=1,cex.axis=.91,tick=FALSE);tag("a");title_small("Held-out error by location")
  par(mar=c(4.2,4.6,2.7,.8),mgp=c(2.4,.72,0),tcl=-.22,las=1,family="Arial",cex.axis=1.06,cex.lab=1.15,col.axis=COL["ink"],col.lab=COL["ink"],fg=COL["ink"],bty="l"); d<-domain[order(domain$outside_domain),];xx<-1:2
  plot(xx,d$brier,type="n",xaxt="n",ylim=c(0,.31),xlim=c(.5,2.5),xlab="",ylab="Brier score");
  cc<-c(COL["teal"],COL["coral"]);segments(xx,0,xx,d$brier,lwd=9,col=adjustcolor(cc,.32));points(xx,d$brier,pch=16,cex=1.15,col=cc)
  text(xx,d$brier+.016,sprintf("%.3f",d$brier),cex=.95,col=COL["ink"]);axis(1,xx,paste0(ifelse(d$outside_domain,"Outside","Inside"),"\n(n = ",d$n,")"),tick=FALSE,cex.axis=.95)
  tag("b");title_small("Applicability domain")
}
stopifnot(nrow(loc) == 11, nrow(domain) == 2)
png("figures/main/Figure2.png", width=183/25.4, height=92/25.4, units="in",
    res=300, family="Arial", pointsize=8, bg="white")
draw2()
dev.off()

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
      family = "sans", ps = base_size)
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
      family = "sans", ps = base_size)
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
    family = "sans",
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
vector_plot("figures/main/Figure2", draw2, 92/25.4, 8)
vector_plot("figures/supplementary/FigureS1", plot_shift, 4.8)
vector_plot("figures/supplementary/FigureS2", plot_threshold, 4.8)
vector_plot("figures/supplementary/FigureS3", plot_s3, height_in)
