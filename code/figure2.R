dir.create("figures/main",recursive=TRUE,showWarnings=FALSE)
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
