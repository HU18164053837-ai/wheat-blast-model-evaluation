options(stringsAsFactors = FALSE)

root <- "."
src <- file.path(root, "results", "main")
out <- file.path(root, "figures", "main")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
r <- function(x) read.csv(file.path(src, x), check.names = FALSE)
emerson_fig1 <- file.path(out, "Figure1_workflow_from_Emerson.png")
if (!file.exists(emerson_fig1)) stop("Emerson's supplied Figure 1 was not found: ", emerson_fig1)
if (!requireNamespace("png", quietly = TRUE)) stop("Package 'png' is required to preserve and minimally update Emerson's Figure 1.")
emerson_fig1_raster <- png::readPNG(emerson_fig1)
model_body_patch <- emerson_fig1_raster[570:576, 196:478, , drop = FALSE]
uncertainty_body_patch <- emerson_fig1_raster[570:576, 550:821, , drop = FALSE]

perf <- r("24_nested_performance.csv"); boot <- r("26_cluster_bootstrap_ci.csv")
paired <- r("27_paired_model_differences.csv"); cal <- r("30_calibration_bins.csv")
loc <- r("48_location_transport_diagnostics.csv"); domain <- r("50_applicability_domain_summary.csv")
cost <- r("51_cost_loss_scenario.csv"); cost_ci <- r("52_cost_loss_cluster_bootstrap.csv")
cont <- r("45_continuous_incidence_metrics.csv"); cont_ci <- r("46_continuous_incidence_cluster_bootstrap.csv")
stab <- r("54_stability_summary.csv")
sens <- r("42_sensitivity_extension_metrics.csv")

COL <- c(ink="#24343D", navy="#3E6B89", sky="#8EB9C7", teal="#5A9F91",
         mint="#CFE4DD", coral="#D98C79", peach="#F2D5CA", sand="#E8D7AF",
         grey="#7D8B91", light="#E7ECEE", pale_blue="#DCEAF0", white="#FFFFFF")
scheme_cols <- setNames(unname(COL[c("navy","coral")]), c("LOYO","LOLO"))

open_devices <- function(stem, width_mm, height_mm, draw) {
  w <- width_mm/25.4; h <- height_mm/25.4
  if (requireNamespace("svglite", quietly=TRUE)) {
    svglite::svglite(file.path(out,paste0(stem,".svg")), width=w,height=h,pointsize=8)
  } else svg(file.path(out,paste0(stem,".svg")),width=w,height=h,family="Arial",pointsize=8)
  draw(); dev.off()
  cairo_pdf(file.path(out,paste0(stem,".pdf")),width=w,height=h,family="Arial",pointsize=8); draw(); dev.off()
  # Base Windows devices are used because ragg cannot reliably open non-ASCII paths on some systems.
  tiff(file.path(out,paste0(stem,".tiff")),width=w,height=h,units="in",res=600,compression="lzw",
       family="Arial",pointsize=8,bg="white"); draw(); dev.off()
  png(file.path(out,paste0(stem,"_preview.png")),width=w,height=h,units="in",res=300,
      family="Arial",pointsize=8,bg="white"); draw(); dev.off()
}

base_par <- function(mfrow=c(1,1), mar=c(3.5,3.8,2.0,.8), oma=c(.2,.2,.2,.2)) {
  par(mfrow=mfrow,mar=mar,oma=oma,mgp=c(2.0,.58,0),tcl=-.22,las=1,family="Arial",
      cex.axis=.76,cex.lab=.82,col.axis=COL["ink"],col.lab=COL["ink"],fg=COL["ink"],bty="l")
}
tag <- function(x) mtext(x,side=3,line=1.15,adj=0,font=2,cex=1.05,col=COL["ink"])
title_small <- function(x) mtext(x,side=3,line=-.05,adj=.5,font=2,cex=.82,col=COL["ink"])
legend_shared <- function() legend("top",inset=c(0,-.12),xpd=NA,horiz=TRUE,bty="n",cex=.72,
                                   legend=c("LOYO","LOLO"),col=scheme_cols,pch=16,lty=1,lwd=1.6)

draw1 <- function() {
  par(mar=c(0,0,0,0),family="Arial"); plot.new(); plot.window(c(0,1),c(0,1),xaxs="i",yaxs="i")
  rasterImage(emerson_fig1_raster,0,0,1,1,interpolate=TRUE)
  # Preserve Emerson's composition and artwork. Only the two method statements made
  # obsolete by the code-review rerun are covered and replaced.
  rasterImage(model_body_patch,.143,.142,.349,.252,interpolate=TRUE)
  text(.246,.219,"Same three predictors",cex=.54,col="#2F215A")
  text(.246,.181,"M1 logistic regression",cex=.54,col="#2F2F35")
  text(.246,.146,"M2 elastic net | M3 random forest",cex=.50,col="#2F2F35")
  rasterImage(uncertainty_body_patch,.402,.142,.600,.252,interpolate=TRUE)
  text(.501,.219,"2,000 deployment-unit bootstraps",cex=.51,col="#26363A")
  text(.501,.181,"Years for LOYO; locations for LOLO",cex=.49,col="#26363A")
  text(.501,.146,"Paired model contrasts",cex=.53,col="#26363A")
}
open_devices("Fig1",183,103,draw1)

main_models <- c("M1_logistic","M2_elastic_net","M3_random_forest")
model_names <- c("M1\nLogistic","M2\nElastic net","M3\nRandom forest")
mm <- perf[perf$calibration=="raw" & perf$model %in% main_models,]

metric_ci <- function(metric) {
  val <- matrix(NA,2,3,dimnames=list(c("LOYO","LOLO"),main_models)); lo<-hi<-val
  for (s in rownames(val)) for (m in colnames(val)) {
    val[s,m] <- mm[[metric]][mm$scheme==s & mm$model==m]
    z <- boot[boot$scheme==s & boot$model==m & boot$calibration=="raw" & boot$metric==metric,]
    lo[s,m] <- z$ci_low; hi[s,m] <- z$ci_high
  }
  list(val=val,lo=lo,hi=hi)
}

draw2 <- function() {
  base_par(c(2,2),c(3.5,3.8,2.2,.8),oma=c(.2,.2,1.2,.2))
  auc <- metric_ci("roc_auc"); x<-1:3
  plot(NA,xlim=c(.65,3.35),ylim=c(.20,1),xaxt="n",xlab="",ylab="ROC AUC"); axis(1,x,model_names,tick=FALSE)
  abline(h=.5,lty=3,lwd=.6,col=COL["grey"])
  for(i in 1:2){xx<-x+c(-.10,.10)[i];segments(xx,auc$lo[i,],xx,auc$hi[i,],lwd=1.2,col=scheme_cols[i]);
    points(xx,auc$val[i,],pch=16,cex=1.05,col=scheme_cols[i])}; tag("a");title_small("Discrimination")
  legend("bottomleft",legend=names(scheme_cols),col=scheme_cols,pch=16,bty="n",horiz=TRUE,cex=.68)
  br <- metric_ci("brier")
  plot(NA,xlim=c(.65,3.35),ylim=c(.08,.44),xaxt="n",xlab="",ylab="Brier score"); axis(1,x,model_names,tick=FALSE)
  for(i in 1:2){xx<-x+c(-.10,.10)[i];segments(xx,br$lo[i,],xx,br$hi[i,],lwd=1.2,col=scheme_cols[i]);
    points(xx,br$val[i,],pch=16,cex=1.05,col=scheme_cols[i])}; tag("b");title_small("Probabilistic error")
  cc<-cal[cal$model=="M1_logistic" & cal$calibration=="raw",]
  plot(0:1,0:1,type="n",xlim=c(0,1),ylim=c(0,1),xlab="Mean predicted probability",ylab="Observed outbreak frequency")
  abline(0,1,lty=3,lwd=.6,col=COL["grey"])
  for(s in names(scheme_cols)){z<-cc[cc$scheme==s,];lines(z$predicted,z$observed,col=scheme_cols[s],lwd=1.5);points(z$predicted,z$observed,pch=16,col=scheme_cols[s],cex=.75)}
  tag("c");title_small("Calibration")
  pp<-paired[paired$calibration=="raw" & paired$metric=="roc_auc_difference",]
  labs<-paste(pp$scheme,ifelse(pp$candidate=="M2_elastic_net","M2 - M1","M3 - M1")); y<-rev(seq_len(nrow(pp)))
  plot(pp$estimate,y,xlim=c(-.40,.13),ylim=c(.5,nrow(pp)+.5),yaxt="n",xlab="Paired difference in ROC AUC",ylab="",pch=16,
       col=scheme_cols[pp$scheme]);segments(pp$ci_low,y,pp$ci_high,y,lwd=1.3,col=scheme_cols[pp$scheme]);abline(v=0,lty=3,lwd=.6,col=COL["grey"])
  axis(2,y,labs,las=1,cex.axis=.66);tag("d");title_small("Model contrasts")
}
open_devices("Fig2",183,124,draw2)

spread_labels <- function(y,min_gap=.035,lo=0,hi=1) {
  ord<-order(y); z<-y[ord]
  if(length(z)>1) for(i in 2:length(z)) z[i]<-max(z[i],z[i-1]+min_gap)
  if(max(z)>hi) z<-z-(max(z)-hi); if(min(z)<lo) z<-z+(lo-min(z))
  out<-numeric(length(y));out[ord]<-z;out
}

draw3 <- function() {
  location_label <- function(x) {
    x <- iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT")
    x[is.na(x)] <- loc$location[is.na(x)]
    x
  }
  layout(matrix(1:3,1,3),widths=c(1.05,.72,1.35))
  par(mar=c(3.5,4.5,2.1,.5),mgp=c(2.0,.58,0),tcl=-.22,las=1,family="Arial",cex.axis=.76,cex.lab=.82,col.axis=COL["ink"],col.lab=COL["ink"],fg=COL["ink"],bty="l")
  z<-loc[order(loc$brier),]; yy<-seq_len(nrow(z));plot(z$brier,yy,type="n",yaxt="n",xlim=c(0,.78),xlab="Location Brier score",ylab="")
  segments(0,yy,z$brier,yy,lwd=5,col=COL["pale_blue"]);points(z$brier,yy,pch=21,bg=COL["navy"],col="white",cex=.65+.12*sqrt(z$n))
  axis(2,yy,location_label(z$location),las=1,cex.axis=.65,tick=FALSE);tag("a");title_small("Held-out error by location")
  par(mar=c(3.5,3.5,2.1,.5),mgp=c(2.0,.58,0),tcl=-.22,las=1,family="Arial",cex.axis=.76,cex.lab=.82,col.axis=COL["ink"],col.lab=COL["ink"],fg=COL["ink"],bty="l"); d<-domain[order(domain$outside_domain),];xx<-1:2
  plot(xx,d$brier,type="n",xaxt="n",ylim=c(0,.31),xlim=c(.5,2.5),xlab="",ylab="Brier score");
  cc<-c(COL["teal"],COL["coral"]);segments(xx,0,xx,d$brier,lwd=9,col=adjustcolor(cc,.32));points(xx,d$brier,pch=16,cex=1.15,col=cc)
  text(xx,d$brier+.016,sprintf("%.3f",d$brier),cex=.68,col=COL["ink"]);axis(1,xx,paste0(ifelse(d$outside_domain,"Outside","Inside"),"\n(n = ",d$n,")"),tick=FALSE,cex.axis=.68)
  tag("b");title_small("Applicability domain")
  par(mar=c(3.5,3.8,2.1,.7),mgp=c(2.0,.58,0),tcl=-.22,las=1,family="Arial",cex.axis=.76,cex.lab=.82,col.axis=COL["ink"],col.lab=COL["ink"],fg=COL["ink"],bty="l"); x<-loc$mean_mahalanobis_sq;y<-loc$brier
  plot(x,y,pch=21,bg=COL["sky"],col=COL["ink"],cex=.75+.10*sqrt(loc$n),xlab=expression("Mean Mahalanobis "*D^2),ylab="Location Brier score",
       xlim=range(x)+c(-.04,.12)*diff(range(x)),ylim=range(y)+c(-.03,.13)*diff(range(y)))
  yl<-spread_labels(y,min_gap=.052,lo=par("usr")[3]+.02*diff(par("usr")[3:4]),hi=par("usr")[4]-.02*diff(par("usr")[3:4]))
  segments(x,y,x,yl,lwd=.4,col=COL["grey"]);text(x,yl,location_label(loc$location),pos=3,offset=.18,cex=.58,col=COL["ink"])
  tag("c");title_small("Error versus predictor-space distance")
}
open_devices("Fig3",183,91,draw3)

draw4 <- function() {
  base_par(c(2,2),c(3.5,5.1,2.2,.8),oma=c(.2,.2,.2,.2))
  models<-c("M1c_fractional_logit","M3c_random_forest"); mn<-c("Fractional logit","Random forest");x<-1:2
  plot(NA,xlim=c(.65,2.35),ylim=c(-.52,.66),xaxt="n",xlab="",ylab=expression("Outer-OOF "*R^2));axis(1,x,mn,tick=FALSE);abline(h=0,lty=3,lwd=.6,col=COL["grey"])
  for(i in 1:2){s<-names(scheme_cols)[i];v<-sapply(models,function(m)cont$r2_oof[cont$model==m & cont$scheme==s]);
    vlo<-sapply(models,function(m)cont_ci$ci_low[cont_ci$model==m & cont_ci$scheme==s & cont_ci$metric=="r2_oof"]);
    vhi<-sapply(models,function(m)cont_ci$ci_high[cont_ci$model==m & cont_ci$scheme==s & cont_ci$metric=="r2_oof"]);xx<-x+c(-.09,.09)[i];
    segments(xx,vlo,xx,vhi,lwd=1.2,col=scheme_cols[i]);points(xx,v,pch=16,cex=1.05,col=scheme_cols[i])};tag("a");title_small("Continuous incidence")
  legend("topleft",legend=names(scheme_cols),col=scheme_cols,pch=16,bty="n",horiz=TRUE,cex=.68)
  display_floor <- -1; yr<-c(display_floor,.75);plot(NA,xlim=c(.05,.95),ylim=yr,xlab="Cost/loss ratio (C/L)",ylab="Relative economic value");abline(h=0,lty=3,lwd=.6,col=COL["grey"])
  for(s in names(scheme_cols)){v<-cost[cost$scheme==s,];ci<-cost_ci[cost_ci$scheme==s,];lo<-pmax(ci$ci_low,display_floor);polygon(c(ci$cost_loss_ratio,rev(ci$cost_loss_ratio)),c(lo,rev(ci$ci_high)),col=adjustcolor(scheme_cols[s],.16),border=NA);lines(v$cost_loss_ratio,v$relative_economic_value,lwd=1.5,col=scheme_cols[s]);points(ci$cost_loss_ratio[ci$ci_low<display_floor],rep(display_floor,sum(ci$ci_low<display_floor)),pch=25,bg=scheme_cols[s],col=scheme_cols[s],cex=.55)}
  text(.95,-.94,"Lower CIs clipped at -1",adj=1,cex=.56,col=COL["grey"])
  tag("b");title_small("Decision value")
  cb<-stab[stab$component=="cluster_bootstrap_coefficient" & stab$term!="(Intercept)",];ord<-order(cb$estimate);yy<-1:nrow(cb);labs<-c(rain_sum="Rainfall",tmin_mean="Minimum temp.",rh_mean="Relative humidity")[cb$term[ord]]
  plot(cb$estimate[ord],yy,xlim=range(cb$lower,cb$upper),ylim=c(.5,nrow(cb)+.5),yaxt="n",xlab="Standardized coefficient",ylab="",pch=16,col=COL["teal"]);segments(cb$lower[ord],yy,cb$upper[ord],yy,lwd=1.5,col=COL["teal"]);abline(v=0,lty=3,lwd=.6,col=COL["grey"]);axis(2,yy,labs,las=1,cex.axis=.66);tag("c");title_small("Coefficient stability")
  ss<-sens[sens$analysis!="patos_internal_loyo",]; an<-c("rain_days_gt0","rain_days_ge1","rh90_days_replaces_mean_rh");labs<-c("Rain > 0","Rain >= 1 mm","RH >= 90% days")
  plot(NA,xlim=c(.7,3.3),ylim=c(.48,.88),xaxt="n",xlab="",ylab="ROC AUC");axis(1,1:3,labs,tick=FALSE);abline(h=.5,lty=3,lwd=.6,col=COL["grey"])
  for(i in 1:2){s<-names(scheme_cols)[i];v<-sapply(an,function(a)ss$roc_auc[ss$analysis==a & ss$scheme==s]);xx<-1:3+c(-.08,.08)[i];lines(xx,v,lwd=1.1,col=scheme_cols[i]);points(xx,v,pch=16,cex=.9,col=scheme_cols[i])};tag("d");title_small("Alternative weather summaries")
}
open_devices("Fig4",183,124,draw4)

derived <- file.path(root, "data", "derived")
dir.create(derived, recursive = TRUE, showWarnings = FALSE)
figure2_source <- merge(
  perf[perf$calibration == "raw" & perf$model %in% main_models,
       c("scheme", "model", "calibration", "n", "events", "roc_auc", "brier", "log_loss")],
  reshape(boot[boot$calibration == "raw" & boot$model %in% main_models,
               c("scheme", "model", "metric", "ci_low", "ci_high", "resampling_unit")],
          idvar = c("scheme", "model", "resampling_unit"), timevar = "metric", direction = "wide"),
  by = c("scheme", "model"), all.x = TRUE
)
write.csv(figure2_source, file.path(derived, "SourceData_Figure2.csv"), row.names = FALSE)
write.csv(loc, file.path(derived, "SourceData_Figure3_locations.csv"), row.names = FALSE)
write.csv(domain, file.path(derived, "SourceData_Figure3_domain.csv"), row.names = FALSE)
write.csv(merge(cont, cont_ci, by = c("scheme", "model"), suffixes = c("", "_bootstrap")),
          file.path(derived, "SourceData_Figure4_continuous.csv"), row.names = FALSE)
write.csv(merge(cost, cost_ci, by = c("scheme", "cost_loss_ratio"), suffixes = c("", "_bootstrap")),
          file.path(derived, "SourceData_Figure4_cost_loss.csv"), row.names = FALSE)
write.csv(stab, file.path(derived, "SourceData_Figure4_coefficients.csv"), row.names = FALSE)
write.csv(sens, file.path(derived, "SourceData_Figure4_sensitivity.csv"), row.names = FALSE)

write.csv(data.frame(figure=paste0("Fig",1:4),width_mm=183,height_mm=c(103,124,91,124),dpi=600,
                     formats="SVG; PDF; TIFF; PNG preview"),file.path(out,"figure_export_manifest.csv"),row.names=FALSE)
cat("Nature-style figures complete:",out,"\n")
