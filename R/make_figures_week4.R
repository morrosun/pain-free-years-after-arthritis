Sys.setlocale("LC_ALL", "C")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

w3 <- file.path(OUTPUT_ROOT, "week2", "week3")
outdir <- file.path(OUTPUT_ROOT, "week4", "figures")
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

main <- read.csv(file.path(w3,"main_convergence.csv"))
main <- main[!is.na(main$beta), ]   # MHAS has no exposure -> exclude from forest
meta <- read.csv(file.path(w3,"meta_random_effects.csv"))
sens <- read.csv(file.path(w3,"sensitivity_results.csv"))
Q <- read.csv(file.path(w3,"main_Q_estimates.csv"))

blues <- c("#2b6cb0","#4a90d9","#63a4e0","#7fb3e8")
GR <- "#444444"; GRID <- "#dddddd"

## ============ Fig 1: forest plot (two panels) ============
png(file.path(outdir,"Fig1_forest.png"), width=2000, height=1120, res=200, bg="white")
par(mfrow=c(1,2), mar=c(4.2,10.5,2.8,2.2), cex=0.92)

forest_panel <- function(est, lo, hi, labels, pooled, pooled_ci, xlab, maintitle, refline=0) {
  n <- length(labels)
  xr <- range(c(lo,hi,pooled_ci), na.rm=TRUE)
  pad <- diff(xr)*0.12; xr <- c(xr[1]-pad, xr[2]+pad)
  xtext <- xr[1] + diff(xr)*0.005
  par(xpd=NA)
  plot(NA, xlim=xr, ylim=c(n+1.4, 0.5), axes=FALSE, xlab="", ylab="", main=maintitle)
  abline(v=refline, col="#bbbbbb", lty=2)
  grid()
  for (i in 1:n) {
    y <- i
    segments(lo[i], y, hi[i], y, col=blues[((i-1)%%4)+1], lwd=2.2)
    segments(lo[i], y-0.10, lo[i], y+0.10, col=blues[((i-1)%%4)+1], lwd=2.2)
    segments(hi[i], y-0.10, hi[i], y+0.10, col=blues[((i-1)%%4)+1], lwd=2.2)
    points(est[i], y, pch=15, cex=1.25, col=blues[((i-1)%%4)+1])
    text(xtext, y, labels[i], adj=1, cex=0.9)
  }
  yp <- n+0.75
  segments(pooled_ci[1], yp, pooled_ci[2], yp, col="#c0392b", lwd=3)
  segments(pooled_ci[1], yp-0.12, pooled_ci[1], yp+0.12, col="#c0392b", lwd=3)
  segments(pooled_ci[2], yp-0.12, pooled_ci[2], yp+0.12, col="#c0392b", lwd=3)
  points(pooled, yp, pch=18, cex=1.9, col="#c0392b")
  text(xtext, yp, "Pooled (RE)", adj=1, cex=0.92, font=2)
  par(xpd=FALSE)
  axis(1)
  mtext(xlab, side=1, line=3.0, cex=0.95)
}

# panel A: beta
b <- main$beta; bse <- main$beta_se
lab <- main$cohort
forest_panel(b, b-1.96*bse, b+1.96*bse, lab,
             meta$est[meta$outcome=="beta_activity_deterioration"],
             c(meta$ci_lo[meta$outcome=="beta_activity_deterioration"],
               meta$ci_hi[meta$outcome=="beta_activity_deterioration"]),
             "log hazard ratio (per unit activity)",
             "A  Activity effect on deterioration transitions", refline=0)

# panel B: delta60
d <- main$delta60; dse <- main$delta60_se
forest_panel(d, d-1.96*dse, d+1.96*dse, c(lab,""),
             meta$est[meta$outcome=="delta_npms60_years"],
             c(meta$ci_lo[meta$outcome=="delta_npms60_years"],
               meta$ci_hi[meta$outcome=="delta_npms60_years"]),
             "difference in pain-free years at age 60",
             "B  Years without moderate-severe pain", refline=0)
dev.off()
cat("Fig1 done\n")

## ============ Fig 2: four-state transition diagram (HRS, age 65) ============
png(file.path(outdir,"Fig2_state_diagram.png"), width=1500, height=1150, res=200, bg="white")
plot(NA, xlim=c(0,10), ylim=c(0,8), axes=FALSE, xlab="", ylab="",
     main="Four-state Markov model: HRS transition intensities at age 65")
pos <- list(c(2.0,6.2), c(8.0,6.2), c(8.0,1.8), c(2.0,1.8))
names(pos) <- c("No pain","Mild","Moderate-severe","Death")
state_no <- c("No pain"=1,"Mild"=2,"Moderate-severe"=3,"Death"=4)
disp <- c("No pain"="No pain","Mild"="Mild",
          "Moderate-severe"="Moderate-\nsevere","Death"="Death")
cols <- c("#2b6cb0","#4a90d9","#e08a3c","#555555")
draw_circle <- function(ctr, r=1.15, bg, fg) {
  th <- seq(0, 2*pi, length.out=100)
  polygon(ctr[1]+r*cos(th), ctr[2]+r*sin(th), col=bg, border=fg, lwd=2.2)
}
for (i in seq_along(pos)) {
  draw_circle(pos[[i]], 1.15, adjustcolor(cols[i],alpha.f=0.25), cols[i])
  text(pos[[i]][1], pos[[i]][2], disp[names(pos)[i]], cex=0.80, font=2)
}
qh <- Q[Q$cohort=="HRS",]
rate <- setNames(qh$rate, qh$transition)
# one arrow per pair (bidirectional shown with two arrowheads) and a single combined label
link <- function(s1, s2, loff=0, labpos=0.5) {
  a <- pos[[s1]]; b <- pos[[s2]]
  v <- b-a; L <- sqrt(sum(v^2)); u <- v/L
  a2 <- a + u*1.25; b2 <- b - u*1.30
  perp <- c(-u[2], u[1])
  arrows(a2[1], a2[2], b2[1], b2[2], length=0.12, lwd=1.2, col="#666666")
  arrows(b2[1], b2[2], a2[1], a2[2], length=0.12, lwd=1.2, col="#666666")
  k1 <- paste0(state_no[s1],"->",state_no[s2]); k2 <- paste0(state_no[s2],"->",state_no[s1])
  txt <- if (is.na(rate[k2])) sprintf("%.3f", rate[k1]) else sprintf("%.3f / %.3f", rate[k1], rate[k2])
  mid <- a2 + (b2-a2)*labpos + perp*loff
  text(mid[1], mid[2], txt, cex=0.72, col="#333333")
}
link("No pain","Mild",-0.30,0.5)
link("No pain","Moderate-severe",0.42,0.72)
link("No pain","Death",0)
link("Mild","Moderate-severe",0.30)
link("Mild","Death",0)
link("Moderate-severe","Death",0)
mtext("Label = forward / reverse transition intensity per year (HRS base rates at age 65); death absorbing",
      side=1, line=2, cex=0.78, col=GR)
dev.off()
cat("Fig2 done\n")

## ============ Fig 3: sensitivity heatmap ============
png(file.path(outdir,"Fig3_sensitivity_heatmap.png"), width=1400, height=1180, res=200, bg="white")
ids <- sens$id
desc <- c(S4a="Activity threshold >=15 MET", S4b="Vigorous activity only",
          S5="No direct 1<->3 jumps", S6="Baseline no-pain only",
          S8="Intervals <=2 years", S9="Exclude early deaths")
base_b <- meta$est[meta$outcome=="beta_activity_deterioration"]
base_d <- meta$est[meta$outcome=="delta_npms60_years"]
db <- sens$beta - base_b
dd <- sens$delta60 - base_d
M <- cbind(db, dd)
colnames(M) <- c("Delta beta\n(vs pooled)", "Delta pain-free years\n(vs pooled)")
rn <- paste0(ids, ": ", desc[ids])
par(mar=c(5,11,3,4))
image(1:2, seq_len(nrow(M)), t(M), axes=FALSE, xlab="", ylab="",
      col=colorRampPalette(c("#2166ac","#f7f7f7","#b2182b"))(100),
      zlim=c(-2.2,2.2))
axis(1, at=1:2, labels=colnames(M), cex.axis=0.82, tick=FALSE, line=0.5)
axis(2, at=seq_len(nrow(M)), labels=rn, las=1, cex.axis=0.80, tick=FALSE)
for (i in seq_len(nrow(M))) for (j in 1:2) {
  text(j, i, sprintf("%+.2f", M[i,j]), cex=0.82,
       col=if (abs(M[i,j])>1.2) "white" else "#222222")
}
abline(v=1.5, col="white", lwd=2)
title("Sensitivity analyses: deviation from pooled estimate")
dev.off()
cat("Fig3 done\n")
