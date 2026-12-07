Sys.setlocale("LC_ALL", "en_US.UTF-8")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

Sys.setenv(WEEK3_SOURCE_ONLY="1")
source(file.path(CODE_ROOT, "fit_week3_main.R"))
Sys.setenv(WEEK3_SOURCE_ONLY="0")
mainfits <- readRDS(file.path(file.path(OUTPUT_ROOT, "week2", "week3"),"week3_fits.rds"))
w1 <- file.path(OUTPUT_ROOT, "week1")
w2 <- file.path(OUTPUT_ROOT, "week2")
outdir <- file.path(w2,"week3")
sens <- list()
add <- function(id, desc, r, note="") {
  nb <- length(r$trans)
  sens[[id]] <<- data.frame(id=id, description=desc, cohort=r$label,
    n_intervals=r$n_int, n_death=r$n_death, conv1=r$conv[1], conv2=r$conv[2],
    lldiff=r$lldiff, posdef=r$posdef,
    beta=if(r$has_expo) r$par[nb+2] else NA,
    beta_se=if(r$has_expo) r$se[nb+2] else NA,
    delta60=r$outcome["delta60"], delta60_se=r$ose[3], note=note,
    stringsAsFactors=FALSE)
  cat("SENS", id, "beta=", if(r$has_expo) round(r$par[nb+2],4) else NA,
      "delta60=", round(r$outcome["delta60"],3), "\n")
}

## S4a: HRS activity threshold 15 MET (vs 7.5)
{
  tr <- read.csv(file.path(outdir,"hrs_transitions_activebin.csv"))
  tr$active_alt <- as.numeric(tr$prev_met>=15)
  f <- file.path(outdir,"s4_hrs_transitions_met15.csv"); write.csv(tr,f,row.names=FALSE,fileEncoding="UTF-8")
  add("S4a","HRS activity threshold >=15 MET (main >=7.5)",
      fit_one("hrs",f,expo="active_alt",label="HRS-MET15"))
}
## S4b: SHARE vigorous activity only (main = vigorous OR moderate)
{
  act <- read.csv(file.path(w2,"share_activity_person_wave.csv"))
  inc <- read.csv(file.path(w1,"share_incident_cases.csv"))
  y2w <- c(`2004`=1,`2006`=2,`2010`=4,`2012`=5,`2014`=6,`2016`=7,`2019`=8)
  inc$prev_wave <- y2w[as.character(inc$prev_year)]
  act2 <- act[,c("id","wave","vgactx","mdactx")]
  inc <- merge(inc, act2, by.x=c("id","prev_wave"), by.y=c("id","wave"), all.x=TRUE)
  expo <- inc[!duplicated(inc$id),c("id","vgactx","mdactx")]
  expo$active_vg <- as.numeric(expo$vgactx %in% c(1,2,3))
  tr <- read.csv(file.path(w2,"share_transitions_with_activity.csv"))
  tr <- merge(tr, expo[,c("id","active_vg")], by="id", all.x=TRUE)
  f <- file.path(outdir,"s4_share_vigorous_only.csv"); write.csv(tr,f,row.names=FALSE,fileEncoding="UTF-8")
  add("S4b","SHARE vigorous-only activity (main = vigorous or moderate)",
      fit_one("share",f,expo="active_vg",label="SHARE-vig-only",par0=mainfits$share$par))
}
## S5: disallow direct jumps 1<->3, SHARE
{
  tr <- read.csv(file.path(w2,"share_transitions_with_activity.csv"))
  f <- file.path(outdir,"s5_share_nojump.csv"); write.csv(tr,f,row.names=FALSE,fileEncoding="UTF-8")
  add("S5","Disallow direct 1<->3 jumps (SHARE)",
      fit_one("share",f,expo="raw_active_prev",trans=trans_nojump,bad=bad_nojump,label="SHARE-nojump"))
}
## S6: exclude baseline mild pain (start state == 1), SHARE
{
  tr <- read.csv(file.path(w2,"share_transitions_with_activity.csv"))
  f <- file.path(outdir,"s6_share_state1.csv"); write.csv(tr[tr$state_from==1,],f,row.names=FALSE,fileEncoding="UTF-8")
  add("S6","Exclude baseline mild pain (start state 1 only, SHARE)",
      fit_one("share",f,expo="raw_active_prev",label="SHARE-state1"))
}
## S8: interval <=2 years only, HRS (SHARE has no 2-year gaps after excluding w7)
{
  tr <- read.csv(file.path(outdir,"hrs_transitions_activebin.csv"))
  f <- file.path(outdir,"s8_hrs_gap2.csv"); write.csv(tr[tr$gap_years<=2,],f,row.names=FALSE,fileEncoding="UTF-8")
  add("S8","Intervals <=2 years only (HRS; SHARE has no 2y gaps)",
      fit_one("hrs",f,expo="active_bin2",label="HRS-gap<=2",par0=mainfits$hrs$par))
}
## S9: exclude deaths within 2 years of incidence, SHARE
{
  tr <- read.csv(file.path(w2,"share_transitions_with_activity.csv"))
  inc <- read.csv(file.path(w1,"share_incident_cases.csv"))
  inc_year <- setNames(inc$year, as.character(inc$id))
  iy <- inc_year[as.character(tr$id)]
  tr2 <- tr[!(tr$state_to==4 & !is.na(iy) & (tr$year+tr$gap_years-iy)<=2),]
  f <- file.path(outdir,"s9_share_noearlydeath.csv"); write.csv(tr2,f,row.names=FALSE,fileEncoding="UTF-8")
  add("S9","Exclude deaths within 2 years of incidence (SHARE)",
      fit_one("share",f,expo="raw_active_prev",label="SHARE-noearlydeath"),
      note=paste("excluded", nrow(tr)-nrow(tr2), "intervals"))
}
## S11: meta-analysis excluding KLoSA
main <- read.csv(file.path(outdir,"main_convergence.csv"))
d <- main[main$cohort %in% c("HRS","SHARE","ELSA<=2012"),]
m11 <- meta_dl(d$beta, d$beta_se, "beta_activity_excl_KLoSA")
m11b <- meta_dl(d$delta60, d$delta60_se, "delta60_excl_KLoSA")
write.csv(rbind(m11,m11b), file.path(outdir,"sensitivity_meta_excl_klosa.csv"), row.names=FALSE, fileEncoding="UTF-8")

## Deferred items with reasons
deferred <- data.frame(id=c("S1","S2","S3","S7","S10","S12"),
  description=c("Severe-only outcome (painlv==3)",
    "Incidence validation with radiagarthr +/-2y",
    "Include SHARE wave 7",
    "MICE vs complete-case",
    "Sampling weights vs unweighted",
    "CHARLS wave 6 da011_15_ self-built incidence"),
  reason=c("Requires rebuilding pain states from RData with painlv==3 threshold; not available in transition tables",
    "rxarthr is age at first diagnosis with low completeness and mismatched label in KLoSA; cannot validate without re-deriving incidence",
    "Requires rebuilding SHARE transitions including w7 from RData; w7 is a selective subsample and excluded in main",
    "mice package not installed; multiple imputation deferred to next iteration",
    "Harmonized RData used here lacks survey weights; need raw weighted files",
    "CHARLS da011_15_ not in RData/Working_data and no pain variables in R layer; needs raw module construction"),
  stringsAsFactors=FALSE)
write.csv(deferred, file.path(outdir,"sensitivity_deferred.csv"), row.names=FALSE, fileEncoding="UTF-8")

sens_df <- do.call(rbind,sens)
write.csv(sens_df, file.path(outdir,"sensitivity_results.csv"), row.names=FALSE, fileEncoding="UTF-8")
cat("\nDEFERRED:\n"); print(deferred[,c("id","description")])
cat("DONE sensitivity\n")
