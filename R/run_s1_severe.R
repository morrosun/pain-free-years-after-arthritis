Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

root <- PROJECT_ROOT
Sys.setenv(WEEK3_SOURCE_ONLY = "1")
source(file.path(root, "fit_week3_main.R"))
s1dir <- file.path(root, "out/week1_s1")
old <- readRDS(file.path(root, "out/week2/week3/week3_fits.rds"))

## SHARE and KLoSA activity live in the week-2 supplement tables, not in the harmonized layer
share_act <- read.csv(file.path(root, "out/week2/share_transitions_with_activity.csv"), stringsAsFactors = FALSE)
klosa_act <- read.csv(file.path(root, "out/week2/klosa_transitions_with_activity.csv"), stringsAsFactors = FALSE)
borrow <- function(d, src, var) {
  key <- paste(d$id, d$year)
  srckey <- paste(src$id, src$year)
  d[[var]] <- src[[var]][match(key, srckey)]
  d
}

jobs <- list(
  list(key = "hrs",   file = file.path(s1dir, "hrs_transitions_severe.csv"),
       expo = "active_bin2", post = function(d) {
         d$active_bin2 <- as.numeric(d$prev_met >= 7.5); d[!is.na(d$active_bin2), ] }),
  list(key = "share", file = file.path(s1dir, "share_transitions_severe.csv"),
       expo = "raw_active_prev", post = function(d) {
         d <- borrow(d, share_act, "raw_active_prev"); d[!is.na(d$raw_active_prev), ] }),
  list(key = "elsa",  file = file.path(s1dir, "elsa_transitions_severe.csv"),
       expo = "prev_met", post = function(d) {
         d <- d[d$year <= 2012, ]; d[!is.na(d$prev_met), ] }),
  list(key = "klosa", file = file.path(s1dir, "klosa_transitions_severe.csv"),
       expo = "raw_active_prev", post = function(d) {
         d <- borrow(d, klosa_act, "raw_active_prev"); d[!is.na(d$raw_active_prev), ] }),
  list(key = "mhas",  file = file.path(s1dir, "mhas_transitions_severe.csv"),
       expo = NULL, post = function(d) {
         d$age[is.na(d$age)] <- d$prev_age[is.na(d$age)] + 2
         d$age[is.na(d$age)] <- 65
         d })
)

res <- list()
for (j in jobs) {
  d <- read.csv(j$file, stringsAsFactors = FALSE)
  d <- j$post(d)
  f <- tempfile(fileext = ".csv"); write.csv(d, f, row.names = FALSE)
  lab <- paste0(toupper(j$key), " (severe-only)")
  r <- tryCatch({
    if (is.null(j$expo)) fit_one(j$key, f, expo = NULL, has_expo = FALSE, label = lab)
    else fit_one(j$key, f, expo = j$expo, label = lab)
  }, error = function(e) { cat(j$key, "ERROR", conditionMessage(e), "\n"); NULL })
  if (!is.null(r)) { res[[j$key]] <- r
    cat(sprintf("%-6s beta=%.4f (%.4f) delta60=%.4f (%.4f) n=%d deaths=%d\n",
                j$key, r$par[11], r$se[11], r$outcome["delta60"], r$ose[3], r$n_int, r$n_death))
  }
}

## meta over the four exposed cohorts
meta_dl <- function(y, se) {
  ok <- is.finite(y) & is.finite(se) & se > 0; y<-y[ok]; se<-se[ok]; kk<-length(y)
  w <- 1/se^2; mf <- sum(w*y)/sum(w); Qs <- sum(w*(y-mf)^2); C <- sum(w)-sum(w^2)/sum(w)
  tau2 <- max(0,(Qs-(kk-1))/C); I2 <- max(0,(Qs-(kk-1))/Qs)*100
  ws <- 1/(se^2+tau2); mu <- sum(ws*y)/sum(ws); sem <- sqrt(1/sum(ws))
  c(k=kk, est=mu, se=sem, lo=mu-1.96*sem, hi=mu+1.96*sem, I2=I2, tau2=tau2)
}
keys <- names(res)[names(res) != "mhas"]
## KLoSA enters with the proportional-constraint fit, not the unconstrained one
kp_s1 <- readRDS(file.path(root, "out/week2/week3/s1_klosa_proportional_fit.rds"))
b <- meta_dl(c(sapply(res[setdiff(keys,"klosa")], function(r) r$par[11]), kp_s1$par[9]),
             c(sapply(res[setdiff(keys,"klosa")], function(r) r$se[11]), kp_s1$se[9]))
d <- meta_dl(c(sapply(res[setdiff(keys,"klosa")], function(r) r$outcome["delta60"]), kp_s1$delta60),
             c(sapply(res[setdiff(keys,"klosa")], function(r) r$ose[3]), kp_s1$ose[3]))
cat("\n=== S1 pooled ===\n")
cat(sprintf("beta  %.3f (%.3f, %.3f) I2=%.1f%%\n", b["est"], b["lo"], b["hi"], b["I2"]))
cat(sprintf("delta %.3f (%.3f, %.3f) I2=%.1f%%\n", d["est"], d["lo"], d["hi"], d["I2"]))

cat("\n=== comparison: main (moderate+severe) vs S1 (severe only) ===\n")
## KLoSA S1 must use the proportional-constraint fit (the same model that is pooled above).
## The unconstrained S1 KLoSA fit (delta 1.24) is not used: its Hessian is not reliable at the boundary.
kp <- readRDS(file.path(root, "out/week2/week3/s1_klosa_proportional_fit.rds"))
cmp <- data.frame(
  cohort = c("HRS","SHARE","ELSA","KLoSA","MHAS"),
  beta_main = c(old$hrs$par[11], old$share$par[11], old$elsa$par[11], -0.346, NA),
  beta_s1   = c(res$hrs$par[11], res$share$par[11], res$elsa$par[11], kp$par[9], NA),
  delta_main = c(old$hrs$outcome["delta60"], old$share$outcome["delta60"],
                 old$elsa$outcome["delta60"], 4.9088, NA),
  delta_s1   = c(res$hrs$outcome["delta60"], res$share$outcome["delta60"],
                 res$elsa$outcome["delta60"], kp$delta60, NA)
)
print(cmp, digits = 4)
saveRDS(res, file.path(root, "out/week2/week3/s1_severe_fits.rds"))
write.csv(cmp, file.path(root, "out/week2/week3/s1_severe_comparison.csv"), row.names = FALSE)
