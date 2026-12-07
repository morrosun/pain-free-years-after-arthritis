Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

root <- PROJECT_ROOT
Sys.setenv(WEEK3_SOURCE_ONLY = "1")
source(file.path(root, "fit_week3_main.R"))

base <- read.csv(file.path(root, "out/week2/week3/elsa_transitions_le2012.csv"), stringsAsFactors = FALSE)
base$year_to <- base$year + base$gap_years
old <- readRDS(file.path(root, "out/week2/week3/week3_fits.rds"))[["elsa"]]

variants <- list(
  V0_current   = base,
  V1_end_le2012 = base[base$year_to <= 2012, ],
  V2_start_le2010 = base[base$year <= 2010, ],
  V3_drop_last2y  = base[base$year <= 2010 & base$year_to <= 2012, ]
)

out <- list()
for (nm in names(variants)) {
  d <- variants[[nm]]
  f <- tempfile(fileext = ".csv"); write.csv(d, f, row.names = FALSE)
  r <- tryCatch(
    fit_one("elsa", f, expo = "prev_met", label = nm, par0 = old$par),
    error = function(e) { cat(nm, "ERROR", conditionMessage(e), "\n"); NULL })
  if (is.null(r)) next
  ev <- eigen(r$fit$hessian, only.values = TRUE)$values
  l0 <- calc_los(r$par, 0, 2); l1 <- calc_los(r$par, 1, 2)
  out[[nm]] <- data.frame(
    variant = nm, n = r$n_int, deaths = r$n_death,
    alpha = r$par[10], beta = r$par[11], beta_se = r$se[11],
    delta60 = r$outcome["delta60"], delta60_se = r$ose[3],
    no_modsev_inactive = l0[1,1] + l0[1,2],
    total_inactive = sum(l0[1,]),
    min_eig = min(ev), stringsAsFactors = FALSE)
}
res <- do.call(rbind, out)
cat("\n=== ELSA ascertainment-window variants ===\n")
print(res, digits = 4)
write.csv(res, file.path(root, "out/week2/week3/elsa_window_sensitivity.csv"), row.names = FALSE)

## does the pooled estimate move?
conv <- read.csv(file.path(root, "out/week2/week3/main_convergence.csv"))
conv$cohort <- c("HRS","SHARE","ELSA","KLoSA","MHAS")
meta_dl <- function(y, se) {
  ok <- is.finite(y) & is.finite(se) & se > 0; y <- y[ok]; se <- se[ok]; k <- length(y)
  w <- 1/se^2; mf <- sum(w*y)/sum(w); Qs <- sum(w*(y-mf)^2); C <- sum(w)-sum(w^2)/sum(w)
  tau2 <- max(0,(Qs-(k-1))/C); I2 <- max(0,(Qs-(k-1))/Qs)*100
  ws <- 1/(se^2+tau2); mu <- sum(ws*y)/sum(ws); sem <- sqrt(1/sum(ws))
  c(est = mu, lo = mu-1.96*sem, hi = mu+1.96*sem, I2 = I2, tau2 = tau2)
}
w4 <- c("HRS","SHARE","ELSA","KLoSA")
cat("\n=== pooled delta with each ELSA variant (other cohorts unchanged) ===\n")
for (nm in names(out)) {
  cv <- conv
  cv$delta60[cv$cohort == "ELSA"] <- out[[nm]]$delta60
  cv$delta60_se[cv$cohort == "ELSA"] <- out[[nm]]$delta60_se
  m <- meta_dl(cv$delta60[match(w4, cv$cohort)], cv$delta60_se[match(w4, cv$cohort)])
  cat(sprintf("%-16s pooled %.2f (%.2f, %.2f) I2=%.0f%%\n", nm, m["est"], m["lo"], m["hi"], m["I2"]))
}
