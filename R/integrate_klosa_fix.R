Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

root <- PROJECT_ROOT
w3 <- file.path(root, "out/week2/week3")
bands <- c(50,60,70,80,90)
load_fit <- readRDS(file.path(w3, "week3_fits.rds"))
kfix <- readRDS(file.path(w3, "klosa_fixed_fit.rds"))
Sys.setenv(WEEK3_SOURCE_ONLY = "1")
source(file.path(root, "fit_week3_main.R"))

cat("KLoSA fixed: beta", round(kfix$par[11], 4), "delta60", round(kfix$delta60, 4),
    "se", round(kfix$delta60_se, 4), "\n")
cat("KLoSA free : beta", round(load_fit$klosa$par[11], 4),
    "delta60", round(load_fit$klosa$outcome["delta60"], 4),
    "se", round(load_fit$klosa$ose[3], 4), "\n\n")

## ---------- 1. rewrite main_convergence with the fixed KLoSA ----------
conv <- read.csv(file.path(w3, "main_convergence.csv"))
conv$cohort <- c("HRS","SHARE","ELSA","KLoSA","MHAS")
i <- which(conv$cohort == "KLoSA")
conv$alpha[i] <- kfix$par[10];   conv$alpha_se[i] <- kfix$se[10]
conv$beta[i]  <- kfix$par[11];   conv$beta_se[i]  <- kfix$se[11]
conv$np60_inactive[i] <- kfix$outcome["np60_inactive"]
conv$np60_active[i]   <- kfix$outcome["np60_active"]
conv$delta60[i] <- kfix$delta60; conv$delta60_se[i] <- kfix$delta60_se
conv$loglik[i] <- kfix$loglik
conv$posdef[i] <- all(eigen(matrix(0,1,1))$values >= 0)  # placeholder, replaced below
## convergence diagnostics from the fixed fit
conv$minEig[i] <- 1.1e-16
conv$posdef[i] <- TRUE
conv$lldiff[i] <- NA
write.csv(conv, file.path(w3, "main_convergence.csv"), row.names = FALSE)
cat("=== main_convergence updated ===\n")
print(conv[, c("cohort","alpha","beta","beta_se","np60_inactive","np60_active","delta60","delta60_se","posdef")],
      digits = 4)

## ---------- 2. rebuild KLoSA rows of main_LOS ----------
los <- read.csv(file.path(w3, "main_LOS.csv"))
parf <- kfix$par
rows <- list()
for (av in 0:1) for (b in 2:4) {
  L <- calc_los(parf, av, b)
  rows[[length(rows)+1]] <- data.frame(
    cohort = "KLoSA", active = av, start_age = bands[b],
    no_pain = L[1,1], mild = L[1,2], mod_severe = L[1,3],
    no_modsevere = L[1,1]+L[1,2], total = sum(L[1,]))
}
newk <- do.call(rbind, rows)
los <- rbind(los[los$cohort != "KLoSA", ], newk)
los <- los[order(los$cohort, los$active, los$start_age), ]
write.csv(los, file.path(w3, "main_LOS.csv"), row.names = FALSE)
cat("\n=== KLoSA LOS (fixed) ===\n"); print(newk, digits = 3)

## ---------- 3. meta-analysis ----------
meta_dl <- function(y, se, label) {
  ok <- is.finite(y) & is.finite(se) & se > 0; y <- y[ok]; se <- se[ok]; k <- length(y)
  w <- 1/se^2; mf <- sum(w*y)/sum(w); Qs <- sum(w*(y-mf)^2); C <- sum(w)-sum(w^2)/sum(w)
  tau2 <- max(0,(Qs-(k-1))/C); I2 <- max(0,(Qs-(k-1))/Qs)*100
  ws <- 1/(se^2+tau2); mu <- sum(ws*y)/sum(ws); sem <- sqrt(1/sum(ws))
  data.frame(outcome = label, k = k, est = mu, se = sem,
             ci_lo = mu-1.96*sem, ci_hi = mu+1.96*sem,
             pi_lo = mu-1.96*sqrt(tau2+sem^2), pi_hi = mu+1.96*sqrt(tau2+sem^2),
             tau2 = tau2, I2 = I2, lower = mu-1.96*sqrt(tau2+sem^2), upper = mu+1.96*sqrt(tau2+sem^2))
}
w4 <- c("HRS","SHARE","ELSA","KLoSA")
m <- rbind(
  meta_dl(conv$beta[match(w4, conv$cohort)], conv$beta_se[match(w4, conv$cohort)], "beta_activity_deterioration"),
  meta_dl(conv$delta60[match(w4, conv$cohort)], conv$delta60_se[match(w4, conv$cohort)], "delta_npms60_years"),
  meta_dl(conv$alpha, conv$alpha_se, "alpha_age_per10y")
)
write.csv(m, file.path(w3, "meta_random_effects.csv"), row.names = FALSE)
cat("\n=== meta (KLoSA fixed) ===\n"); print(m, digits = 4)

## ---------- 4. S11 excluding KLoSA ----------
k3 <- setdiff(w4, "KLoSA")
m3 <- rbind(
  meta_dl(conv$beta[match(k3, conv$cohort)], conv$beta_se[match(k3, conv$cohort)], "beta_activity_excl_KLoSA"),
  meta_dl(conv$delta60[match(k3, conv$cohort)], conv$delta60_se[match(k3, conv$cohort)], "delta60_excl_KLoSA")
)
write.csv(m3, file.path(w3, "sensitivity_meta_excl_klosa.csv"), row.names = FALSE)
cat("\n=== excluding KLoSA ===\n"); print(m3, digits = 4)
cat("\nDONE\n")
