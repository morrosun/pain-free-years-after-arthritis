Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

suppressPackageStartupMessages(library(expm))
cat("expm", as.character(packageVersion("expm")), "\n")

root <- PROJECT_ROOT
outdir <- file.path(root, "out/week2/week3")

## Load base R implementation WITHOUT running the main analysis
Sys.setenv(WEEK3_SOURCE_ONLY = "1")
source(file.path(root, "fit_week3_main.R"))

## ---- swap the numerical kernel: self-written mexp -> expm::expm ----
orig_mexp <- mexp
mexp <- function(A, terms = 30) expm::expm(A)
cat("kernel swapped to expm::expm\n\n")

old <- readRDS(file.path(outdir, "week3_fits.rds"))

refit <- function(label, file, expo, lvl, oldkey) {
  r0 <- old[[oldkey]]
  res <- fit_one("x", file, expo = expo, label = label, par0 = r0$par)
  nb <- length(r0$trans)
  cat(sprintf("\n### %s ###\n", label))
  cat(sprintf("base R : alpha=%.8f beta=%.8f loglik=%.6f delta60=%.8f\n",
              r0$par[nb+1], r0$par[nb+2], -r0$fit$value, r0$outcome["delta60"]))
  cat(sprintf("expm   : alpha=%.8f beta=%.8f loglik=%.6f delta60=%.8f\n",
              res$par[nb+1], res$par[nb+2], -res$fit$value, res$outcome["delta60"]))
  cat(sprintf("absdiff: alpha=%.2e beta=%.2e loglik=%.2e delta60=%.2e\n",
              abs(res$par[nb+1]-r0$par[nb+1]), abs(res$par[nb+2]-r0$par[nb+2]),
              abs(-res$fit$value + r0$fit$value), abs(res$outcome["delta60"]-r0$outcome["delta60"])))
  cat(sprintf("max |par diff| across all %d params = %.2e\n", length(r0$par), max(abs(res$par - r0$par))))
  res
}

r_hrs <- refit("HRS(expm kernel)", file.path(outdir, "hrs_transitions_activebin.csv"),
               "active_bin2", "", "hrs")
r_share <- refit("SHARE(expm kernel)", file.path(root, "out/week2/share_transitions_with_activity.csv"),
                 "raw_active_prev", "", "share")
r_elsa <- refit("ELSA(expm kernel)", file.path(outdir, "elsa_transitions_le2012.csv"),
                "prev_met", "", "elsa")
r_klosa <- refit("KLoSA(expm kernel)", file.path(root, "out/week2/klosa_transitions_with_activity.csv"),
                 "raw_active_prev", "", "klosa")

cat("\n=== SUMMARY TABLE ===\n")
tab <- data.frame(
  cohort = c("HRS","SHARE","ELSA","KLoSA"),
  beta_baseR = c(old$hrs$par[11], old$share$par[11], old$elsa$par[11], old$klosa$par[11]),
  beta_expm  = c(r_hrs$par[11], r_share$par[11], r_elsa$par[11], r_klosa$par[11])
)
tab$absdiff <- abs(tab$beta_baseR - tab$beta_expm)
print(tab, digits = 10)
write.csv(tab, file.path(outdir, "crosscheck_expm_kernel.csv"), row.names = FALSE)
cat("\nMAX absolute beta difference:", format(max(tab$absdiff), scientific = TRUE), "\n")
cat(if (max(tab$absdiff) < 1e-4) "PASS: expm kernel reproduces all cohort betas\n"
    else "CHECK: discrepancy exceeds 1e-4\n")
saveRDS(list(hrs=r_hrs, share=r_share, elsa=r_elsa, klosa=r_klosa),
        file.path(outdir, "crosscheck_expm_fits.rds"))
