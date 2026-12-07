Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

suppressPackageStartupMessages(library(mice))
root <- PROJECT_ROOT
w3 <- file.path(root, "out/week2/week3")
Sys.setenv(WEEK3_SOURCE_ONLY = "1")
source(file.path(root, "fit_week3_main.R"))

M <- 3
set.seed(20261206)

## ---- person-level exposure data with auxiliary predictors ----
mk_person <- function(d, actvar) {
  per <- d[!duplicated(d$id), c("id","age","sex","educ","bmi","smoke","adl","iadl","grip")]
  per$active <- as.numeric(d[[actvar]])[match(per$id, d$id)]
  per
}

build_and_fit <- function(d, per_imp, actvar, expo, lab, pre = NULL, par0 = NULL) {
  d2 <- d
  d2[[actvar]] <- per_imp$active[match(d2$id, per_imp$id)]
  if (!is.null(pre)) d2 <- pre(d2)
  d2 <- d2[!is.na(d2[[actvar]]), ]
  f <- tempfile(fileext = ".csv"); write.csv(d2, f, row.names = FALSE)
  fit_one("x", f, expo = expo, label = lab, par0 = par0)
}

run_cohort <- function(d, actvar, expo, lab, pre = NULL, method = "logreg", par0 = NULL) {
  per <- mk_person(d, actvar)
  cat(sprintf("\n--- %s: %d persons, exposure missing in %d (%.1f%%) ---\n",
              lab, nrow(per), sum(is.na(per$active)), mean(is.na(per$active))*100))
  if (all(is.na(per$active))) { cat("  no observed exposure; skipped\n"); return(NULL) }
  ## keep only predictors that are at least half observed, then impute numerically
  cand <- c("age","sex","educ","bmi","smoke","adl","iadl","grip")
  keep <- cand[vapply(cand, function(v) v %in% names(per) &&
                        mean(!is.na(per[[v]])) > 0.5, logical(1))]
  cat("  predictors used:", paste(keep, collapse=", "), "\n")
  imp_dat <- data.frame(lapply(per[, c("active", keep), drop = FALSE],
                               function(x) suppressWarnings(as.numeric(as.character(x)))))
  imp_dat$active <- factor(imp_dat$active, levels = c(0,1))
  meth <- make.method(imp_dat)
  meth[] <- "pmm"
  meth["active"] <- "logreg"
  imp <- mice(imp_dat, m = M, method = meth, maxit = 8, printFlag = FALSE)
  ests <- ses <- numeric(0); del <- dse <- numeric(0)
  for (i in seq_len(M)) {
    ci <- complete(imp, i)
    ci$id <- per$id                      # imputed frame has no id; row order matches per
    ci$active <- as.numeric(as.character(ci$active))
    r <- tryCatch(build_and_fit(d, ci, actvar, expo, paste0(lab, " imp", i), pre, par0),
                  error = function(e) { cat("  imp", i, "ERR", conditionMessage(e), "\n"); NULL })
    if (is.null(r)) next
    ests <- c(ests, r$par[11]); ses <- c(ses, r$se[11])
    del  <- c(del, r$outcome["delta60"]); dse <- c(dse, r$ose[3])
    cat(sprintf("  imp%d beta=%.4f delta60=%.3f\n", i, r$par[11], r$outcome["delta60"]))
  }
  if (length(ests) < 2) return(NULL)
  rubin <- function(e, s) {
    mm <- length(e); q <- mean(e); W <- mean(s^2); B <- var(e)
    T <- W + (1 + 1/mm)*B
    c(est = q, se = sqrt(T), lo = q - 1.96*sqrt(T), hi = q + 1.96*sqrt(T))
  }
  list(beta = rubin(ests, ses), delta = rubin(del, dse), m = length(ests), n_exposed = sum(!is.na(per$active)))
}

## ---------- HRS ----------
hrs <- read.csv(file.path(w3, "hrs_transitions_activebin.csv"), stringsAsFactors = FALSE)
hrs <- hrs[!is.na(hrs$state_from) & !is.na(hrs$state_to) & hrs$gap_years > 0, ]
hrs$active_bin2 <- as.numeric(hrs$prev_met >= 7.5)
wf <- readRDS(file.path(w3, "week3_fits.rds"))
r_hrs <- run_cohort(hrs, "active_bin2", "active_bin2", "HRS", par0 = wf$hrs$par)

## ---------- SHARE ----------
sha <- read.csv(file.path(root, "out/week2/share_transitions_with_activity.csv"), stringsAsFactors = FALSE)
sha <- sha[!is.na(sha$state_from) & !is.na(sha$state_to) & sha$gap_years > 0, ]
r_sha <- run_cohort(sha, "raw_active_prev", "raw_active_prev", "SHARE", par0 = wf$share$par)

## ---------- ELSA ----------
els <- read.csv(file.path(w3, "elsa_transitions_le2012.csv"), stringsAsFactors = FALSE)
els <- els[!is.na(els$state_from) & !is.na(els$state_to) & els$gap_years > 0, ]
r_els <- run_cohort(els, "prev_met", "prev_met", "ELSA",
                    pre = function(d) { d$prev_met <- as.numeric(d$prev_met); d },
                    par0 = wf$elsa$par)

## ---------- KLoSA ----------
klo <- read.csv(file.path(root, "out/week2/klosa_transitions_with_activity.csv"), stringsAsFactors = FALSE)
klo <- klo[!is.na(klo$state_from) & !is.na(klo$state_to) & klo$gap_years > 0, ]
r_klo <- run_cohort(klo, "raw_active_prev", "raw_active_prev", "KLoSA",
                    pre = function(d) { d$raw_active_prev <- as.numeric(d$raw_active_prev); d },
                    par0 = c(wf$klosa$par[1:9], wf$klosa$par[10:11]))

saveRDS(list(HRS = r_hrs, SHARE = r_sha, ELSA = r_els, KLoSA = r_klo),
        file.path(w3, "s7_mice_results.rds"))

cat("\n=== S7 (multiple imputation) ===\n")
for (nm in c("HRS","SHARE","ELSA","KLoSA")) {
  r <- get(paste0("r_", tolower(substr(nm,1,3))), inherits = FALSE)
  if (is.null(r)) next
  cat(sprintf("%-6s beta %.3f (%.3f, %.3f) | delta %.2f (%.2f, %.2f) | m=%d\n",
              nm, r$beta["est"], r$beta["lo"], r$beta["hi"],
              r$delta["est"], r$delta["lo"], r$delta["hi"], r$m))
}
