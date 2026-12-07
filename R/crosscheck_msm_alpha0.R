Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

suppressPackageStartupMessages(library(msm))
root <- PROJECT_ROOT
outdir <- file.path(root, "out/week2/week3")

Sys.setenv(WEEK3_SOURCE_ONLY = "1")
source(file.path(root, "fit_week3_main.R"))
nb <- length(trans_all)

## ---------- base R, alpha fixed 0, death as ordinary observed state ----------
make_nll_alpha0 <- function(P) {
  keys <- unique(P$keys); kidx <- match(P$keys, keys)
  idx <- lapply(keys, function(k) which(kidx == match(k, keys)))
  segs_by_key <- lapply(keys, function(k) P$segs[[which(P$keys == k)[1]]])
  function(par) {
    base <- par[1:nb]; beta <- par[nb+1]
    if (any(!is.finite(par)) || any(base > 5) || any(base < -10) || abs(beta) > 5) return(1e10)
    Pn <- vector("list", length(keys)); Pa <- vector("list", length(keys))
    for (ki in seq_along(keys)) {
      sg <- segs_by_key[[ki]]
      for (av in 0:1) {
        M <- diag(4)
        for (r in seq_len(nrow(sg))) {
          M <- M %*% mexp(makeQ(base, 0, beta*av, trans_all, bad_all) * sg[r,2])
        }
        if (av == 0) Pn[[ki]] <- M else Pa[[ki]] <- M
      }
    }
    prob <- numeric(length(P$sf))
    for (ki in seq_along(keys)) for (i in idx[[ki]]) {
      prob[i] <- (if (P$act[i] == 1) Pa[[ki]] else Pn[[ki]])[P$sf[i], P$st[i]]
    }
    if (any(prob <= 0)) return(1e10)
    -sum(log(prob))
  }
}

tr <- read.csv(file.path(outdir, "hrs_transitions_activebin.csv"), stringsAsFactors = FALSE)
tr <- tr[!is.na(tr$state_from) & !is.na(tr$state_to) & !is.na(tr$gap_years) & tr$gap_years > 0, ]
tr <- tr[!is.na(tr$active_bin2), ]
P <- prep(tr, "active_bin2")
nll0 <- make_nll_alpha0(P)
p0 <- c(rep(log(.05), nb), -0.3)
f0 <- optim(p0, nll0, method = "BFGS", hessian = TRUE, control = list(maxit = 3000, reltol = 1e-12))
beta_base <- f0$par[nb+1]
se_base <- sqrt(solve(f0$hessian)[nb+1, nb+1])
rates <- exp(f0$par[1:nb])
cat("\n=== base R (alpha=0, death as observed state) ===\n")
cat("rates:", paste(sprintf("%.4f", rates), collapse = " "), "\n")
cat("max rate:", round(max(rates), 4), "\n")
cat(sprintf("beta = %.6f (SE %.6f)  loglik = %.6f  conv = %d\n",
            beta_base, se_base, -f0$value, f0$convergence))

Q <- matrix(0,4,4)
for (i in 1:nb) Q[trans_all[[i]][1], trans_all[[i]][2]] <- rates[i]
for (i in 1:4) Q[i,i] <- -sum(Q[i,])
cat("Q (inactive):\n"); print(round(Q, 4))

## ---------- msm ----------
dat <- tr[order(tr$id, tr$year), ]
subs <- split(dat, dat$id)
st <- tm <- sj <- ac <- numeric(); k <- 0
for (s in names(subs)) {
  d <- subs[[s]]
  states <- c(d$state_from[1], d$state_to)
  times  <- c(0, cumsum(d$gap_years))
  ok <- !duplicated(times); states <- states[ok]; times <- times[ok]
  acts <- as.numeric(d$active_bin2)
  a <- c(acts, rep(acts[length(acts)], length(states) - length(acts)))
  k <- k + 1
  st <- c(st, states); tm <- c(tm, times); sj <- c(sj, rep(k, length(states))); ac <- c(ac, a)
}
dd <- data.frame(state = st, time = tm, subject = sj, act = ac)
cat("\nmsm data: subjects =", length(subs), " obs =", nrow(dd),
    " time range =", round(range(dd$time),2), "\n")
cat("state distribution:\n"); print(table(dd$state))

q0 <- matrix(0, 4, 4)
for (i in 1:nb) { t1 <- trans_all[[i]]; q0[t1[1], t1[2]] <- rates[i] }

fit <- tryCatch(
  msm(state ~ time, subject = subject, data = dd,
      qmatrix = q0, covariates = ~ act,
      covinits = list(act = c(-0.3,-0.3,-0.3, 0, -0.3,-0.3, 0,0, -0.3)),  # improving transitions fixed at 0
      constraint = list(act = c(1,1,1, 2, 1,1, 3,4, 1)),
      fixedpars = c(11, 12, 13),
      center = FALSE, use.expm = TRUE,
      control = list(maxit = 3000, reltol = 1e-12, trace = 0)),
  error = function(e) { cat("MSM ERROR:", conditionMessage(e), "\n"); NULL })

if (!is.null(fit)) {
  ll_msm <- -fit$opt$value/2          # opt$value is -2*loglik
  cat("conv:", fit$opt$convergence, " loglik:", ll_msm, "\n")
  print(coef(fit))
  beta_msm <- coef(fit)$act[1,2]        # shared worsening effect (1->2)
  se_msm <- sqrt(diag(fit$covmat))[10]  # 10th param = shared act effect after constraints
  cat("\n=== CROSSCHECK ===\n")
  cat(sprintf("base R : beta = %.6f (SE %.6f) loglik = %.4f\n", beta_base, se_base, -f0$value))
  cat(sprintf("msm    : beta = %.6f (SE %.6f) loglik = %.4f\n", beta_msm, se_msm, ll_msm))
  cat(sprintf("abs diff beta = %.2e | loglik diff = %.2e\n", abs(beta_base-beta_msm), abs(-f0$value - ll_msm)))
  write.csv(data.frame(model=c("baseR_alpha0","msm_alpha0"),
                       beta=c(beta_base, beta_msm), se=c(se_base, se_msm),
                       loglik=c(-f0$value, ll_msm)),
            file.path(outdir, "crosscheck_msm_alpha0.csv"), row.names = FALSE)
  saveRDS(list(fit=fit, base=f0, q0=q0, rates=rates, beta_msm=beta_msm),
          file.path(outdir, "crosscheck_msm_alpha0.rds"))
}
saveRDS(list(base=f0, rates=rates), file.path(outdir, "crosscheck_alpha0_base.rds"))
cat("DONE\n")
