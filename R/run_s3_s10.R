Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

Sys.setenv(WEEK3_SOURCE_ONLY = "1")
suppressWarnings(suppressMessages(
  source(file.path(CODE_ROOT, "fit_week3_main.R"), local = .GlobalEnv)))

base <- PROJECT_ROOT
w3   <- file.path(base, "out/week2/week3")
s5   <- file.path(base, "out/week5_s3")
wf   <- readRDS(file.path(w3, "week3_fits.rds"))
mc   <- read.csv(file.path(w3, "main_convergence.csv"), stringsAsFactors = FALSE)

meta_dl2 <- function(y, se, lab) {
  ok <- is.finite(y) & is.finite(se) & se > 0
  y <- y[ok]; se <- se[ok]; k <- length(y)
  w <- 1 / se^2; mf <- sum(w * y) / sum(w)
  Q <- sum(w * (y - mf)^2); C <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - (k - 1)) / C); I2 <- max(0, (Q - (k - 1)) / Q) * 100
  ws <- 1 / (se^2 + tau2); mu <- sum(ws * y) / sum(ws); sem <- sqrt(1 / sum(ws))
  data.frame(outcome = lab, k = k, est = mu, lo = mu - 1.96 * sem, hi = mu + 1.96 * sem,
             pi_lo = mu - 1.96 * sqrt(sem^2 + tau2), pi_hi = mu + 1.96 * sqrt(sem^2 + tau2),
             tau2 = tau2, I2 = I2)
}

## ================= S3: SHARE including wave 7 (unweighted) =================
tr7 <- read.csv(file.path(s5, "share_w7_transitions_expo.csv"), stringsAsFactors = FALSE)
cat("S3 rows", nrow(tr7), "NA age", sum(is.na(tr7$age)), "NA expo", sum(is.na(tr7$raw_active_prev)),
    "gap<=0", sum(tr7$gap_years <= 0, na.rm = TRUE), "\n")
cat("S3 year counts:", paste(names(table(tr7$year)), table(tr7$year), sep = "=", collapse = " "), "\n")
cat("S3 state_to:", paste(names(table(tr7$state_to)), table(tr7$state_to), sep = "=", collapse = " "), "\n")
f_s3 <- file.path(s5, "s3_share_with_w7.csv")
write.csv(tr7, f_s3, row.names = FALSE, fileEncoding = "UTF-8")
r_s3 <- fit_one("share", f_s3, expo = "raw_active_prev", label = "SHARE+w7")
nb <- length(r_s3$trans)
cat(sprintf("S3 SHARE+w7: beta=%.4f (SE %.4f) delta60=%.3f (SE %.3f) conv=%s/%s posdef=%s lldiff=%.2e\n",
    r_s3$par[nb + 2], r_s3$se[nb + 2], r_s3$outcome["delta60"], r_s3$ose[3],
    r_s3$conv[1], r_s3$conv[2], r_s3$posdef, r_s3$lldiff))

## pooled: replace SHARE row of main with the w7-included fit
mc_s3 <- mc
i_sh <- which(mc_s3$cohort == "SHARE")
mc_s3$beta[i_sh]      <- r_s3$par[nb + 2]
mc_s3$beta_se[i_sh]   <- r_s3$se[nb + 2]
mc_s3$delta60[i_sh]   <- r_s3$outcome["delta60"]
mc_s3$delta60_se[i_sh] <- r_s3$ose[3]
m_main_b <- meta_dl2(mc$beta[mc$cohort %in% c("HRS","SHARE","ELSA","KLoSA")],
                     mc$beta_se[mc$cohort %in% c("HRS","SHARE","ELSA","KLoSA")], "beta main")
m_main_d <- meta_dl2(mc$delta60[mc$cohort %in% c("HRS","SHARE","ELSA","KLoSA")],
                     mc$delta60_se[mc$cohort %in% c("HRS","SHARE","ELSA","KLoSA")], "delta60 main")
sel <- mc_s3$cohort %in% c("HRS","SHARE","ELSA","KLoSA")
m_s3_b <- meta_dl2(mc_s3$beta[sel], mc_s3$beta_se[sel], "beta SHARE+w7")
m_s3_d <- meta_dl2(mc_s3$delta60[sel], mc_s3$delta60_se[sel], "delta60 SHARE+w7")
s3_meta <- rbind(m_main_b, m_s3_b, m_main_d, m_s3_d)
print(s3_meta, digits = 4, row.names = FALSE)
write.csv(s3_meta, file.path(s5, "s3_meta.csv"), row.names = FALSE)
write.csv(data.frame(cohort = "SHARE+w7", n_intervals = nrow(tr7), n_death = sum(tr7$state_to == 4),
    beta = r_s3$par[nb + 2], beta_se = r_s3$se[nb + 2], delta60 = r_s3$outcome["delta60"],
    delta60_se = r_s3$ose[3], alpha = r_s3$par[nb + 1], conv1 = r_s3$conv[1], conv2 = r_s3$conv[2],
    lldiff = r_s3$lldiff, posdef = r_s3$posdef),
    file.path(s5, "s3_share_result.csv"), row.names = FALSE)
cat("S3 DONE\n")

## ================= S10: longitudinal weights (dw_w*, start wave), SHARE main sample =================
mw <- read.csv(file.path(s5, "share_main_longw.csv"), stringsAsFactors = FALSE)
mw <- mw[!is.na(mw$dw) & mw$dw > 0, ]
mw$cl <- paste0("p_", mw$psu)
mw$w_one <- 1
mw$w_within <- ave(mw$dw, mw$country, FUN = function(z) z / mean(z))
cat("S10 subsample rows", nrow(mw), "deaths", sum(mw$state_to == 4), "persons", length(unique(mw$id)),
    "clusters", length(unique(mw$cl)), "\n")
f_s10 <- file.path(s5, "share_main_longw_sub.csv")
write.csv(mw, f_s10, row.names = FALSE, fileEncoding = "UTF-8")

## weighted pseudo-likelihood helpers (same as fit_weighted_all.R)
mk_llvec <- function(P, trans = trans_all, bad = bad_all, has_expo = TRUE) {
  keys <- unique(P$keys); kidx <- match(P$keys, keys)
  idx  <- lapply(keys, function(k) which(kidx == match(k, keys)))
  segs_by_key <- lapply(keys, function(k) P$segs[[which(P$keys == k)[1]]])
  nbase <- length(trans)
  function(par) {
    beta  <- if (has_expo) par[nbase + 2] else 0
    base  <- par[1:nbase]; alpha <- par[nbase + 1]
    if (any(!is.finite(par))) return(rep(-1e10, length(P$sf)))
    Plist <- vector("list", length(keys)); PlistA <- vector("list", length(keys))
    for (ki in seq_along(keys)) {
      sg <- segs_by_key[[ki]]
      for (av in 0:1) {
        M <- diag(4)
        for (r in seq_len(nrow(sg))) {
          b <- sg[r, 1]; dt <- sg[r, 2]
          Qb <- makeQ(base, alpha * (band_mid[b] - 65) / 10, beta * av, trans, bad)
          M <- M %*% mexp(Qb * dt)
        }
        if (av == 1) PlistA[[ki]] <- M else Plist[[ki]] <- M
      }
    }
    out <- numeric(length(P$sf))
    for (ki in seq_along(keys)) {
      ii <- idx[[ki]]; MA <- PlistA[[ki]]; MI <- Plist[[ki]]
      for (i in ii) {
        M0 <- if (P$act[i] == 1) MA else MI
        out[i] <- M0[P$sf[i], P$st[i]]
      }
    }
    lg <- log(out); di <- which(P$death)
    if (length(di) > 0) {
      dens <- numeric(length(di))
      for (j in seq_along(di)) {
        i <- di[j]; b <- P$lastband[i]
        Qb <- makeQ(base, alpha * (band_mid[b] - 65) / 10, beta * P$act[i], trans, bad)
        M0 <- if (P$act[i] == 1) PlistA[[match(P$keys[i], keys)]] else Plist[[match(P$keys[i], keys)]]
        dens[j] <- sum(M0[P$sf[i], 1:3] * Qb[1:3, 4])
      }
      lg[di] <- log(dens)
    }
    lg[!is.finite(lg)] <- -1e10
    lg
  }
}

fit_w <- function(tr, expo, wcol, cluster_col, label, par0) {
  tr <- tr[!is.na(tr[[expo]]), ]
  wv <- as.numeric(tr[[wcol]]); ok <- is.finite(wv) & wv > 0
  tr <- tr[ok, ]; wv <- wv[ok]; wv <- wv / mean(wv)
  cl <- as.character(tr[[cluster_col]])
  P <- prep(tr, expo); lv <- mk_llvec(P)
  nbase <- length(trans_all)
  nll <- function(par) {
    base <- par[1:nbase]; alpha <- par[nbase + 1]
    if (any(base > 5) || any(base < -10) || abs(alpha) > 5 || abs(par[nbase + 2]) > 5) return(1e10)
    v <- lv(par); if (any(v <= -1e9)) return(1e10)
    -sum(wv * v)
  }
  f <- optim(par0, nll, method = "BFGS", hessian = TRUE, control = list(maxit = 1500, reltol = 1e-11))
  par <- f$par; p <- length(par); h <- 1e-4
  S <- matrix(0, nrow(P$tr), p)
  for (j in seq_len(p)) {
    pp <- pm <- par; pp[j] <- pp[j] + h; pm[j] <- pm[j] - h
    S[, j] <- (lv(pp) - lv(pm)) / (2 * h)
  }
  g <- rowsum(S * wv, group = cl)
  B <- crossprod(g); A <- f$hessian
  Ainv <- tryCatch(solve(A), error = function(e) diag(1 / pmax(diag(A), 1e-8)))
  V <- Ainv %*% B %*% Ainv
  se <- sqrt(pmax(0, diag(V)))
  gd <- do.call(cbind, lapply(seq_len(p), function(j) {
    pp <- pm <- par; pp[j] <- pp[j] + h; pm[j] <- pm[j] - h
    (outcome(pp) - outcome(pm)) / (2 * h)
  }))
  ov <- outcome(par)
  ose <- sqrt(pmax(0, diag(gd %*% V %*% t(gd))))
  neff <- sum(wv)^2 / sum(wv^2)
  cat(sprintf("%-34s n=%5d cl=%4d deff=%.2f beta=%.4f (SE %.4f) D60=%.3f (SE %.3f) minEig=%.3g\n",
      label, nrow(P$tr), length(unique(cl)), nrow(P$tr) / neff, par[nbase + 2], se[nbase + 2],
      ov["delta60"], ose[3], min(eigen(A, only.values = TRUE)$values)))
  list(par = par, se = se, outcome = ov, ose = ose, n = nrow(P$tr), label = label)
}

## main-sample reference (no weights) on the same subsample and full sample
r_full <- wf$share
r_sub_eq <- fit_w(mw, "raw_active_prev", "w_one", "cl", "S10 subsample equal-w", wf$share$par)
r_sub_wi <- fit_w(mw, "raw_active_prev", "w_within", "cl", "S10 subsample within-country-w", wf$share$par)
r_sub_pw <- fit_w(mw, "raw_active_prev", "dw", "cl", "S10 subsample population-w", wf$share$par)

s10 <- data.frame(
  analysis = c("main full sample (unweighted)", "subsample, equal weights",
               "subsample, longitudinal w within country", "subsample, longitudinal w population"),
  beta = c(r_full$par[11], r_sub_eq$par[11], r_sub_wi$par[11], r_sub_pw$par[11]),
  beta_se = c(r_full$se[11], r_sub_eq$se[11], r_sub_wi$se[11], r_sub_pw$se[11]),
  delta60 = c(r_full$outcome["delta60"], r_sub_eq$outcome["delta60"], r_sub_wi$outcome["delta60"], r_sub_pw$outcome["delta60"]),
  delta60_se = c(r_full$ose[3], r_sub_eq$ose[3], r_sub_wi$ose[3], r_sub_pw$ose[3]),
  n = c(nrow(read.csv(file.path(w3, "..", "share_transitions_with_activity.csv"))), r_sub_eq$n, r_sub_wi$n, r_sub_pw$n)
)
print(s10, digits = 4, row.names = FALSE)
write.csv(s10, file.path(s5, "s10_share_longw_result.csv"), row.names = FALSE)
cat("S10 DONE\n")
