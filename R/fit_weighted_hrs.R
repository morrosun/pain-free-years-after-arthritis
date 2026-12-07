Sys.setlocale("LC_ALL","English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

## load only the model functions from the main fitting script
Sys.setenv(WEEK3_SOURCE_ONLY = "1")
suppressWarnings(suppressMessages(
  source(file.path(CODE_ROOT, "fit_week3_main.R"), local = .GlobalEnv)))

w1  <- file.path(OUTPUT_ROOT, "week1")
w2  <- file.path(OUTPUT_ROOT, "week2")
w3  <- file.path(OUTPUT_ROOT, "week2", "week3")
ad  <- file.path(OUTPUT_ROOT, "week3_weights")
dir.create(ad, showWarnings = FALSE, recursive = TRUE)

## ---------- per-interval log-likelihood vector (mirrors make_nll exactly) ----------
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
    lg <- log(out)
    di <- which(P$death)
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

## ---------- weighted fit + person-clustered sandwich variance ----------
fit_weighted <- function(file, expo, wcol, label, par0, person_col = "id",
                         trans = trans_all, bad = bad_all, has_expo = TRUE) {
  tr0 <- read.csv(file, stringsAsFactors = FALSE)
  tr0 <- tr0[!is.na(tr0[[expo]]), ]
  wv  <- as.numeric(tr0[[wcol]])
  keep <- is.finite(wv) & wv > 0
  tr0 <- tr0[keep, ]; wv <- wv[keep]
  wv  <- wv / mean(wv)                                 # rescale to mean 1
  P   <- prep(tr0, expo, trans)
  lv  <- mk_llvec(P, trans, bad, has_expo)
  nbase <- length(trans)
  nll <- function(par) {
    base <- par[1:nbase]; alpha <- par[nbase + 1]
    if (any(base > 5) || any(base < -10) || abs(alpha) > 5) return(1e10)
    if (has_expo && abs(par[nbase + 2]) > 5) return(1e10)
    v <- lv(par)
    if (any(v <= -1e9)) return(1e10)
    -sum(wv * v)
  }
  f <- optim(par0, nll, method = "BFGS", hessian = TRUE,
             control = list(maxit = 1500, reltol = 1e-11))
  par <- f$par; p <- length(par); h <- 1e-4
  S <- matrix(0, nrow(P$tr), p)
  for (j in seq_len(p)) {
    pp <- pm <- par; pp[j] <- pp[j] + h; pm[j] <- pm[j] - h
    S[, j] <- (lv(pp) - lv(pm)) / (2 * h)
  }
  g  <- rowsum(S * wv, group = P$tr[[person_col]])
  B  <- crossprod(g)
  A  <- f$hessian
  Ainv <- tryCatch(solve(A), error = function(e) diag(1 / pmax(diag(A), 1e-8)))
  V  <- Ainv %*% B %*% Ainv
  se <- sqrt(pmax(0, diag(V)))
  gd <- do.call(cbind, lapply(seq_len(p), function(j) {
    pp <- pm <- par; pp[j] <- pp[j] + h; pm[j] <- pm[j] - h
    (outcome(pp, trans, bad, has_expo) - outcome(pm, trans, bad, has_expo)) / (2 * h)
  }))
  ov  <- outcome(par, trans, bad, has_expo)
  ose <- sqrt(pmax(0, diag(gd %*% V %*% t(gd))))
  neff <- sum(wv)^2 / sum(wv^2)
  cat(sprintf("%-22s n=%5d persons=%5d  w[min/med/max]=%.2f/%.2f/%.2f  n_eff=%.0f deff=%.2f\n",
              label, nrow(P$tr), length(unique(P$tr[[person_col]])),
              min(wv), median(wv), max(wv), neff, nrow(P$tr) / neff))
  cat(sprintf("%-22s conv=%d alpha=%.4f beta=%.4f (SE %.4f) delta60=%.3f (SE %.3f) loglik=%.2f\n",
              "", f$convergence, par[nbase + 1],
              if (has_expo) par[nbase + 2] else NA, if (has_expo) se[nbase + 2] else NA,
              ov["delta60"], ose["delta60"], -f$value))
  list(par = par, se = se, V = V, fit = f, outcome = ov, ose = ose,
       n = nrow(P$tr), n_person = length(unique(P$tr[[person_col]])),
       neff = neff, w = wv)
}

## ---------- HRS ----------
hrs_file <- file.path(w3, "hrs_transitions_activebin.csv")
wf <- readRDS(file.path(w3, "week3_fits.rds"))

e <- new.env(); load(file.path(AGING_DB_R, "hrs.RData"), envir = e)
hd <- get("hrs", envir = e)
cat("hrs id-like columns:", paste(grep("hhidpn|idauniq|^id$", names(hd), value = TRUE), collapse = ", "), "\n")
idcol <- grep("hhidpn|idauniq|^id$", names(hd), value = TRUE)[1]
## harmonized HRS carries 'wave' (5..15); the transition table carries the interview year
hrs_wave_year <- c(`5` = 1999, `6` = 2002, `7` = 2004, `8` = 2006, `9` = 2008,
                   `10` = 2010, `11` = 2012, `12` = 2014, `13` = 2016, `14` = 2018, `15` = 2020)
wv_num <- suppressWarnings(as.numeric(as.character(hd$wave)))
wt <- data.frame(id = as.character(hd[[idcol]]),
                 year = unname(hrs_wave_year[as.character(wv_num)]),
                 w = suppressWarnings(as.numeric(hd$wtresp)))
wt <- wt[!is.na(wt$year) & !is.na(wt$w) & wt$w > 0, ]
wt <- wt[!duplicated(paste(wt$id, wt$year)), ]
cat("weight rows:", nrow(wt), "| mean wtresp by wave:",
    paste(sprintf("%s:%.0f", names(tapply(wt$w, wt$year, mean)),
                  tapply(wt$w, wt$year, mean)), collapse = " "), "\n")

tr <- read.csv(hrs_file, stringsAsFactors = FALSE)
tr$id <- as.character(tr$id)
tr$wtresp <- wt$w[match(paste(tr$id, tr$year), paste(wt$id, wt$year))]
cat("HRS intervals:", nrow(tr), "| weight matched:", sum(!is.na(tr$wtresp)),
    sprintf("(%.1f%%)", 100 * mean(!is.na(tr$wtresp))), "\n")
trw <- tr[!is.na(tr$wtresp) & tr$wtresp > 0, ]
write.csv(trw, file.path(ad, "hrs_transitions_weighted.csv"), row.names = FALSE)
trw$w_one <- 1
write.csv(trw, file.path(ad, "hrs_transitions_equalw.csv"), row.names = FALSE)

cat("\n--- refit on the same subsample, equal weights (sanity check vs main fit) ---\n")
fit_unw <- fit_weighted(file.path(ad, "hrs_transitions_equalw.csv"), "active_bin2",
                        "w_one", "HRS equal-weight", wf$hrs$par)
cat("\n--- weighted by wtresp ---\n")
fit_w <- fit_weighted(file.path(ad, "hrs_transitions_weighted.csv"), "active_bin2",
                      "wtresp", "HRS wtresp-weighted", wf$hrs$par)

cat("\n=== stored main fit (full 24,036 sample, unweighted) ===\n")
cat(sprintf("HRS main: n_int=%d alpha=%.4f beta=%.4f (SE %.4f) delta60=%.3f (SE %.3f)\n",
            wf$hrs$n_int, wf$hrs$par[10], wf$hrs$par[11], wf$hrs$se[11],
            wf$hrs$outcome["delta60"], wf$hrs$ose["delta60"]))

saveRDS(list(unw = fit_unw, w = fit_w), file.path(ad, "hrs_weighted_fit.rds"))
cat("\nDONE\n")
