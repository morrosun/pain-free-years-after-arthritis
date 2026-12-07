Sys.setlocale("LC_ALL","English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

Sys.setenv(WEEK3_SOURCE_ONLY = "1")
suppressWarnings(suppressMessages(
  source(file.path(CODE_ROOT, "fit_week3_main.R"), local = .GlobalEnv)))

w2 <- file.path(OUTPUT_ROOT, "week2")
w3 <- file.path(OUTPUT_ROOT, "week2", "week3")
ad <- file.path(OUTPUT_ROOT, "week3_weights")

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

d60v <- function(x) { if (!is.null(names(x)) && "delta60" %in% names(x)) as.numeric(x["delta60"]) else as.numeric(x)[3] }

fit_w <- function(tr, expo, wcol, cluster_col, label, par0, verbose = TRUE) {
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
  f <- optim(par0, nll, method = "BFGS", hessian = TRUE,
             control = list(maxit = 1500, reltol = 1e-11))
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
  k60 <- which(names(ov) == "delta60")
  neff <- sum(wv)^2 / sum(wv^2)
  ev <- eigen(A, only.values = TRUE)$values
  if (verbose) cat(sprintf("%-28s n=%5d cl=%4d n_eff=%.0f deff=%.2f alpha=%.4f beta=%.4f (SE %.4f) D60=%.3f (SE %.3f) minEig=%.3g\n",
      label, nrow(P$tr), length(unique(cl)), neff, nrow(P$tr)/neff, par[nbase+1],
      par[nbase+2], se[nbase+2], d60v(ov), d60v(ose), min(ev)))
  list(par = par, se = se, V = V, outcome = ov, ose = ose, n = nrow(P$tr),
       n_cl = length(unique(cl)), neff = neff, label = label)
}

meta_dl2 <- function(y, se, lab) {
  ok <- is.finite(y) & is.finite(se) & se > 0
  y <- y[ok]; se <- se[ok]; k <- length(y)
  w <- 1/se^2; mf <- sum(w*y)/sum(w)
  Q <- sum(w*(y-mf)^2); C <- sum(w) - sum(w^2)/sum(w)
  tau2 <- max(0, (Q-(k-1))/C); I2 <- max(0, (Q-(k-1))/Q)*100
  ws <- 1/(se^2+tau2); mu <- sum(ws*y)/sum(ws); sem <- sqrt(1/sum(ws))
  data.frame(outcome = lab, k = k, est = mu, se = sem, lo = mu-1.96*sem, hi = mu+1.96*sem,
             pi_lo = mu-1.96*sqrt(sem^2+tau2), pi_hi = mu+1.96*sqrt(sem^2+tau2), tau2 = tau2, I2 = I2)
}

wf <- readRDS(file.path(w3, "week3_fits.rds"))
kf <- readRDS(file.path(w3, "klosa_proportional_fit.rds"))
cat("KLoSA proportional fit fields:", paste(names(kf), collapse = ", "), "\n")

## ---------- HRS ----------
e <- new.env(); load(file.path(AGING_DB_R, "hrs.RData"), envir = e)
hd <- get("hrs", envir = e)
hrs_wy <- c(`5`=1999,`6`=2002,`7`=2004,`8`=2006,`9`=2008,`10`=2010,`11`=2012,`12`=2014,`13`=2016,`14`=2018,`15`=2020)
wt <- data.frame(id = as.character(hd$hhidpn),
                 year = unname(hrs_wy[as.character(as.numeric(as.character(hd$wave)))]),
                 wt = suppressWarnings(as.numeric(hd$wtresp)))
wt <- wt[!is.na(wt$year) & !is.na(wt$wt) & wt$wt > 0, ]
wt <- wt[!duplicated(paste(wt$id, wt$year)), ]
rm(hd); gc(verbose = FALSE)

tr <- read.csv(file.path(w3, "hrs_transitions_activebin.csv"), stringsAsFactors = FALSE)
tr$id <- as.character(tr$id)
tr$wt <- wt$wt[match(paste(tr$id, tr$year), paste(wt$id, wt$year))]
cat("HRS: weight matched", sum(!is.na(tr$wt)), "of", nrow(tr), "\n")
tr <- tr[!is.na(tr$wt) & tr$wt > 0, ]
cat("  retained intervals", nrow(tr), "deaths", sum(tr$state_to == 4), "persons", length(unique(tr$id)), "\n")
tr$w_one <- 1
h_eq <- fit_w(tr, "active_bin2", "w_one", "id", "HRS equal-w (sub)", wf$hrs$par)
h_w  <- fit_w(tr, "active_bin2", "wt", "id", "HRS survey-weighted", wf$hrs$par)

## ---------- SHARE ----------
sh <- read.csv(file.path(w2, "share_transitions_with_activity.csv"), stringsAsFactors = FALSE)
sh$id <- as.character(sh$id)
ymap <- c(`5` = 2012, `6` = 2014, `8` = 2019)
allw <- do.call(rbind, lapply(c(5, 6, 8), function(w) {
  d <- read.csv(file.path(ad, sprintf("share_w%d_weights.csv", w)), stringsAsFactors = FALSE,
                fileEncoding = "UTF-8-BOM")
  data.frame(id = trimws(as.character(d$mergeid)), year = unname(ymap[as.character(w)]),
             wt = as.numeric(d$wt), psu = as.character(d$psu), stringsAsFactors = FALSE)
}))
allw <- allw[!is.na(allw$wt) & allw$wt > 0, ]
cat("SHARE weight table rows:", nrow(allw), " psu non-NA:", sum(!is.na(allw$psu)),
    " unique psu:", length(unique(na.omit(allw$psu))), "\n")
m <- match(paste(sh$id, sh$year), paste(allw$id, allw$year))
sh$wt  <- allw$wt[m]
sh$psu <- allw$psu[m]
cat("SHARE: weight matched", sum(!is.na(sh$wt)), "of", nrow(sh),
    "| psu matched", sum(!is.na(sh$psu)), "\n")
sh <- sh[!is.na(sh$wt) & sh$wt > 0, ]
sh$cl <- ifelse(is.na(sh$psu) | sh$psu == "", paste0("id_", sh$id), paste0("p_", sh$psu))
cat("  retained intervals", nrow(sh), "deaths", sum(sh$state_to == 4),
    "persons", length(unique(sh$id)), "clusters", length(unique(sh$cl)), "\n")
sh$w_one <- 1
sh$cc <- sub("-.*$", "", sh$id)
## variant: normalise weights within country, so each country keeps its sample share
## (separates within-country representativeness from between-country population weighting)
sh$w_within <- ave(sh$wt, sh$cc, FUN = function(z) z / mean(z))
s_eq <- fit_w(sh, "raw_active_prev", "w_one",    "cl", "SHARE equal-w (sub)", wf$share$par)
s_wi <- fit_w(sh, "raw_active_prev", "w_within", "cl", "SHARE within-country w", wf$share$par)
s_w  <- fit_w(sh, "raw_active_prev", "wt",       "cl", "SHARE population-w", wf$share$par)

## ---------- KLoSA / ELSA from stored fits ----------
d60v <- function(x) { if (!is.null(names(x)) && "delta60" %in% names(x)) as.numeric(x["delta60"]) else as.numeric(x)[3] }
b_kl <- kf$par[9]; s_kl <- kf$se[9]; d_kl <- kf$delta60; ds_kl <- kf$delta60_se
cat(sprintf("\nKLoSA (proportional): beta=%.4f (SE %.4f)  D60=%.3f (SE %.3f)\n", b_kl, s_kl, d_kl, ds_kl))
b_el <- wf$elsa$par[11]; s_el <- wf$elsa$se[11]
d_el <- d60v(wf$elsa$outcome); ds_el <- d60v(wf$elsa$ose)
h60 <- d60v
d_hr_m <- d60v(wf$hrs$outcome); ds_hr_m <- d60v(wf$hrs$ose)
d_sh_m <- d60v(wf$share$outcome); ds_sh_m <- d60v(wf$share$ose)

b_main <- c(wf$hrs$par[11], wf$share$par[11], b_el, b_kl)
s_main <- c(wf$hrs$se[11],  wf$share$se[11],  s_el, s_kl)
d_main <- c(d_hr_m, d_sh_m, d_el, d_kl)
ds_main <- c(ds_hr_m, ds_sh_m, ds_el, ds_kl)

b_sub  <- c(h_eq$par[11], s_eq$par[11], b_el, b_kl)
s_sub  <- c(h_eq$se[11],  s_eq$se[11],  s_el, s_kl)
d_sub  <- c(h60(h_eq$outcome), h60(s_eq$outcome), d_el, d_kl)
ds_sub <- c(h60(h_eq$ose), h60(s_eq$ose), ds_el, ds_kl)

b_win  <- c(h_w$par[11], s_wi$par[11], b_el, b_kl)
s_win  <- c(h_w$se[11],  s_wi$se[11],  s_el, s_kl)
d_win  <- c(d60v(h_w$outcome), d60v(s_wi$outcome), d_el, d_kl)
ds_win <- c(d60v(h_w$ose), d60v(s_wi$ose), ds_el, ds_kl)

b_wgt  <- c(h_w$par[11], s_w$par[11], b_el, b_kl)
s_wgt  <- c(h_w$se[11],  s_w$se[11],  s_el, s_kl)
d_wgt  <- c(h60(h_w$outcome), h60(s_w$outcome), d_el, d_kl)
ds_wgt <- c(h60(h_w$ose), h60(s_w$ose), ds_el, ds_kl)

res <- rbind(
  meta_dl2(b_main, s_main, "beta  main (unweighted, full)"),
  meta_dl2(b_sub,  s_sub,  "beta  same subsample, equal weights"),
  meta_dl2(b_win,  s_win,  "beta  subsample, within-country weights"),
  meta_dl2(b_wgt,  s_wgt,  "beta  subsample, population weights"),
  meta_dl2(d_main, ds_main, "delta main (unweighted, full)"),
  meta_dl2(d_sub,  ds_sub,  "delta same subsample, equal weights"),
  meta_dl2(d_win,  ds_win,  "delta subsample, within-country weights"),
  meta_dl2(d_wgt,  ds_wgt,  "delta subsample, population weights"))
cat("\n=== meta-analyses ===\n"); print(res[, c("outcome","est","lo","hi","I2")], digits = 4, row.names = FALSE)

per <- data.frame(cohort = c("HRS","SHARE","ELSA","KLoSA"),
  beta_main = b_main, beta_eq = b_sub, beta_win = b_win, beta_w = b_wgt,
  se_main = s_main, se_eq = s_sub, se_win = s_win, se_w = s_wgt,
  d_main = d_main, d_eq = d_sub, d_win = d_win, d_w = d_wgt,
  dse_main = ds_main, dse_eq = ds_sub, dse_win = ds_win, dse_w = ds_wgt)
cat("\n=== per-cohort ===\n"); print(per, digits = 4, row.names = FALSE)
write.csv(res, file.path(ad, "weighted_meta.csv"), row.names = FALSE)
write.csv(per, file.path(ad, "weighted_per_cohort.csv"), row.names = FALSE)
saveRDS(list(hrs_eq=h_eq, hrs_w=h_w, share_eq=s_eq, share_wi=s_wi, share_w=s_w),
        file.path(ad, "weighted_fits.rds"))
cat("\nDONE\n")
