Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

suppressPackageStartupMessages({ library(expm) })
outdir <- file.path(OUTPUT_ROOT, "week2", "week3")
cat("expm version:", as.character(packageVersion("expm")), "\n\n")

mexp <- function(A, terms=30) {
  nrm <- max(abs(A)); s <- as.integer(max(0, ceiling(log2(max(nrm,1e-10))) + 1))
  B <- A/2^s; E <- diag(nrow(A)); Tm <- diag(nrow(A))
  for (k in 1:terms) { Tm <- Tm %*% B/k; E <- E + Tm }
  if (s>0) for (i in seq_len(s)) E <- E %*% E
  E
}
trans_all <- list(c(1,2),c(1,3),c(1,4),c(2,1),c(2,3),c(2,4),c(3,1),c(3,2),c(3,4))
bad_all <- c(1,2,3,5,6,9)
bands <- c(50,60,70,80,90); band_mid <- c(47.5,57.5,67.5,77.5,87.5)
makeQ <- function(base, age_eff, act_eff, trans, bad) {
  Q <- matrix(0,4,4)
  for (k in seq_along(trans)) {
    ae <- if (k %in% bad) act_eff else 0
    Q[trans[[k]][1], trans[[k]][2]] <- exp(base[k] + age_eff + ae)
  }
  for (i in 1:4) Q[i,i] <- -sum(Q[i,])
  Q
}

set.seed(20261206)
maxdiff <- 0
for (i in 1:100) {
  base <- rnorm(9, mean = log(0.05), sd = 1.5)
  Q <- makeQ(base, rnorm(1,0,0.5), rnorm(1,0,0.3), trans_all, bad_all)
  d <- max(abs(mexp(Q) - expm(Q)))
  if (d > maxdiff) maxdiff <- d
}
cat(sprintf("Test1 random Q (n=100): max |mexp - expm| = %.3e\n", maxdiff))

maxdiff2 <- 0
for (i in 1:50) {
  base <- rnorm(9, mean = log(0.1), sd = 1.0)
  Q <- makeQ(base, 0.5, -0.4, trans_all, bad_all)
  for (dt in c(1,5,10)) {
    d <- max(abs(mexp(Q*dt) - expm(Q*dt)))
    if (d > maxdiff2) maxdiff2 <- d
  }
}
cat(sprintf("Test2 longer horizon (n=150): max |diff| = %.3e\n", maxdiff2))

maxdiff3 <- 0
test_cases <- list(
  c(log(.001),log(.001),log(2),log(.001),log(.001),log(2),log(.001),log(.001),log(2)),
  c(log(1),log(1),log(1),log(1),log(1),log(1),log(1),log(1),log(1)),
  c(rep(log(0.01),9))
)
for (b in test_cases) {
  Q <- makeQ(b, 0, 0, trans_all, bad_all)
  for (dt in c(0.5,1,3,8)) {
    d <- max(abs(mexp(Q*dt) - expm(Q*dt)))
    if (d > maxdiff3) maxdiff3 <- d
  }
}
cat(sprintf("Test3 extreme params (n=12): max |diff| = %.3e\n", maxdiff3))

fits <- readRDS(file.path(outdir, "week3_fits.rds"))
r <- fits$hrs
par <- r$par; nb <- length(r$trans)
base <- par[1:nb]; alpha <- par[nb+1]; beta <- par[nb+2]
cat(sprintf("\nHRS opt: alpha=%.6f beta=%.6f  stored loglik=%.6f\n",
            alpha, beta, -r$fit$value))

P <- r$P
keys <- unique(P$keys); kidx <- match(P$keys, keys)
segs_by_key <- lapply(keys, function(k) P$segs[[which(P$keys==k)[1]]])
compute_probs <- function(expfn) {
  Plist <- vector("list", length(keys)); PlistA <- vector("list", length(keys))
  for (ki in seq_along(keys)) {
    sg <- segs_by_key[[ki]]
    for (av in 0:1) {
      M <- diag(4)
      for (rr in seq_len(nrow(sg))) {
        b <- sg[rr,1]; dt <- sg[rr,2]
        Qb <- makeQ(base, alpha*(band_mid[b]-65)/10, beta*av, trans_all, bad_all)
        M <- M %*% expfn(Qb*dt)
      }
      if (av==0) Plist[[ki]] <- M else PlistA[[ki]] <- M
    }
  }
  prob <- numeric(length(P$sf))
  for (ki in seq_along(keys)) {
    ii <- which(kidx == ki); MA <- PlistA[[ki]]; MI <- Plist[[ki]]
    for (i in ii) prob[i] <- (if (P$act[i]==1) MA else MI)[P$sf[i], P$st[i]]
  }
  ll <- sum(log(prob))
  di <- which(P$death)
  if (length(di)>0) for (j in seq_len(length(di))) {
    i <- di[j]; b <- P$lastband[i]
    Qb <- makeQ(base, alpha*(band_mid[b]-65)/10, beta*P$act[i], trans_all, bad_all)
    M0 <- if (P$act[i]==1) PlistA[[match(P$keys[i], keys)]] else Plist[[match(P$keys[i], keys)]]
    ll <- ll + log(sum(M0[P$sf[i], 1:3] * Qb[1:3,4]))
  }
  ll
}
ll_own  <- compute_probs(mexp)
ll_gold <- compute_probs(expm)
cat(sprintf("loglik (self mexp) = %.10f\n", ll_own))
cat(sprintf("loglik (expm)      = %.10f\n", ll_gold))
cat(sprintf("abs diff           = %.3e\n", abs(ll_own - ll_gold)))

calc_los_expm <- function(par, act, start_band) {
  nb <- length(trans_all); base <- par[1:nb]; alpha <- par[nb+1]; beta <- par[nb+2]
  M <- array(0, dim=c(3,3,5))
  for (b in 5:1) {
    Q <- makeQ(base, alpha*(band_mid[b]-65)/10, beta*act, trans_all, bad_all)
    Qt <- Q[1:3,1:3,drop=FALSE]
    d <- if (b < 5) bands[b+1]-bands[b] else 12
    W <- solve(Qt) %*% (expm(Qt*d) - diag(3))
    Pm <- expm(Q*d)[1:3,1:3,drop=FALSE]
    M[,,b] <- if (b == 5) W else W + Pm %*% M[,,b+1]
  }
  M[,,start_band]
}
l0 <- calc_los_expm(par, 0, 2); l1 <- calc_los_expm(par, 1, 2)
d60_expm <- (l1[1,1]+l1[1,2]) - (l0[1,1]+l0[1,2])
cat(sprintf("\ndelta60 stored = %.6f\n", r$outcome["delta60"]))
cat(sprintf("delta60 (expm) = %.6f\n", d60_expm))
cat(sprintf("abs diff       = %.3e\n", abs(d60_expm - r$outcome["delta60"])))

cat("\n=== VERDICT ===\n")
ok <- maxdiff < 1e-9 && maxdiff2 < 1e-9 && maxdiff3 < 1e-9 &&
      abs(ll_own - ll_gold) < 1e-6 && abs(d60_expm - r$outcome["delta60"]) < 1e-6
cat(if (ok) "PASS: base R implementation numerically equivalent to expm\n" else "FAIL: discrepancy found\n")
