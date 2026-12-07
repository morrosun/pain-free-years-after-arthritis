Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

root <- PROJECT_ROOT
bands <- c(50,60,70,80,90)
mid_cur  <- c(47.5,57.5,67.5,77.5,87.5)
mid_true <- c(55,65,75,85,95)
trans_all <- list(c(1,2),c(1,3),c(1,4),c(2,1),c(2,3),c(2,4),c(3,1),c(3,2),c(3,4))
bad_all <- c(1,2,3,5,6,9)
band_of <- function(a) pmin(5, pmax(1, findInterval(a, bands, rightmost.closed = TRUE)))

mexp <- function(A, terms=40) {
  nrm <- max(abs(A)); s <- as.integer(max(0, ceiling(log2(max(nrm,1e-10))) + 1))
  B <- A/2^s; E <- diag(nrow(A)); Tm <- diag(nrow(A))
  for (k in 1:terms) { Tm <- Tm %*% B/k; E <- E + Tm }
  if (s>0) for (i in seq_len(s)) E <- E %*% E
  E
}
Qband <- function(par, b, act, mids) {
  Q <- matrix(0,4,4)
  for (k in 1:9) {
    ae <- if (k %in% bad_all) par[11]*act else 0
    Q[trans_all[[k]][1], trans_all[[k]][2]] <- exp(par[k] + par[10]*(mids[b]-65)/10 + ae)
  }
  for (i in 1:4) Q[i,i] <- -sum(Q[i,])
  Q
}
calc_los <- function(par, act, start_band, mids) {
  M <- array(0, dim = c(3,3,5))
  for (b in 5:1) {
    Q <- Qband(par, b, act, mids)
    Qt <- Q[1:3,1:3, drop = FALSE]
    d <- if (b < 5) bands[b+1] - bands[b] else 12
    W <- solve(Qt) %*% (mexp(Qt*d) - diag(3))
    Pm <- mexp(Q*d)[1:3,1:3, drop = FALSE]
    M[,,b] <- if (b == 5) W else W + Pm %*% M[,,b+1]
  }
  M[,,start_band]
}
fits <- readRDS(file.path(root, "out/week2/week3/week3_fits.rds"))
par0 <- fits$hrs$par
cat("=== band_mid reparameterisation check (fixed calc_los) ===\n")
for (nm in c("current", "shifted")) {
  pr <- if (nm == "current") par0 else c(par0[1:9] - par0[10]*7.5/10, par0[10], par0[11])
  md <- if (nm == "current") mid_cur else mid_true
  l0 <- calc_los(pr, 0, 2, md); l1 <- calc_los(pr, 1, 2, md)
  cat(sprintf("%-8s delta60=%.6f  inactive no-modsev=%.4f  total(inactive)=%.3f\n",
              nm, (l1[1,1]+l1[1,2])-(l0[1,1]+l0[1,2]), l0[1,1]+l0[1,2], sum(l0[1,])))
}
cat("stored delta60:", round(fits$hrs$outcome["delta60"], 6), "\n\n")

## ============ probability-vs-density likelihood ============
tr <- read.csv(file.path(root, "out/week2/week3/hrs_transitions_activebin.csv"), stringsAsFactors = FALSE)
tr <- tr[!is.na(tr$state_from) & !is.na(tr$state_to) & !is.na(tr$gap_years) & tr$gap_years > 0, ]
tr <- tr[!is.na(tr$active_bin2), ]
sf <- as.integer(tr$state_from); st <- as.integer(tr$state_to)
gap <- tr$gap_years; age0 <- tr$age; act <- tr$active_bin2

## build per-interval band segments (same rule as main analysis)
segs <- vector("list", nrow(tr))
for (i in seq_len(nrow(tr))) {
  a <- age0[i]; rem <- gap[i]; out <- list()
  while (rem > 1e-8) {
    b <- band_of(a); up <- if (b >= 5) Inf else bands[b+1]
    dt <- if (is.infinite(up)) rem else min(rem, up - a)
    if (dt <= 1e-8) { a <- a + 1e-6; next }
    out[[length(out)+1]] <- c(b, dt); a <- a + dt; rem <- rem - dt
  }
  segs[[i]] <- do.call(rbind, out)
}
nll_prob <- function(par) {
  if (any(!is.finite(par))) return(1e10)
  if (any(par[1:9] > 5) || any(par[1:9] < -10) || abs(par[10]) > 5 || abs(par[11]) > 5) return(1e10)
  ll <- 0
  for (i in seq_len(nrow(tr))) {
    M <- diag(4); sg <- segs[[i]]
    for (r in seq_len(nrow(sg))) {
      M <- M %*% mexp(Qband(par, sg[r,1], act[i], mid_cur) * sg[r,2])
    }
    p <- M[sf[i], st[i]]
    if (p <= 0) return(1e10)
    ll <- ll + log(p)
  }
  -ll
}
p0 <- par0   # start from density-version optimum
cat("fitting probability-likelihood version (death as observed state)...\n")
t0 <- Sys.time()
fp <- optim(p0, nll_prob, method = "BFGS", hessian = TRUE,
            control = list(maxit = 2000, reltol = 1e-10))
fp2 <- optim(fp$par, nll_prob, method = "BFGS", hessian = TRUE,
             control = list(maxit = 2000, reltol = 1e-12))
cat("elapsed", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "min\n")
cat("conv:", fp2$convergence, " loglik:", round(-fp2$value, 4), "\n")
parp <- fp2$par
## SE
Hc <- fp2$hessian; dg <- diag(Hc); diag(Hc) <- pmin(dg, 1e6)
V <- tryCatch(solve(Hc), error = function(e) diag(1/pmax(dg,1e-6), length(parp)))
sep <- sqrt(pmax(0, diag(V)))
cat(sprintf("DENSITY version : alpha=%.4f (%.4f)  beta=%.4f (%.4f)  loglik=%.2f\n",
            par0[10], fits$hrs$se[10], par0[11], fits$hrs$se[11], -fits$hrs$fit$value))
cat(sprintf("PROBABILITY ver.: alpha=%.4f (%.4f)  beta=%.4f (%.4f)  loglik=%.2f\n",
            parp[10], sep[10], parp[11], sep[11], -fp2$value))

for (nm in c("density", "probability")) {
  pr <- if (nm == "density") par0 else parp
  l0 <- calc_los(pr, 0, 2, mid_cur); l1 <- calc_los(pr, 1, 2, mid_cur)
  cat(sprintf("%-12s delta60=%.4f  inactive=%.4f active=%.4f total_inactive=%.3f\n", nm,
              (l1[1,1]+l1[1,2])-(l0[1,1]+l0[1,2]), l0[1,1]+l0[1,2], l1[1,1]+l1[1,2], sum(l0[1,])))
}
saveRDS(list(par = parp, se = sep, hessian = V, loglik = -fp2$value),
        file.path(root, "out/week2/week3/audit_hrs_probability.rds"))
