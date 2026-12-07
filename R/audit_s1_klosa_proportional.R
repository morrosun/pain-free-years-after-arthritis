Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

root <- PROJECT_ROOT
w3 <- file.path(root, "out/week2/week3")
bands <- c(50,60,70,80,90); band_mid <- c(47.5,57.5,67.5,77.5,87.5)
band_of <- function(a) pmin(5, pmax(1, findInterval(a, bands, rightmost.closed = TRUE)))
trans_all <- list(c(1,2),c(1,3),c(1,4),c(2,1),c(2,3),c(2,4),c(3,1),c(3,2),c(3,4))
bad_all <- c(1,2,3,5,6,9)

mexp <- function(A, terms = 40) {
  nrm <- max(abs(A)); s <- as.integer(max(0, ceiling(log2(max(nrm,1e-10))) + 1))
  B <- A/2^s; E <- diag(nrow(A)); Tm <- diag(nrow(A))
  for (k in 1:terms) { Tm <- Tm %*% B/k; E <- E + Tm }
  if (s>0) for (i in seq_len(s)) E <- E %*% E
  E
}

S1 <- TRUE
infile <- file.path(root, if (S1) "out/week1_s1/klosa_transitions_severe.csv"
                             else "out/week2/klosa_transitions_with_activity.csv")
tr <- read.csv(infile, stringsAsFactors = FALSE)
if (S1) {
  ## activity lives in the week-2 supplement; borrow it by id-year
  src2 <- read.csv(file.path(root, "out/week2/klosa_transitions_with_activity.csv"), stringsAsFactors = FALSE)
  tr$raw_active_prev <- src2$raw_active_prev[match(paste(tr$id, tr$year), paste(src2$id, src2$year))]
}
tr <- tr[!is.na(tr$state_from) & !is.na(tr$state_to) & !is.na(tr$gap_years) & tr$gap_years > 0, ]
tr <- tr[!is.na(tr$raw_active_prev), ]
crude <- function(f, t) sum(tr$state_from == f & tr$state_to == t) / sum(tr$gap_years[tr$state_from == f])
c14 <- crude(1,4); c24 <- crude(2,4); c34 <- crude(3,4)
k <- c(c24/c14, c34/c14)
cat(sprintf("crude 1->4 %.4f | 2->4 %.4f | 3->4 %.4f\n", c14, c24, c34))
cat(sprintf("proportionality constants: k(2->4/1->4)=%.3f  k(3->4/1->4)=%.3f\n", k[1], k[2]))

## build segments
sf <- as.integer(tr$state_from); st <- as.integer(tr$state_to)
segs <- vector("list", nrow(tr)); lastband <- integer(nrow(tr))
for (i in seq_len(nrow(tr))) {
  a <- tr$age[i]; rem <- tr$gap_years[i]; ps <- list()
  while (rem > 1e-8) {
    b <- band_of(a); up <- if (b >= 5) Inf else bands[b+1]
    dt <- if (is.infinite(up)) rem else min(rem, up - a)
    if (dt <= 1e-8) { a <- a + 1e-6; next }
    ps[[length(ps)+1]] <- c(b, dt); a <- a + dt; rem <- rem - dt
  }
  segs[[i]] <- do.call(rbind, ps); lastband[i] <- segs[[i]][nrow(segs[[i]]),1]
}
act <- as.numeric(tr$raw_active_prev)
keys <- vapply(segs, function(z) paste(z[,1], sprintf("%.3f", z[,2]), sep=":", collapse="|"), "")
uk <- unique(keys); kidx <- match(keys, uk)
idx <- lapply(seq_along(uk), function(j) which(kidx == j))
segs_by_key <- lapply(seq_along(uk), function(j) segs[[which(keys == uk[j])[1]]])

Qband <- function(p7, alpha, beta, b, av) {
  ae <- alpha*(band_mid[b]-65)/10
  Q <- matrix(0,4,4)
  pos <- c(1,2,3,4,5,7,8)
  for (j in seq_along(pos)) {
    ki <- pos[j]; tt <- trans_all[[ki]]
    eff <- if (ki %in% bad_all) beta*av else 0
    Q[tt[1], tt[2]] <- exp(p7[j] + ae + eff)
  }
  Q[2,4] <- Q[1,4] * k[1]     # inherits the age and activity effect of 1->4
  Q[3,4] <- Q[1,4] * k[2]
  for (i in 1:4) Q[i,i] <- -sum(Q[i,])
  Q
}

nll_prop <- function(par) {
  p7 <- par[1:7]; alpha <- par[8]; beta <- par[9]
  if (any(!is.finite(par)) || any(p7 > 5) || any(p7 < -10) || abs(alpha) > 5 || abs(beta) > 5) return(1e10)
  Pn <- vector("list", length(uk)); Pa <- vector("list", length(uk))
  for (j in seq_along(uk)) {
    sg <- segs_by_key[[j]]
    for (av in 0:1) {
      M <- diag(4)
      for (r in seq_len(nrow(sg))) M <- M %*% mexp(Qband(p7, alpha, beta, sg[r,1], av) * sg[r,2])
      if (av == 0) Pn[[j]] <- M else Pa[[j]] <- M
    }
  }
  prob <- numeric(length(sf))
  for (j in seq_along(uk)) for (i in idx[[j]])
    prob[i] <- (if (act[i] == 1) Pa[[j]] else Pn[[j]])[sf[i], st[i]]
  di <- which(st == 4)
  if (any(prob[-di] <= 0)) return(1e10)
  ll <- sum(log(prob[-di]))
  for (i in di) {
    b <- lastband[i]
    Qb <- Qband(p7, alpha, beta, b, act[i])
    M0 <- if (act[i] == 1) Pa[[match(keys[i], uk)]] else Pn[[match(keys[i], uk)]]
    dens <- sum(M0[sf[i], 1:3] * Qb[1:3, 4])
    if (dens <= 0) return(1e10)
    ll <- ll + log(dens)
  }
  -ll
}

old <- readRDS(file.path(w3, "s1_severe_fits.rds"))$klosa
p0 <- c(old$par[c(1:5,7,8)], old$par[10], old$par[11])
cat("\nfitting proportional-constraint model...\n")
t0 <- Sys.time()
f1 <- optim(p0, nll_prop, method = "BFGS", hessian = TRUE, control = list(maxit = 4000, reltol = 1e-12))
f2 <- optim(f1$par, nll_prop, method = "BFGS", hessian = TRUE, control = list(maxit = 4000, reltol = 1e-12))
cat("elapsed", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "min | conv", f2$convergence,
    "| loglik", round(-f2$value, 3), "| LLdiff", signif(abs(f1$value - f2$value), 3), "\n")
ev <- eigen(f2$hessian, symmetric = TRUE, only.values = TRUE)$values
cat("eigenvalues:", signif(sort(ev), 4), "\nmin:", signif(min(ev), 4), "posdef:", all(ev > 0), "\n")
Hc <- f2$hessian; dg <- diag(Hc); diag(Hc) <- pmin(dg, 1e6)
V <- solve(Hc); se <- sqrt(pmax(0, diag(V)))
par <- f2$par
cat(sprintf("alpha = %.4f (%.4f) | beta = %.4f (%.4f)\n", par[8], se[8], par[9], se[9]))

## delta60 via delta method on the 9-parameter vector
outcome_prop <- function(pp) {
  Qf <- function(b, av) Qband(pp[1:7], pp[8], pp[9], b, av)
  los <- function(av, sb) {
    M <- array(0, dim = c(3,3,5))
    for (b in 5:1) {
      Q <- Qf(b, av); Qt <- Q[1:3,1:3, drop = FALSE]
      d <- if (b < 5) bands[b+1]-bands[b] else 12
      W <- solve(Qt) %*% (mexp(Qt*d) - diag(3))
      Pm <- mexp(Q*d)[1:3,1:3, drop = FALSE]
      M[,,b] <- if (b == 5) W else W + Pm %*% M[,,b+1]
    }
    M[,,sb]
  }
  l0 <- los(0, 2); l1 <- los(1, 2)
  c(np_inact = l0[1,1]+l0[1,2], np_act = l1[1,1]+l1[1,2],
    delta = (l1[1,1]+l1[1,2]) - (l0[1,1]+l0[1,2]))
}
h <- 1e-4
g <- do.call(cbind, lapply(seq_along(par), function(j) {
  pp <- pm <- par; pp[j] <- pp[j]+h; pm[j] <- pm[j]-h
  (outcome_prop(pp) - outcome_prop(pm))/(2*h)
}))
ov <- outcome_prop(par); ose <- sqrt(pmax(0, diag(g %*% V %*% t(g))))
cat(sprintf("delta60 = %.4f (%.4f) | no-modsev inactive %.3f active %.3f\n", ov["delta"], ose[3], ov[1], ov[2]))

## predicted deaths
pd <- sum(vapply(seq_len(nrow(tr)), function(i) {
  M <- diag(4); sg <- segs[[i]]
  for (r in seq_len(nrow(sg))) M <- M %*% mexp(Qband(par[1:7], par[8], par[9], sg[r,1], act[i]) * sg[r,2])
  M[sf[i], 4]
}, 1))
cat("actual deaths:", sum(st == 4), "| predicted:", round(pd, 1), "\n")

saveRDS(list(par = par, se = se, V = V, loglik = -f2$value, k = k,
             delta60 = ov["delta"], delta60_se = ose[3], outcome = ov, ose = ose),
        file.path(w3, "s1_klosa_proportional_fit.rds"))

cmp <- data.frame(
  model = c("free (unidentified)", "fixed at crude", "proportional to 1->4"),
  alpha = c(old$par[10], 0.1039, par[8]),
  beta  = c(old$par[11], -0.3650, par[9]),
  beta_se = c(old$se[11], 0.1437, se[9]),
  delta60 = c(old$outcome["delta60"], 4.5883, ov["delta"]),
  delta60_se = c(old$ose[3], 1.7625, ose[3]),
  pred_deaths = c(47.6, 50.3, pd),
  min_eig = c(min(eigen(old$fit$hessian, only.values=TRUE)$values), 1.1e-16, min(ev))
)
cat("\n=== KLoSA variants ===\n"); print(cmp, digits = 4)
