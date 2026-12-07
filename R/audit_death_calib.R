Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

root <- PROJECT_ROOT
bands <- c(50,60,70,80,90)
band_mid_current <- c(47.5,57.5,67.5,77.5,87.5)
band_mid_true    <- c(55,65,75,85,95)
trans_all <- list(c(1,2),c(1,3),c(1,4),c(2,1),c(2,3),c(2,4),c(3,1),c(3,2),c(3,4))
bad_all <- c(1,2,3,5,6,9)
mexp <- function(A, terms=40) {
  nrm <- max(abs(A)); s <- as.integer(max(0, ceiling(log2(max(nrm,1e-10))) + 1))
  B <- A/2^s; E <- diag(nrow(A)); Tm <- diag(nrow(A))
  for (k in 1:terms) { Tm <- Tm %*% B/k; E <- E + Tm }
  if (s>0) for (i in seq_len(s)) E <- E %*% E
  E
}
makeQ <- function(par, age, act, mids) {
  b <- pmin(5, pmax(1, findInterval(age, bands, rightmost.closed = TRUE)))
  Q <- matrix(0,4,4)
  for (k in 1:9) {
    ae <- if (k %in% bad_all) par[11]*act else 0
    Q[trans_all[[k]][1], trans_all[[k]][2]] <- exp(par[k] + par[10]*(mids[b]-65)/10 + ae)
  }
  for (i in 1:4) Q[i,i] <- -sum(Q[i,])
  Q
}

fits <- readRDS(file.path(root, "out/week2/week3/week3_fits.rds"))
tr <- read.csv(file.path(root, "out/week2/week3/hrs_transitions_activebin.csv"), stringsAsFactors = FALSE)
tr <- tr[!is.na(tr$state_from) & !is.na(tr$state_to) & !is.na(tr$gap_years) & tr$gap_years > 0, ]
tr <- tr[!is.na(tr$active_bin2), ]

## 1. model-predicted number of deaths over all intervals
pred_deaths <- function(par, mids) {
  s <- 0
  for (i in seq_len(nrow(tr))) {
    Q <- makeQ(par, tr$age[i] + tr$gap_years[i]/2, tr$active_bin2[i], mids)
    P <- mexp(Q*tr$gap_years[i])
    s <- s + P[tr$state_from[i], 4]
  }
  s
}
par0 <- fits$hrs$par
cat("actual deaths:", sum(tr$state_to == 4), "\n")
cat("model-predicted deaths (current mids):", round(pred_deaths(par0, band_mid_current), 1), "\n")
cat("model-predicted deaths (true mids)  :", round(pred_deaths(par0, band_mid_true), 1), "\n")

## 2. life expectancy from age 60 implied by the fitted model
life_exp <- function(par, act, mids, maxage = 110, step = 0.05) {
  p <- c(1,0,0,0); age <- 60; alive <- 0
  while (age < maxage) {
    Q <- makeQ(par, age + step/2, act, mids)
    s <- sum(p[1:3])
    alive <- alive + s*step
    p <- as.numeric(p %*% mexp(Q*step))
    age <- age + step
  }
  alive
}
cat("\n--- life expectancy from age 60 (model) ---\n")
for (m in list(cur = band_mid_current, true = band_mid_true)) {
  cat(sprintf("%s mids: inactive %.2f y | active %.2f y\n", names(m)[1],
              life_exp(par0, 0, m), life_exp(par0, 1, m)))
}

## 3. reparameterisation check: shift mids by +7.5, refit-free LOS recompute
calc_los <- function(par, act, start_band, mids) {
  M <- array(0, dim = c(3,3,5))
  for (b in 5:1) {
    Q <- makeQ(par, mids[b], act, mids)
    Qt <- Q[1:3,1:3, drop = FALSE]
    d <- if (b < 5) bands[b+1] - bands[b] else 12
    W <- solve(Qt) %*% (mexp(Qt*d) - diag(3))
    Pm <- mexp(Q*d)[1:3,1:3, drop = FALSE]
    M[,,b] <- if (b == 5) W else W + Pm %*% M[,,b+1]
  }
  M[,,start_band]
}
theta_true <- par0[1:9] - par0[10]*7.5/10
par_true <- c(theta_true, par0[10], par0[11])
for (nm in c("current", "shifted")) {
  pr <- if (nm == "current") par0 else par_true
  md <- if (nm == "current") band_mid_current else band_mid_true
  l0 <- calc_los(pr, 0, 2, md); l1 <- calc_los(pr, 1, 2, md)
  d60 <- (l1[1,1]+l1[1,2]) - (l0[1,1]+l0[1,2])
  cat(sprintf("%s mids: delta60 = %.6f | inactive no-modsev = %.4f\n", nm, d60, l0[1,1]+l0[1,2]))
}
cat("\nstored delta60:", round(fits$hrs$outcome["delta60"], 6), "\n")
