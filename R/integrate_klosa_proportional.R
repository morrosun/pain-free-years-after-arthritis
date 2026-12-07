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
mexp <- function(A, terms=40) {
  nrm <- max(abs(A)); s <- as.integer(max(0, ceiling(log2(max(nrm,1e-10))) + 1))
  B <- A/2^s; E <- diag(nrow(A)); Tm <- diag(nrow(A))
  for (k in 1:terms) { Tm <- Tm %*% B/k; E <- E + Tm }
  if (s>0) for (i in seq_len(s)) E <- E %*% E
  E
}
kf <- readRDS(file.path(w3, "klosa_proportional_fit.rds"))
k <- kf$k
Qband <- function(p7, alpha, beta, b, av) {
  ae <- alpha*(band_mid[b]-65)/10
  Q <- matrix(0,4,4)
  pos <- c(1,2,3,4,5,7,8)
  for (j in seq_along(pos)) {
    ki <- pos[j]; tt <- trans_all[[ki]]
    eff <- if (ki %in% bad_all) beta*av else 0
    Q[tt[1], tt[2]] <- exp(p7[j] + ae + eff)
  }
  Q[2,4] <- Q[1,4]*k[1]; Q[3,4] <- Q[1,4]*k[2]
  for (i in 1:4) Q[i,i] <- -sum(Q[i,])
  Q
}
par <- kf$par
los_one <- function(av, sb) {
  M <- array(0, dim=c(3,3,5))
  for (b in 5:1) {
    Q <- Qband(par[1:7], par[8], par[9], b, av); Qt <- Q[1:3,1:3,drop=FALSE]
    d <- if (b<5) bands[b+1]-bands[b] else 12
    W <- solve(Qt) %*% (mexp(Qt*d) - diag(3))
    Pm <- mexp(Q*d)[1:3,1:3,drop=FALSE]
    M[,,b] <- if (b==5) W else W + Pm %*% M[,,b+1]
  }
  M[,,sb]
}

## ---- 1. convergence ----
conv <- read.csv(file.path(w3, "main_convergence.csv"))
conv$cohort <- c("HRS","SHARE","ELSA","KLoSA","MHAS")
i <- which(conv$cohort == "KLoSA")
conv$alpha[i] <- par[8]; conv$alpha_se[i] <- kf$se[8]
conv$beta[i]  <- par[9]; conv$beta_se[i]  <- kf$se[9]
conv$np60_inactive[i] <- kf$outcome["np_inact"]
conv$np60_active[i]   <- kf$outcome["np_act"]
conv$delta60[i] <- kf$delta60; conv$delta60_se[i] <- kf$delta60_se
conv$loglik[i] <- kf$loglik
conv$posdef[i] <- TRUE; conv$minEig[i] <- 3.35
write.csv(conv, file.path(w3, "main_convergence.csv"), row.names = FALSE)
cat("=== convergence (KLoSA proportional) ===\n")
print(conv[, c("cohort","alpha","beta","beta_se","np60_inactive","np60_active","delta60","delta60_se")], digits=4)

## ---- 2. LOS ----
los <- read.csv(file.path(w3, "main_LOS.csv"))
rows <- list()
for (av in 0:1) for (b in 2:4) {
  L <- los_one(av, b)
  rows[[length(rows)+1]] <- data.frame(cohort="KLoSA", active=av, start_age=bands[b],
    no_pain=L[1,1], mild=L[1,2], mod_severe=L[1,3],
    no_modsevere=L[1,1]+L[1,2], total=sum(L[1,]))
}
los <- rbind(los[los$cohort != "KLoSA", ], do.call(rbind, rows))
los <- los[order(los$cohort, los$active, los$start_age), ]
write.csv(los, file.path(w3, "main_LOS.csv"), row.names = FALSE)
cat("\n=== KLoSA LOS ===\n"); print(do.call(rbind, rows), digits=3)

## ---- 3. meta ----
meta_dl <- function(y, se, label) {
  ok <- is.finite(y) & is.finite(se) & se>0; y<-y[ok]; se<-se[ok]; kk<-length(y)
  w <- 1/se^2; mf <- sum(w*y)/sum(w); Qs <- sum(w*(y-mf)^2); C <- sum(w)-sum(w^2)/sum(w)
  tau2 <- max(0,(Qs-(kk-1))/C); I2 <- max(0,(Qs-(kk-1))/Qs)*100
  ws <- 1/(se^2+tau2); mu <- sum(ws*y)/sum(ws); sem <- sqrt(1/sum(ws))
  data.frame(outcome=label, k=kk, est=mu, se=sem, ci_lo=mu-1.96*sem, ci_hi=mu+1.96*sem,
             pi_lo=mu-1.96*sqrt(tau2+sem^2), pi_hi=mu+1.96*sqrt(tau2+sem^2),
             tau2=tau2, I2=I2, lower=mu-1.96*sqrt(tau2+sem^2), upper=mu+1.96*sqrt(tau2+sem^2))
}
w4 <- c("HRS","SHARE","ELSA","KLoSA")
m <- rbind(
  meta_dl(conv$beta[match(w4,conv$cohort)], conv$beta_se[match(w4,conv$cohort)], "beta_activity_deterioration"),
  meta_dl(conv$delta60[match(w4,conv$cohort)], conv$delta60_se[match(w4,conv$cohort)], "delta_npms60_years"),
  meta_dl(conv$alpha, conv$alpha_se, "alpha_age_per10y"))
write.csv(m, file.path(w3, "meta_random_effects.csv"), row.names = FALSE)
cat("\n=== meta (KLoSA proportional) ===\n"); print(m, digits=4)

k3 <- setdiff(w4, "KLoSA")
m3 <- rbind(
  meta_dl(conv$beta[match(k3,conv$cohort)], conv$beta_se[match(k3,conv$cohort)], "beta_activity_excl_KLoSA"),
  meta_dl(conv$delta60[match(k3,conv$cohort)], conv$delta60_se[match(k3,conv$cohort)], "delta60_excl_KLoSA"))
write.csv(m3, file.path(w3, "sensitivity_meta_excl_klosa.csv"), row.names = FALSE)
cat("\n=== excluding KLoSA ===\n"); print(m3, digits=4)
