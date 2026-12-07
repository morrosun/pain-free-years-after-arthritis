Sys.setlocale("LC_ALL", "en_US.UTF-8")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

w1 <- file.path(OUTPUT_ROOT, "week1")
w2 <- file.path(OUTPUT_ROOT, "week2")
outdir <- file.path(w2, "week3")
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

## ---------- model core (identical to fit_age_models.R) ----------
mexp <- function(A, terms=30) {
  if (!all(is.finite(A))) stop("nonfinite")
  nrm <- max(abs(A)); s <- as.integer(max(0, ceiling(log2(max(nrm,1e-10))) + 1))
  B <- A/2^s; E <- diag(nrow(A)); Tm <- diag(nrow(A))
  for (k in 1:terms) { Tm <- Tm %*% B/k; E <- E + Tm }
  if (s>0) for (i in seq_len(s)) E <- E %*% E
  E
}
trans_all <- list(c(1,2),c(1,3),c(1,4),c(2,1),c(2,3),c(2,4),c(3,1),c(3,2),c(3,4))
trans_nojump <- list(c(1,2),c(1,4),c(2,1),c(2,3),c(2,4),c(3,1),c(3,2),c(3,4))
bad_all <- c(1,2,3,5,6,9)
bad_nojump <- c(1,2,4,5,8)  # 1->2,1->4,2->3,2->4,3->4
bands <- c(50,60,70,80,90)
band_mid <- c(47.5,57.5,67.5,77.5,87.5)
band_of <- function(age) pmin(5, pmax(1, findInterval(age, bands, rightmost.closed=TRUE)))

makeQ <- function(base, age_eff, act_eff, trans, bad) {
  Q <- matrix(0,4,4)
  for (k in seq_along(trans)) {
    ae <- if (k %in% bad) act_eff else 0
    Q[trans[[k]][1], trans[[k]][2]] <- exp(base[k] + age_eff + ae)
  }
  for (i in 1:4) Q[i,i] <- -sum(Q[i,])
  Q
}

prep <- function(tr, expo=NULL, trans=trans_all) {
  tr <- tr[!is.na(tr$state_from)&!is.na(tr$state_to)&!is.na(tr$gap_years)&tr$gap_years>0,]
  if (!is.null(expo)) tr <- tr[!is.na(tr[[expo]]),]
  sf <- as.integer(tr$state_from); st <- as.integer(tr$state_to)
  gap <- tr$gap_years; age0 <- tr$age
  death <- st == 4
  keys <- character(nrow(tr)); segs <- vector("list", nrow(tr)); lastband <- integer(nrow(tr))
  for (i in seq_len(nrow(tr))) {
    a <- age0[i]; rem <- gap[i]; ps <- list()
    while (rem > 1e-8) {
      b <- band_of(a); upper <- if (b >= 5) Inf else bands[b+1]
      dt <- if (is.infinite(upper)) rem else min(rem, upper - a)
      if (dt <= 1e-8) { a <- a + 1e-6; next }
      ps[[length(ps)+1]] <- c(b, dt)
      a <- a + dt; rem <- rem - dt
    }
    segs[[i]] <- do.call(rbind, ps)
    keys[i] <- paste(segs[[i]][,1], sprintf("%.3f", segs[[i]][,2]), sep=":", collapse="|")
    lastband[i] <- segs[[i]][nrow(segs[[i]]),1]
  }
  act <- if (is.null(expo)) rep(0, nrow(tr)) else as.numeric(tr[[expo]])
  list(tr=tr, sf=sf, st=st, death=death, keys=keys, segs=segs, lastband=lastband, act=act)
}

make_nll <- function(P, trans=trans_all, bad=bad_all, has_expo=TRUE) {
  keys <- unique(P$keys); kidx <- match(P$keys, keys)
  idx <- lapply(keys, function(k) which(kidx == match(k, keys)))
  segs_by_key <- lapply(keys, function(k) P$segs[[which(P$keys==k)[1]]])
  nbase <- length(trans)
  function(par) {
    beta <- if (has_expo) par[nbase+2] else 0
    base <- par[1:nbase]; alpha <- par[nbase+1]
    if (any(!is.finite(par)) || any(base>5) || any(base< -10) || abs(alpha)>5 || abs(beta)>5) return(1e10)
    Plist <- vector("list", length(keys)); PlistA <- vector("list", length(keys))
    for (ki in seq_along(keys)) {
      sg <- segs_by_key[[ki]]
      for (av in 0:1) {
        M <- diag(4)
        for (r in seq_len(nrow(sg))) {
          b <- sg[r,1]; dt <- sg[r,2]
          Qb <- makeQ(base, alpha*(band_mid[b]-65)/10, beta*av, trans, bad)
          M <- M %*% mexp(Qb*dt)
        }
        if (av==0) Plist[[ki]] <- M else PlistA[[ki]] <- M
      }
    }
    prob <- numeric(length(P$sf))
    for (ki in seq_along(keys)) {
      ii <- idx[[ki]]; MA <- PlistA[[ki]]; MI <- Plist[[ki]]
      for (i in ii) {
        M0 <- if (P$act[i]==1) MA else MI
        prob[i] <- M0[P$sf[i], P$st[i]]
      }
    }
    if (any(prob[-which(P$death)]<=0)) return(1e10)
    di <- which(P$death)
    ## death intervals enter through the density only; counting P(sf,4) as well would double-count them
    ll <- if (length(di) == 0) sum(log(prob)) else sum(log(prob[-di]))
    if (length(di)>0) {
      dens <- numeric(length(di))
      for (j in seq_along(di)) {
        i <- di[j]; b <- P$lastband[i]
        Qb <- makeQ(base, alpha*(band_mid[b]-65)/10, beta*P$act[i], trans, bad)
        M0 <- if (P$act[i]==1) PlistA[[match(P$keys[i], keys)]] else Plist[[match(P$keys[i], keys)]]
        tmp <- 0
        for (r in 1:3) tmp <- tmp + M0[P$sf[i], r]*Qb[r,4]
        dens[j] <- tmp
      }
      if (any(dens<=0)) return(1e10)
      ll <- ll + sum(log(dens))
    }
    -ll
  }
}

calc_los <- function(par, act, start_band, trans=trans_all, bad=bad_all, has_expo=TRUE) {
  nb <- length(trans)
  base <- par[1:nb]; alpha <- par[nb+1]; beta <- if (has_expo) par[nb+2] else 0
  M <- array(0, dim=c(3,3,5))
  for (b in 5:1) {
    Q <- makeQ(base, alpha*(band_mid[b]-65)/10, beta*act, trans, bad)
    Qt <- Q[1:3,1:3,drop=FALSE]
    d <- if (b < 5) bands[b+1]-bands[b] else 12
    W <- solve(Qt) %*% (mexp(Qt*d) - diag(3))
    Pm <- mexp(Q*d)[1:3,1:3,drop=FALSE]
    M[,,b] <- if (b == 5) W else W + Pm %*% M[,,b+1]
  }
  M[,,start_band]
}

# no moderate-severe pain years = no_pain + mild
outcome <- function(par, trans=trans_all, bad=bad_all, has_expo=TRUE) {
  v <- c()
  for (b in 2:4) {
    l0 <- calc_los(par, 0, b, trans, bad, has_expo)
    l1 <- calc_los(par, 1, b, trans, bad, has_expo)
    v <- c(v, l0[1,1]+l0[1,2], l1[1,1]+l1[1,2], (l1[1,1]+l1[1,2])-(l0[1,1]+l0[1,2]))
  }
  names(v) <- c("np60_inactive","np60_active","delta60",
                "np70_inactive","np70_active","delta70",
                "np80_inactive","np80_active","delta80")
  v
}

fit_one <- function(db, file, expo=NULL, trans=trans_all, bad=bad_all,
                    has_expo=TRUE, subset_expr=NULL, age_fill=NULL, label=db, par0=NULL) {
  tr <- read.csv(file, stringsAsFactors=FALSE)
  if (!is.null(subset_expr)) tr <- tr[subset_expr,]
  if (!is.null(age_fill)) tr$age[is.na(tr$age)] <- age_fill
  P <- prep(tr, expo, trans)
  nll <- make_nll(P, trans, bad, has_expo)
  nb <- length(trans)
  p0 <- c(rep(log(.1),3), rep(log(.05),3), rep(log(.02), nb-6), 0, if(has_expo) 0 else NULL)
  p1 <- p0 + c(rep(-0.02,nb), 0.05, if(has_expo) -0.1 else NULL)
  if (!is.null(par0)) { p0 <- par0; p1 <- par0 + c(rep(-0.01,nb), 0.02, if(has_expo) -0.02 else NULL) }
  f1 <- optim(p0, nll, method="BFGS", hessian=TRUE, control=list(maxit=1000, reltol=1e-10))
  f2 <- optim(p1, nll, method="BFGS", hessian=TRUE, control=list(maxit=1000, reltol=1e-10))
  ev <- eigen(f1$hessian, only.values=TRUE)$values
  V <- tryCatch(solve(f1$hessian), error=function(e) matrix(NA_real_,length(f1$par),length(f1$par)))
  if (any(!is.finite(V))) {
    Hc <- f1$hessian
    dg <- diag(Hc)
    diag(Hc) <- pmin(dg, 1e6)   # cap boundary-driven huge diagonal
    V <- tryCatch(solve(Hc), error=function(e) {
      v <- diag(1/pmax(dg, 1e-6), length(f1$par)); diag(v)
    })
    cat("  [Hessian diagonal capped at 1e6 for SE]\n")
  }
  se <- sqrt(pmax(0, diag(V)))
  # delta-method SE for delta60/70/80
  par <- f1$par; h <- 1e-4
  g <- sapply(seq_along(par), function(j) {
    pp <- pm <- par; pp[j] <- pp[j]+h; pm[j] <- pm[j]-h
    (outcome(pp,trans,bad,has_expo) - outcome(pm,trans,bad,has_expo))/(2*h)
  })
  ov <- outcome(par,trans,bad,has_expo)
  ose <- sqrt(pmax(0, diag(g %*% V %*% t(g))))
  cat("\n=====", label, "=====\n")
  cat("n_intervals=", nrow(P$tr), " n_death=", sum(P$death),
      " conv=", f1$convergence, "/", f2$convergence,
      " LLdiff=", abs(f1$value-f2$value), " posdef=", all(ev>0),
      " minEig=", min(ev), " seFinite=", all(is.finite(se)), "\n")
  if (has_expo) cat("alpha=", round(par[nb+1],4), " beta=", round(par[nb+2],4),
                    " betaSE=", round(se[nb+2],4), " delta60=", round(ov["delta60"],3), "\n")
  else cat("alpha=", round(par[nb+1],4), " (no exposure) delta60=NA\n")
  list(label=label, db=db, par=par, se=se, V=V, nll=nll, P=P, fit=f1,
       trans=trans, bad=bad, has_expo=has_expo, outcome=ov, ose=ose,
       conv=c(f1$convergence,f2$convergence), lldiff=abs(f1$value-f2$value),
       posdef=all(ev>0), minEig=min(ev), n_int=nrow(P$tr), n_death=sum(P$death))
}

summarize_fit <- function(r) {
  nb <- length(r$trans)
  data.frame(cohort=r$label, n_intervals=r$n_int, n_death=r$n_death,
    conv1=r$conv[1], conv2=r$conv[2], loglik=-r$fit$value, lldiff=r$lldiff,
    posdef=r$posdef, minEig=r$minEig,
    alpha=if(!is.null(r$par[nb+1])) r$par[nb+1] else NA,
    alpha_se=if(!is.null(r$se[nb+1])) r$se[nb+1] else NA,
    beta=if(r$has_expo) r$par[nb+2] else NA,
    beta_se=if(r$has_expo) r$se[nb+2] else NA,
    np60_inactive=r$outcome["np60_inactive"], np60_active=r$outcome["np60_active"],
    delta60=r$outcome["delta60"], delta60_se=r$ose[3])
}

meta_dl <- function(y, se, label) {
  ok <- is.finite(y)&is.finite(se)&se>0
  y <- y[ok]; se <- se[ok]; k <- length(y)
  if (k<2) return(data.frame(outcome=label,k=k,est=NA,se=NA,ci_lo=NA,ci_hi=NA,
                             pi_lo=NA,pi_hi=NA,tau2=NA,I2=NA,lower=NA,upper=NA))
  w <- 1/se^2; mu_f <- sum(w*y)/sum(w)
  Q <- sum(w*(y-mu_f)^2); C <- sum(w)-sum(w^2)/sum(w)
  tau2 <- max(0,(Q-(k-1))/C); I2 <- max(0,(Q-(k-1))/Q)*100
  ws <- 1/(se^2+tau2); mu <- sum(ws*y)/sum(ws); sem <- sqrt(1/sum(ws))
  data.frame(outcome=label,k=k,est=mu,se=sem,ci_lo=mu-1.96*sem,ci_hi=mu+1.96*sem,
             pi_lo=mu-1.96*sqrt(tau2+sem^2),pi_hi=mu+1.96*sqrt(tau2+sem^2),
             tau2=tau2,I2=I2,lower=mu-1.96*sqrt(tau2+sem^2),upper=mu+1.96*sqrt(tau2+sem^2))
}

## ---------- main fits ----------
if (Sys.getenv("WEEK3_SOURCE_ONLY") != "1") {
fits <- list()
# HRS continuous MET -> binary
{
  tr <- read.csv(file.path(w1,"hrs_transitions.csv"))
  tr$active_bin2 <- as.numeric(tr$prev_met>=7.5)
  write.csv(tr, file.path(outdir,"hrs_transitions_activebin.csv"), row.names=FALSE, fileEncoding="UTF-8")
  fits$hrs <- fit_one("hrs", file.path(outdir,"hrs_transitions_activebin.csv"), expo="active_bin2", label="HRS")
}
fits$share <- fit_one("share", file.path(w2,"share_transitions_with_activity.csv"),
  expo="raw_active_prev", label="SHARE")
# ELSA prev_met is already 0/1; restrict <=2012 (death ascertainment window)
{
  tr <- read.csv(file.path(w1,"elsa_transitions.csv")); tr <- tr[tr$year<=2012,]
  write.csv(tr, file.path(outdir,"elsa_transitions_le2012.csv"), row.names=FALSE, fileEncoding="UTF-8")
  fits$elsa <- fit_one("elsa", file.path(outdir,"elsa_transitions_le2012.csv"), expo="prev_met", label="ELSA<=2012")
}
fits$klosa <- fit_one("klosa", file.path(w2,"klosa_transitions_with_activity.csv"),
  expo="raw_active_prev", label="KLoSA")
# MHAS: no exposure; fill missing age from prev_age + 2
{
  tr <- read.csv(file.path(w1,"mhas_transitions.csv"))
  tr$age[is.na(tr$age)] <- tr$prev_age[is.na(tr$age)] + 2
  tr$age[is.na(tr$age)] <- 65
  write.csv(tr, file.path(outdir,"mhas_transitions_agefilled.csv"), row.names=FALSE, fileEncoding="UTF-8")
  fits$mhas <- fit_one("mhas", file.path(outdir,"mhas_transitions_agefilled.csv"),
    expo=NULL, has_expo=FALSE, label="MHAS(no-expo)")
}

summ <- do.call(rbind, lapply(fits, summarize_fit))
write.csv(summ, file.path(outdir,"main_convergence.csv"), row.names=FALSE, fileEncoding="UTF-8")

# Q tables
qtabs <- lapply(fits, function(r) data.frame(cohort=r$label,
  transition=sapply(r$trans,function(z) paste(z,collapse="->")),
  rate=exp(r$par[1:length(r$trans)]), se=r$se[1:length(r$trans)]))
write.csv(do.call(rbind,qtabs), file.path(outdir,"main_Q_estimates.csv"), row.names=FALSE, fileEncoding="UTF-8")

# LOS tables (all states, by activity/age)
los_rows <- list()
for (nm in names(fits)) {
  r <- fits[[nm]]
  for (av in if(r$has_expo) 0:1 else 0) for (b in 2:4) {
    L <- calc_los(r$par, av, b, r$trans, r$bad, r$has_expo)
    los_rows[[length(los_rows)+1]] <- data.frame(cohort=r$label, active=av,
      start_age=bands[b], no_pain=L[1,1], mild=L[1,2], mod_severe=L[1,3],
      no_modsevere=L[1,1]+L[1,2], total=L[1,1]+L[1,2]+L[1,3])
  }
}
write.csv(do.call(rbind,los_rows), file.path(outdir,"main_LOS.csv"), row.names=FALSE, fileEncoding="UTF-8")

## ---------- meta-analysis ----------
with_exp <- c("hrs","share","elsa","klosa")
meta_beta <- meta_dl(sapply(fits[with_exp],function(r) r$par[length(r$trans)+2]),
                     sapply(fits[with_exp],function(r) r$se[length(r$trans)+2]),
                     "beta_activity_deterioration")
meta_d60 <- meta_dl(sapply(fits[with_exp],function(r) r$outcome["delta60"]),
                    sapply(fits[with_exp],function(r) r$ose[3]), "delta_npms60_years")
meta_alpha <- meta_dl(sapply(fits,function(r) r$par[length(r$trans)+1]),
                      sapply(fits,function(r) r$se[length(r$trans)+1]), "alpha_age_per10y")
write.csv(rbind(meta_beta,meta_d60,meta_alpha), file.path(outdir,"meta_random_effects.csv"),
          row.names=FALSE, fileEncoding="UTF-8")
cat("\nMETA beta:", round(meta_beta$est,3), "CI", round(meta_beta$ci_lo,3), round(meta_beta$ci_hi,3),
    "I2", round(meta_beta$I2,1), "\n")
cat("META delta60:", round(meta_d60$est,3), "CI", round(meta_d60$ci_lo,3), round(meta_d60$ci_hi,3),
    "I2", round(meta_d60$I2,1), "\n")
saveRDS(fits, file.path(outdir,"week3_fits.rds"))
cat("DONE week3 main\n")
}
