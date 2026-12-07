Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

suppressPackageStartupMessages(library(msm))
outdir <- file.path(OUTPUT_ROOT, "week2", "week3")
bands <- c(50,60,70,80,90); band_mid <- c(47.5,57.5,67.5,77.5,87.5)
band_of <- function(a) pmin(5, pmax(1, findInterval(a, bands, rightmost.closed=TRUE)))
## row-major order of qmatrix nonzeros, identical to base R trans_all
bad_idx <- c(1,2,3,5,6,9)

NSUB <- as.integer(Sys.getenv("MSM_NSUB", "0"))   # 0 = all

fits <- readRDS(file.path(outdir, "week3_fits.rds"))

build <- function(dat, label) {
  dat <- dat[!is.na(dat$state_from) & !is.na(dat$state_to) &
             !is.na(dat$gap_years) & dat$gap_years > 0, ]
  dat <- dat[order(dat$id, dat$year), ]
  subs <- split(dat, dat$id)
  if (NSUB > 0) subs <- subs[seq_len(min(NSUB, length(subs)))]
  st <- tm <- subj <- numeric(); covs <- list(); k <- 0
  for (s in names(subs)) {
    d <- subs[[s]]; if (nrow(d) == 0) next
    if (any(is.na(d$age[1]))) next
    k <- k + 1
    states <- c(d$state_from[1], d$state_to)
    times  <- c(0, cumsum(d$gap_years))
    ok <- !duplicated(times); states <- states[ok]; times <- times[ok]
    age0 <- d$age[1]; acts <- as.numeric(d$active_bin2)
    gr <- sort(unique(c(times, 0)))
    bnd <- bands[-1] - age0; bnd <- bnd[bnd > 1e-9 & bnd < max(times)]
    gr <- sort(unique(c(gr, bnd)))
    agedec <- vapply(gr, function(tt) (band_mid[band_of(age0 + tt)] - 65)/10, 1)
    actv <- vapply(gr, function(tt) {
      j <- findInterval(tt, times, rightmost.closed = FALSE)
      if (j < 1) j <- 1; if (j > length(acts)) j <- length(acts)
      acts[j]
    }, 1)
    st <- c(st, states); tm <- c(tm, times); subj <- c(subj, rep(k, length(states)))
    covs[[k]] <- data.frame(time = gr, agedec = agedec, act = actv)
  }
  list(state = st, time = tm, subject = subj, covs = covs, label = label)
}

run_msm <- function(b, r) {
  nb <- length(r$trans); par0 <- r$par
  q0 <- matrix(0, 4, 4)
  for (i in seq_len(nb)) {
    tr <- r$trans[[i]]
    q0[tr[1], tr[2]] <- exp(par0[i])
  }
  con_act <- c(1,1,1, 2, 1,1, 3,4, 1)          # 6 worsening share param 1; 3 improving separate
  cat("\n=== msm refit:", b$label, "| subjects:", length(b$covs),
      "| obs:", length(b$state), "===\n")
  t0 <- Sys.time()
  fit <- msm(state ~ time, subject = subject, data = data.frame(state=b$state, time=b$time, subject=b$subject),
             qmatrix = q0, covariates = b$covs,
             covinits = list(agedec = rep(par0[nb+1], 9), act = rep(par0[nb+2], 9)),
             constraint = list(agedec = rep(1, 9), act = con_act),
             fixedpars = c(9+4, 9+7, 9+8),
             center = FALSE, deathexact = 4, use.expm = TRUE,
             control = list(maxit = 3000, reltol = 1e-10, trace = 0))
  cat("elapsed:", round(as.numeric(difftime(Sys.time(), t0, units="mins")), 2), "min\n")
  cat("convergence:", fit$opt$convergence, " loglik:", -fit$opt$value, "\n")
  ## pull shared effects
  co <- coef(fit)
  cat("coef names:", paste(names(co), collapse=", "), "\n")
  list(fit = fit, co = co, loglik = -fit$opt$value,
       alpha = co[[grep("^agedec", names(co))[1]]],
       beta  = co[[grep("^act", names(co))[1]]])
}

## HRS
tr <- read.csv(file.path(outdir, "hrs_transitions_activebin.csv"), stringsAsFactors = FALSE)
b <- build(tr, "HRS")
res <- run_msm(b, fits$hrs)

cat("\n--- HRS comparison ---\n")
cat(sprintf("base R : alpha=%.6f beta=%.6f loglik=%.4f\n",
            fits$hrs$par[10], fits$hrs$par[11], -fits$hrs$fit$value))
cat(sprintf("msm    : alpha=%.6f beta=%.6f loglik=%.4f\n",
            res$alpha, res$beta, res$loglik))
cat(sprintf("diff   : alpha=%.2e beta=%.2e\n", res$alpha - fits$hrs$par[10], res$beta - fits$hrs$par[11]))
saveRDS(res, file.path(outdir, "msm_crosscheck_hrs.rds"))
cat("DONE\n")
