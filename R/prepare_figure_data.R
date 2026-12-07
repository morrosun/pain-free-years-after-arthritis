Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

root <- PROJECT_ROOT
w3 <- file.path(root, "out/week2/week3")
figdir <- file.path(root, "out/week4/figdata")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

bands <- c(50,60,70,80,90); band_mid <- c(47.5,57.5,67.5,77.5,87.5)
band_of <- function(a) pmin(5, pmax(1, findInterval(a, bands, rightmost.closed = TRUE)))
trans_all <- list(c(1,2),c(1,3),c(1,4),c(2,1),c(2,3),c(2,4),c(3,1),c(3,2),c(3,4))
bad_all <- c(1,2,3,5,6,9)
trlab <- c("1->2","1->3","1->4","2->1","2->3","2->4","3->1","3->2","3->4")

mexp <- function(A, terms = 40) {
  nrm <- max(abs(A)); s <- as.integer(max(0, ceiling(log2(max(nrm,1e-10))) + 1))
  B <- A/2^s; E <- diag(nrow(A)); Tm <- diag(nrow(A))
  for (k in 1:terms) { Tm <- Tm %*% B/k; E <- E + Tm }
  if (s>0) for (i in seq_len(s)) E <- E %*% E
  E
}
makeQ <- function(par, age, act) {
  base <- par[1:9]; alpha <- par[10]; beta <- par[11]
  Q <- matrix(0,4,4)
  for (k in 1:9) {
    ae <- if (k %in% bad_all) beta*act else 0
    Q[trans_all[[k]][1], trans_all[[k]][2]] <- exp(base[k] + alpha*(band_mid[band_of(age)]-65)/10 + ae)
  }
  for (i in 1:4) Q[i,i] <- -sum(Q[i,])
  Q
}

fits <- readRDS(file.path(w3, "week3_fits.rds"))
## KLoSA: use the fit with the two unidentified death transitions pinned (see audit_klosa_*.R)
kfix <- readRDS(file.path(w3, "klosa_proportional_fit.rds"))
kpar <- kfix$par; kk <- kfix$k
## KLoSA: 2->4 and 3->4 are proportional to 1->4, so the 9-parameter fit needs its own builder
Qprop <- function(age, act) {
  b <- band_of(age)
  ae <- kpar[8]*(band_mid[b]-65)/10
  Q <- matrix(0,4,4)
  pos <- c(1,2,3,4,5,7,8)
  for (j in seq_along(pos)) {
    ki <- pos[j]; tt <- trans_all[[ki]]
    eff <- if (ki %in% bad_all) kpar[9]*act else 0
    Q[tt[1], tt[2]] <- exp(kpar[j] + ae + eff)
  }
  Q[2,4] <- Q[1,4]*kk[1]; Q[3,4] <- Q[1,4]*kk[2]
  for (i in 1:4) Q[i,i] <- -sum(Q[i,])
  Q
}

## ---------- 1. cohort flow ----------
qc <- readLines(file.path(root, "out/week1/QC_summary.txt"))
parse_qc <- function(tag) {
  ln <- grep(paste0("^", tag, " \\|"), qc, value = TRUE)
  if (!length(ln)) return(NULL)
  kv <- strsplit(ln, "\\|")[[1]][-1]
  kv <- trimws(kv)
  out <- list()
  for (x in kv) { s <- strsplit(x, "=")[[1]]; out[[trimws(s[1])]] <- as.numeric(trimws(s[2])) }
  out$tag <- tag
  out
}
flow <- do.call(rbind, lapply(c("share","elsa","hrs","klosa","mhas"), function(t) {
  o <- parse_qc(t)
  data.frame(cohort = t, persons = o$persons, incident = o$incident_cases,
             transitions = o$transitions, deaths = o$death_transitions,
             kept_rows = o$kept_rows, stringsAsFactors = FALSE)
}))
flow$cohort <- c("SHARE","ELSA","HRS","KLoSA","MHAS")[match(flow$cohort, c("share","elsa","hrs","klosa","mhas"))]
flow$waves <- c("5,6,8","1-9","5-15","3-8","1-5")
write.csv(flow, file.path(figdir, "flow.csv"), row.names = FALSE)

## ---------- 2. transition-level activity effect ----------
conv <- read.csv(file.path(w3, "main_convergence.csv"))
conv$cohort <- c("HRS","SHARE","ELSA","KLoSA","MHAS")
meta <- read.csv(file.path(w3, "meta_random_effects.csv"))
mb <- meta[meta$outcome == "beta_activity_deterioration", ]

hr_rows <- list()
for (nm in c("HRS","SHARE","ELSA","KLoSA")) {
  r <- conv[conv$cohort == nm, ]
  for (i in 1:9) {
    hr_rows[[length(hr_rows)+1]] <- data.frame(
      cohort = nm, transition = trlab[i],
      from = trans_all[[i]][1], to = trans_all[[i]][2],
      worsening = i %in% bad_all,
      HR = if (i %in% bad_all) exp(r$beta) else 1,
      lo = if (i %in% bad_all) exp(r$beta - 1.96*r$beta_se) else 1,
      hi = if (i %in% bad_all) exp(r$beta + 1.96*r$beta_se) else 1,
      stringsAsFactors = FALSE
    )
  }
  hr_rows[[length(hr_rows)+1]] <- data.frame(
    cohort = "Pooled", transition = trlab, from = sapply(trans_all, `[`, 1),
    to = sapply(trans_all, `[`, 2), worsening = 1:9 %in% bad_all,
    HR = ifelse(1:9 %in% bad_all, exp(mb$est), 1),
    lo = ifelse(1:9 %in% bad_all, exp(mb$ci_lo), 1),
    hi = ifelse(1:9 %in% bad_all, exp(mb$ci_hi), 1),
    stringsAsFactors = FALSE
  )
}
hr <- do.call(rbind, hr_rows)
write.csv(hr, file.path(figdir, "transition_hr.csv"), row.names = FALSE)

## ---------- 3. state occupancy curves ----------
occ_rows <- list()
for (nm in c("HRS","SHARE","ELSA","KLoSA")) {
  par <- fits[[tolower(nm)]]$par
  if (is.null(par)) next
  for (act in 0:1) {
    p <- c(1,0,0,0); age <- 60; step <- 0.1
    while (age < 90) {
      occ_rows[[length(occ_rows)+1]] <- data.frame(
        cohort = nm, active = act, age = age,
        no_pain = p[1], mild = p[2], mod_severe = p[3], death = p[4],
        no_modsevere = p[1]+p[2], stringsAsFactors = FALSE)
      Q <- if (nm == "KLoSA") Qprop(age + step/2, act) else makeQ(par, age + step/2, act)
      p <- as.numeric(p %*% mexp(Q*step))
      age <- age + step
    }
  }
}
occ <- do.call(rbind, occ_rows)
write.csv(occ, file.path(figdir, "occupancy.csv"), row.names = FALSE)

## ---------- 4. LOS long format ----------
los <- read.csv(file.path(w3, "main_LOS.csv"))
los$cohort <- ifelse(los$cohort == "ELSA<=2012", "ELSA",
              ifelse(los$cohort == "MHAS(no-expo)", "MHAS", los$cohort))
los_long <- rbind(
  data.frame(cohort=los$cohort, active=los$active, start_age=los$start_age,
             state="No pain", years=los$no_pain),
  data.frame(cohort=los$cohort, active=los$active, start_age=los$start_age,
             state="Mild", years=los$mild),
  data.frame(cohort=los$cohort, active=los$active, start_age=los$start_age,
             state="Moderate-severe", years=los$mod_severe)
)
los_long$state <- factor(los_long$state, levels=c("No pain","Mild","Moderate-severe"))
write.csv(los_long, file.path(figdir, "los_long.csv"), row.names = FALSE)

## ---------- 5. age gradient (straight from main_LOS) ----------
lo0 <- los[los$active == 0, c("cohort","start_age","no_modsevere")]
lo1 <- los[los$active == 1, c("cohort","start_age","no_modsevere")]
agr <- merge(lo0, lo1, by = c("cohort","start_age"), suffixes = c("_inact","_act"))
agr$delta <- agr$no_modsevere_act - agr$no_modsevere_inact
agr <- agr[agr$start_age %in% c(60,70,80) & agr$cohort %in% c("HRS","SHARE","ELSA","KLoSA"),
           c("cohort","start_age","delta")]
agr$cohort <- factor(agr$cohort, levels = c("HRS","SHARE","ELSA","KLoSA"))
write.csv(agr, file.path(figdir, "age_gradient.csv"), row.names = FALSE)

## ---------- 6. leave-one-cohort-out ----------
meta_dl <- function(y, se) {
  ok <- is.finite(y) & is.finite(se) & se > 0
  y <- y[ok]; se <- se[ok]; k <- length(y)
  w <- 1/se^2; mu_f <- sum(w*y)/sum(w)
  Qs <- sum(w*(y-mu_f)^2); C <- sum(w)-sum(w^2)/sum(w)
  tau2 <- max(0,(Qs-(k-1))/C); I2 <- max(0,(Qs-(k-1))/Qs)*100
  ws <- 1/(se^2+tau2); mu <- sum(ws*y)/sum(ws); sem <- sqrt(1/sum(ws))
  list(est=mu, se=sem, lo=mu-1.96*sem, hi=mu+1.96*sem, tau2=tau2, I2=I2, k=k)
}
withx <- c("HRS","SHARE","ELSA","KLoSA")
loo_rows <- list()
full <- meta_dl(conv$beta[match(withx, conv$cohort)], conv$beta_se[match(withx, conv$cohort)])
loo_rows[[1]] <- data.frame(excluded = "None (all four)", est=full$est, lo=full$lo, hi=full$hi, I2=full$I2)
for (ex in withx) {
  keep <- setdiff(withx, ex)
  m <- meta_dl(conv$beta[match(keep, conv$cohort)], conv$beta_se[match(keep, conv$cohort)])
  loo_rows[[length(loo_rows)+1]] <- data.frame(excluded = paste("Excluding", ex),
                                               est=m$est, lo=m$lo, hi=m$hi, I2=m$I2)
}
## same for delta60
fulld <- meta_dl(conv$delta60[match(withx, conv$cohort)], conv$delta60_se[match(withx, conv$cohort)])
loo_d <- data.frame(excluded = "None (all four)", est=fulld$est, lo=fulld$lo, hi=fulld$hi, I2=fulld$I2)
for (ex in withx) {
  keep <- setdiff(withx, ex)
  m <- meta_dl(conv$delta60[match(keep, conv$cohort)], conv$delta60_se[match(keep, conv$cohort)])
  loo_d <- rbind(loo_d, data.frame(excluded = paste("Excluding", ex), est=m$est, lo=m$lo, hi=m$hi, I2=m$I2))
}
write.csv(loo_rows, file.path(figdir, "loo_beta.csv"), row.names = FALSE)
write.csv(loo_d, file.path(figdir, "loo_delta.csv"), row.names = FALSE)

cat("flow rows:", nrow(flow), "\n")
cat("occ rows:", nrow(occ), "\n")
cat("hr rows:", nrow(hr), "\n")
cat("age gradient:\n"); print(agr)
cat("\nLOO delta:\n"); print(loo_d)
cat("DONE\n")
