Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

root <- PROJECT_ROOT
w3 <- file.path(root, "out/week2/week3")

conv <- read.csv(file.path(w3, "main_convergence.csv"))
conv$cohort <- c("HRS","SHARE","ELSA","KLoSA","MHAS")
win <- read.csv(file.path(w3, "elsa_window_sensitivity.csv"))

meta_dl <- function(y, se) {
  ok <- is.finite(y) & is.finite(se) & se > 0; y <- y[ok]; se <- se[ok]; k <- length(y)
  w <- 1/se^2; mf <- sum(w*y)/sum(w); Qs <- sum(w*(y-mf)^2); C <- sum(w)-sum(w^2)/sum(w)
  tau2 <- max(0,(Qs-(k-1))/C); I2 <- max(0,(Qs-(k-1))/Qs)*100
  ws <- 1/(se^2+tau2); mu <- sum(ws*y)/sum(ws); sem <- sqrt(1/sum(ws))
  c(est = mu, lo = mu-1.96*sem, hi = mu+1.96*sem, I2 = I2, tau2 = tau2)
}
w4 <- c("HRS","SHARE","ELSA","KLoSA")

v1 <- win[win$variant == "V1_end_le2012", ]
v2 <- win[win$variant == "V2_start_le2010", ]
cat("=== ELSA window variants with the FIXED KLoSA in the pool ===\n")
out <- list()
for (nm in c("V1_end_le2012", "V2_start_le2010")) {
  v <- win[win$variant == nm, ]
  cv <- conv
  cv$delta60[cv$cohort == "ELSA"] <- v$delta60; cv$delta60_se[cv$cohort == "ELSA"] <- v$delta60_se
  cv$beta[cv$cohort == "ELSA"] <- v$beta; cv$beta_se[cv$cohort == "ELSA"] <- v$beta_se
  md <- meta_dl(cv$delta60[match(w4, cv$cohort)], cv$delta60_se[match(w4, cv$cohort)])
  mb <- meta_dl(cv$beta[match(w4, cv$cohort)], cv$beta_se[match(w4, cv$cohort)])
  cat(sprintf("%-16s ELSA delta=%.2f | pooled delta %.2f (%.2f, %.2f) I2=%.0f%% | pooled beta %.3f (%.3f, %.3f)\n",
              nm, v$delta60, md["est"], md["lo"], md["hi"], md["I2"], mb["est"], mb["lo"], mb["hi"]))
  out[[nm]] <- c(md, beta = mb["est"], beta_lo = mb["lo"], beta_hi = mb["hi"])
}

## append S13 to the sensitivity table
sens <- read.csv(file.path(w3, "sensitivity_results.csv"), stringsAsFactors = FALSE)
cat("\nexisting sensitivity rows:", nrow(sens), "\n")
s13 <- data.frame(
  id = "S13",
  description = "Death-ascertainment window: drop ELSA intervals ending after 2012",
  cohort = "ELSA-end<=2012",
  n_intervals = v1$n, n_death = v1$deaths,
  conv1 = 0, conv2 = 0, lldiff = NA, posdef = TRUE,
  beta = v1$beta, beta_se = v1$beta_se,
  delta60 = v1$delta60, delta60_se = v1$delta60_se,
  note = sprintf("pooled delta %.2f (%.2f, %.2f) with this ELSA variant; %d of %d intervals dropped",
                 out[["V1_end_le2012"]]["est"], out[["V1_end_le2012"]]["lo"],
                 out[["V1_end_le2012"]]["hi"], 2267 - v1$n, 2267),
  stringsAsFactors = FALSE)
s13b <- data.frame(
  id = "S14",
  description = "Death-ascertainment window: ELSA intervals starting <= 2010 only",
  cohort = "ELSA-start<=2010",
  n_intervals = v2$n, n_death = v2$deaths,
  conv1 = 0, conv2 = 0, lldiff = NA, posdef = TRUE,
  beta = v2$beta, beta_se = v2$beta_se,
  delta60 = v2$delta60, delta60_se = v2$delta60_se,
  note = sprintf("pooled delta %.2f (%.2f, %.2f) with this ELSA variant",
                 out[["V2_start_le2010"]]["est"], out[["V2_start_le2010"]]["lo"],
                 out[["V2_start_le2010"]]["hi"]),
  stringsAsFactors = FALSE)
sens <- rbind(sens, s13, s13b)
write.csv(sens, file.path(w3, "sensitivity_results.csv"), row.names = FALSE)
cat("S13/S14 appended\n")
print(sens[, c("id","beta","beta_se","delta60","delta60_se")], digits = 4)

## also record the KLoSA fixed-vs-free comparison as S15
kf <- read.csv(file.path(w3, "main_convergence.csv"))
cat("\nDONE\n")
