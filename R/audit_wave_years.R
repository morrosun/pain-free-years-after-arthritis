Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

base <- AGING_DB_R
wave_year <- list(
  share = c(`1`=2004, `2`=2006, `4`=2010, `5`=2012, `6`=2014, `7`=2016, `8`=2019),
  elsa  = c(`1`=2002, `2`=2004, `3`=2006, `4`=2008, `5`=2010, `6`=2012, `7`=2014, `8`=2016, `9`=2018),
  hrs   = c(`5`=1999, `6`=2002, `7`=2004, `8`=2006, `9`=2008, `10`=2010, `11`=2012, `12`=2014, `13`=2016, `14`=2018, `15`=2020),
  klosa = c(`3`=2010, `4`=2012, `5`=2014, `6`=2016, `7`=2018, `8`=2020),
  mhas  = c(`1`=2001, `2`=2003, `3`=2012, `4`=2015, `5`=2018)
)
for (db in names(wave_year)) {
  e <- new.env(); load(file.path(base, paste0(db, ".RData")), envir = e)
  d <- get(db, envir = e)
  cat("\n=====", db, "=====\n")
  agev <- if ("agey" %in% names(d)) "agey" else if ("ragey_e" %in% names(d)) "ragey_e" else NA
  if (is.na(agev) || !"rabyear" %in% names(d)) { cat("no age/birth year\n"); next }
  ok <- !is.na(d[[agev]]) & !is.na(d$rabyear)
  yy <- d$rabyear[ok] + d[[agev]][ok]
  wv <- d$wave[ok]
  med <- tapply(yy, wv, median)
  hard <- wave_year[[db]][as.character(as.integer(names(med)))]
  cmp <- data.frame(wave = as.integer(names(med)), implied = as.numeric(med),
                    hardcoded = as.numeric(hard), diff = as.numeric(med) - as.numeric(hard))
  cmp$n <- as.integer(tapply(yy, wv, length))
  print(cmp, row.names = FALSE)
  cat("max |diff| =", max(abs(cmp$diff), na.rm = TRUE), "\n")
}
