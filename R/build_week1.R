Sys.setlocale("LC_ALL", "en_US.UTF-8")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

base <- AGING_DB_R
outdir <- file.path(OUTPUT_ROOT, "week1")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# wave -> calendar year, derived from agey+rabyear medians (see inspect_year_out.txt);
# MHAS w1/w2 from official wave calendar (agey mostly missing there).
wave_year <- list(
  share = c(`1`=2004, `2`=2006, `4`=2010, `5`=2012, `6`=2014, `7`=2016, `8`=2019),
  elsa  = c(`1`=2002, `2`=2004, `3`=2006, `4`=2008, `5`=2010, `6`=2012, `7`=2014, `8`=2016, `9`=2018),
  hrs   = c(`5`=1999, `6`=2002, `7`=2004, `8`=2006, `9`=2008, `10`=2010, `11`=2012, `12`=2014, `13`=2016, `14`=2018, `15`=2020),
  klosa = c(`3`=2010, `4`=2012, `5`=2014, `6`=2016, `7`=2018, `8`=2020),
  mhas  = c(`1`=2001, `2`=2003, `3`=2012, `4`=2015, `5`=2018)
)
pain_var <- c(share="painlv", elsa="painlv", hrs="painlv", klosa="painhlv", mhas="painlv")
id_var   <- c(share="mergeid", elsa="idauniqc", hrs="hhidpn", klosa="pid", mhas="rahhidnp")

num <- function(d, v) {
  if (!v %in% names(d)) return(rep(NA_real_, nrow(d)))
  x <- d[[v]]
  if (inherits(x, "labelled")) as.numeric(x) else as.numeric(x)
}
first_lower <- function(x) { if (length(x)==0) return(""); paste0(tolower(substr(x,1,1)), substring(x,2)) }

all_trans <- list()
qc_lines <- character()

for (db in names(wave_year)) {
  e <- new.env(); load(file.path(base, paste0(db, ".RData")), envir = e)
  d <- get(db, envir = e)
  n0 <- nrow(d)
  # R layer iwstat audit
  iw <- if ("iwstat" %in% names(d)) num(d,"iwstat") else rep(NA_real_, n0)

  wy <- wave_year[[db]]
  keep <- d$wave %in% as.numeric(names(wy))
  d <- d[keep, ]
  if (db == "share") d <- d[d$wave != 7, ]   # protocol: exclude selective w7

  df <- data.frame(
    cohort      = db,
    id          = as.character(d[[id_var[[db]]]]),
    wave        = as.numeric(d$wave),
    year        = unname(wy[as.character(d$wave)]),
    age         = if ("agey" %in% names(d)) num(d,"agey") else num(d,"ragey_e"),
    sex         = num(d,"ragender"),
    educ        = num(d,"raeducl"),
    arth        = num(d,"arthre"),
    pain_raw    = num(d, pain_var[[db]]),
    death_year  = num(d,"radyear"),
    bmi         = if ("bmi" %in% names(d)) num(d,"bmi") else num(d,"mbmi"),
    smoke       = num(d,"smokev"),
    cesd        = num(d,"cesd"),
    adl         = if (db=="share") num(d,"dadliv") else if (db=="elsa") num(d,"adltot6") else if (db=="hrs") num(d,"adl6a") else if (db=="klosa") num(d,"dadliv") else num(d,"adltot6"),
    iadl        = if (db=="elsa") num(d,"iadltot2_e") else if (db=="hrs") num(d,"iadl5a") else if (db=="mhas") num(d,"iadlfour") else if (db=="charls") num(d,"iadl") else rep(NA_real_, nrow(d)),
    met         = if (db=="hrs") num(d,"met") else if (db=="share"||db=="elsa") num(d,"walkcomp") else rep(NA_real_, nrow(d)),
    grip        = num(d,"gripsum"),
    rxarthr     = num(d,"rxarthr"),
    stringsAsFactors = FALSE
  )
  df <- df[order(df$id, df$year), ]
  # painlv 0=none,1=mild,2=moderate,3=severe (value-label verified 2026-12-06)
  df$state <- ifelse(df$pain_raw == 0, 1L, ifelse(df$pain_raw == 1, 2L, ifelse(df$pain_raw >= 2, 3L, NA_integer_)))
  df <- df[!is.na(df$state) & !is.na(df$arth), ]

  # de-duplicate same id-year (keep first) to avoid artificial zero-gap transitions
  df <- df[!duplicated(df[, c("id","year")]), ]

  # lag within person
  lagv <- function(x) unlist(tapply(x, df$id, function(z) c(NA, head(z,-1))), use.names=FALSE)
  lagvars <- c("arth","state","year","met","grip","age","sex","educ","bmi","smoke","cesd","adl","iadl")
  for (v in lagvars) df[[paste0(v, "_prev")]] <- lagv(df[[v]])

  # incident arthritis: preceding wave negative, current first positive
  cand <- which(!is.na(df$arth_prev) & df$arth_prev == 0 & df$arth == 1)
  cand <- cand[order(df$id[cand], df$year[cand])]
  seen <- new.env(); first_idx <- integer(0)
  for (i in cand) { k <- df$id[i]; if (!exists(k, envir=seen, inherits=FALSE)) { assign(k, TRUE, envir=seen); first_idx <- c(first_idx, i) } }
  df$incident <- FALSE; df$incident[first_idx] <- TRUE
  inc_ids <- unique(df$id[first_idx])

  # baseline exposure = activity at wave BEFORE incidence
  expo <- data.frame(
    id = df$id[first_idx],
    prev_year = df$year_prev[first_idx],
    prev_met = df$met_prev[first_idx],
    prev_grip = df$grip_prev[first_idx],
    prev_age = df$age_prev[first_idx],
    prev_sex = df$sex_prev[first_idx],
    prev_educ = df$educ_prev[first_idx],
    prev_bmi = df$bmi_prev[first_idx],
    prev_smoke = df$smoke_prev[first_idx],
    prev_cesd = df$cesd_prev[first_idx],
    prev_adl = df$adl_prev[first_idx],
    prev_iadl = df$iadl_prev[first_idx],
    stringsAsFactors = FALSE
  )

  # transitions among incident cases, from incident wave onward only
  inc_year <- setNames(df$year[first_idx], df$id[first_idx])
  tp <- df[df$id %in% inc_ids & df$year >= inc_year[df$id], ]
  tp <- tp[order(tp$id, tp$year), ]
  tp$state_to  <- unlist(tapply(tp$state, tp$id, function(z) c(z[-1], NA_integer_)), use.names=FALSE)
  tp$year_to   <- unlist(tapply(tp$year,  tp$id, function(z) c(z[-1], NA_real_)),   use.names=FALSE)
  tp$gap_years <- tp$year_to - tp$year

  # death: radyear between current and next wave, or after last wave
  dy <- tp$death_year
  dy_next <- unlist(tapply(dy, tp$id, function(z) c(z[-1], rep(NA_real_,1))), use.names=FALSE)
  is_last <- is.na(tp$year_to)
  death_between <- !is.na(dy) & !is.na(tp$year_to) & dy > tp$year & dy <= tp$year_to
  death_after   <- !is.na(dy) & is_last & dy >= tp$year
  tp$state_to[death_between | death_after] <- 4L
  tp$year_to[death_between | death_after]  <- dy[death_between | death_after]
  tp$gap_years[death_between | death_after] <- dy[death_between | death_after] - tp$year[death_between | death_after]

  tr <- tp[!is.na(tp$state_to) & tp$gap_years > 0, ]  # keep same-state transitions for Markov holding times
  tr <- tr[, c("cohort","id","year","age","sex","educ","state","state_to","gap_years","arth",
               "bmi","smoke","cesd","adl","iadl","met","grip","rxarthr","death_year")]
  names(tr)[names(tr)=="state"] <- "state_from"
  tr <- merge(tr, expo, by="id", all.x=TRUE, sort=FALSE)
  tr <- tr[order(tr$cohort, tr$id, tr$year), ]

  # incident case table
  inc <- df[first_idx, c("cohort","id","year","age","sex","educ","arth","pain_raw","state","bmi","smoke","cesd","adl","met","death_year")]
  inc$prev_met <- expo$prev_met[match(inc$id, expo$id)]
  inc$prev_year <- expo$prev_year[match(inc$id, expo$id)]

  # transition matrix
  tm <- table(factor(tr$state_from, levels=1:4), factor(tr$state_to, levels=1:4))
  tm <- as.data.frame.matrix(tm); tm$state_from <- rownames(tm); rownames(tm) <- NULL
  tm <- tm[, c("state_from","1","2","3","4")]

  write.csv(tr,  file.path(outdir, paste0(db, "_transitions.csv")), row.names=FALSE, fileEncoding="UTF-8")
  write.csv(inc, file.path(outdir, paste0(db, "_incident_cases.csv")), row.names=FALSE, fileEncoding="UTF-8")
  write.csv(tm,  file.path(outdir, paste0(db, "_transition_matrix.csv")), row.names=FALSE, fileEncoding="UTF-8")
  all_trans[[db]] <- tr

  qc_lines <- c(qc_lines,
    sprintf("%s | raw_rows=%d | kept_rows=%d | persons=%d | incident_cases=%d | transitions=%d | death_transitions=%d | iwstat_nonzero=%d | radyear_nonmissing=%d | waves=%s",
      db, n0, nrow(df), length(unique(df$id)), length(first_idx), nrow(tr), sum(tr$state_to==4),
      sum(!is.na(iw) & iw != 0), sum(!is.na(df$death_year)), paste(sort(unique(df$wave)), collapse="/")))
  cat("DONE", db, "incident", length(first_idx), "trans", nrow(tr), "\n")
}

combined <- do.call(rbind, all_trans)
write.csv(combined, file.path(outdir, "ALL_transitions.csv"), row.names=FALSE, fileEncoding="UTF-8")
writeLines(c("WEEK1 QC (2026-12-06)", paste(rep("=", 80), collapse=""), qc_lines), file.path(outdir, "QC_summary.txt"))
cat("ALL DONE\n")
