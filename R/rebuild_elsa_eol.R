Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

root <- PROJECT_ROOT
base <- AGING_DB_R

e <- new.env(); load(file.path(base, "elsa.RData"), envir = e)
d <- get("elsa", envir = e)
cat("raw rows:", nrow(d), "\n")

wave_year <- c(`1`=2002, `2`=2004, `3`=2006, `4`=2008, `5`=2010, `6`=2012,
               `7`=2014, `8`=2016, `9`=2018)
num <- function(d, v) if (v %in% names(d)) as.numeric(d[[v]]) else rep(NA_real_, nrow(d))

df <- data.frame(
  cohort = "elsa",
  id = as.character(d$idauniqc),
  wave = as.numeric(d$wave),
  year = unname(wave_year[as.character(d$wave)]),
  age = num(d, "agey"),
  sex = num(d, "ragender"),
  educ = num(d, "raeducl"),
  arth = num(d, "arthre"),
  pain_raw = num(d, "painlv"),
  death_year_rand = num(d, "radyear"),
  bmi = if ("bmi" %in% names(d)) num(d,"bmi") else num(d,"mbmi"),
  smoke = num(d,"smokev"), cesd = num(d,"cesd"),
  adl = num(d,"adltot6"), iadl = num(d,"iadltot2_e"),
  met = num(d,"walkcomp"), grip = num(d,"gripsum"), rxarthr = num(d,"rxarthr"),
  stringsAsFactors = FALSE
)

## splice in the end-of-life registry death year
eol <- read.csv(file.path(root, "out/week2/elsa_eol_deaths.csv"), stringsAsFactors = FALSE)
eol$id <- trimws(as.character(eol$idauniqc))
dy_eol <- setNames(eol$death_year, eol$id)
df$death_year_eol <- unname(dy_eol[df$id])
cat("rows with rand radyear:", sum(!is.na(df$death_year_rand)),
    "| with eol death year:", sum(!is.na(df$death_year_eol)), "\n")

## how many does EOL add?
ids_rand <- unique(df$id[!is.na(df$death_year_rand)])
ids_eol  <- unique(df$id[!is.na(df$death_year_eol)])
cat("persons with rand:", length(ids_rand), "| with eol:", length(ids_eol),
    "| eol adds:", length(setdiff(ids_eol, ids_rand)), "\n")

## final death year: prefer EOL (proxy report), fall back to RAND
df$death_year <- ifelse(!is.na(df$death_year_eol), df$death_year_eol, df$death_year_rand)

df <- df[!is.na(df$wave) & df$wave %in% as.numeric(names(wave_year)), ]
df <- df[order(df$id, df$year), ]
df$state <- ifelse(df$pain_raw == 0, 1L,
            ifelse(df$pain_raw == 1, 2L,
            ifelse(df$pain_raw >= 2, 3L, NA_integer_)))
df <- df[!is.na(df$state) & !is.na(df$arth), ]
df <- df[!duplicated(df[, c("id","year")]), ]

lagv <- function(x) unlist(tapply(x, df$id, function(z) c(NA, head(z,-1))), use.names = FALSE)
for (v in c("arth","state","year","met","grip","age","sex","educ","bmi","smoke","cesd","adl","iadl"))
  df[[paste0(v,"_prev")]] <- lagv(df[[v]])

cand <- which(!is.na(df$arth_prev) & df$arth_prev == 0 & df$arth == 1)
cand <- cand[order(df$id[cand], df$year[cand])]
seen <- new.env(); first_idx <- integer(0)
for (i in cand) { k <- df$id[i]; if (!exists(k, envir=seen, inherits=FALSE)) { assign(k, TRUE, envir=seen); first_idx <- c(first_idx, i) } }
cat("incident cases:", length(first_idx), "\n")
inc_ids <- unique(df$id[first_idx])

expo <- data.frame(id = df$id[first_idx], prev_year = df$year_prev[first_idx],
                   prev_met = df$met_prev[first_idx], prev_age = df$age_prev[first_idx],
                   prev_sex = df$sex_prev[first_idx], prev_educ = df$educ_prev[first_idx],
                   prev_bmi = df$bmi_prev[first_idx], prev_smoke = df$smoke_prev[first_idx],
                   prev_cesd = df$cesd_prev[first_idx], prev_adl = df$adl_prev[first_idx],
                   prev_iadl = df$iadl_prev[first_idx], stringsAsFactors = FALSE)

inc_year <- setNames(df$year[first_idx], df$id[first_idx])
tp <- df[df$id %in% inc_ids & df$year >= inc_year[df$id], ]
tp <- tp[order(tp$id, tp$year), ]
tp$state_to <- unlist(tapply(tp$state, tp$id, function(z) c(z[-1], NA_integer_)), use.names=FALSE)
tp$year_to  <- unlist(tapply(tp$year,  tp$id, function(z) c(z[-1], NA_real_)),   use.names=FALSE)
tp$gap_years <- tp$year_to - tp$year

dy <- tp$death_year
is_last <- is.na(tp$year_to)
death_between <- !is.na(dy) & !is.na(tp$year_to) & dy > tp$year & dy <= tp$year_to
death_after   <- !is.na(dy) & is_last & dy >= tp$year
tp$state_to[death_between | death_after] <- 4L
tp$year_to[death_between | death_after]  <- dy[death_between | death_after]
tp$gap_years[death_between | death_after] <- dy[death_between | death_after] - tp$year[death_between | death_after]

tr <- tp[!is.na(tp$state_to) & tp$gap_years > 0, ]
tr <- tr[, c("cohort","id","year","age","sex","educ","state","state_to","gap_years","arth",
             "bmi","smoke","cesd","adl","iadl","met","grip","rxarthr","death_year")]
names(tr)[names(tr)=="state"] <- "state_from"
tr <- merge(tr, expo, by="id", all.x=TRUE, sort=FALSE)
tr <- tr[order(tr$cohort, tr$id, tr$year), ]

## primary-analysis window (as before), plus a run without it
tr12 <- tr[tr$year <= 2012, ]
cat("\ntransitions (all):", nrow(tr), "| deaths:", sum(tr$state_to == 4), "\n")
cat("transitions (year<=2012):", nrow(tr12), "| deaths:", sum(tr12$state_to == 4), "\n")
cat("  of which with exposure:", sum(!is.na(tr12$prev_met)), "\n")

write.csv(tr12, file.path(root, "out/week2/elsa_transitions_eol.csv"), row.names = FALSE)
write.csv(tr,   file.path(root, "out/week2/elsa_transitions_eol_all.csv"), row.names = FALSE)

## compare with the old table
old <- read.csv(file.path(root, "out/week2/week3/elsa_transitions_le2012.csv"), stringsAsFactors = FALSE)
cat("\nOLD table: intervals", nrow(old), " deaths", sum(old$state_to == 4),
    " with exposure", sum(!is.na(old$prev_met)), "\n")
