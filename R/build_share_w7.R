Sys.setlocale("LC_ALL", "en_US.UTF-8")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

# S3: rebuild SHARE transitions INCLUDING wave 7 (main analysis excludes w7).
# Logic copied from build_week1.R for db == "share"; only the w7 exclusion is removed.
# Output goes to out/week5_s3 so main files are untouched.
base <- AGING_DB_R
outdir <- file.path(OUTPUT_ROOT, "week5_s3")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

wy <- c(`1`=2004, `2`=2006, `4`=2010, `5`=2012, `6`=2014, `7`=2016, `8`=2019)
num <- function(d, v) {
  if (!v %in% names(d)) return(rep(NA_real_, nrow(d)))
  as.numeric(d[[v]])
}

e <- new.env(); load(file.path(base, "share.RData"), envir = e)
d <- get("share", envir = e)
n0 <- nrow(d)
iw <- if ("iwstat" %in% names(d)) num(d, "iwstat") else rep(NA_real_, n0)

d <- d[d$wave %in% as.numeric(names(wy)), ]   # KEEP wave 7 this time

df <- data.frame(
  cohort = "share",
  id = as.character(d[["mergeid"]]),
  wave = as.numeric(d$wave),
  year = unname(wy[as.character(d$wave)]),
  age = if ("agey" %in% names(d)) num(d, "agey") else num(d, "ragey_e"),
  sex = num(d, "ragender"),
  educ = num(d, "raeducl"),
  arth = num(d, "arthre"),
  pain_raw = num(d, "painlv"),
  death_year = num(d, "radyear"),
  bmi = if ("bmi" %in% names(d)) num(d, "bmi") else num(d, "mbmi"),
  smoke = num(d, "smokev"),
  cesd = num(d, "cesd"),
  adl = num(d, "dadliv"),
  iadl = rep(NA_real_, nrow(d)),
  met = num(d, "walkcomp"),
  grip = num(d, "gripsum"),
  rxarthr = num(d, "rxarthr"),
  stringsAsFactors = FALSE
)
df <- df[order(df$id, df$year), ]
df$state <- ifelse(df$pain_raw == 0, 1L, ifelse(df$pain_raw == 1, 2L, ifelse(df$pain_raw >= 2, 3L, NA_integer_)))
df <- df[!is.na(df$state) & !is.na(df$arth), ]
df <- df[!duplicated(df[, c("id", "year")]), ]

lagv <- function(x) unlist(tapply(x, df$id, function(z) c(NA, head(z, -1))), use.names = FALSE)
lagvars <- c("arth", "state", "year", "met", "grip", "age", "sex", "educ", "bmi", "smoke", "cesd", "adl", "iadl")
for (v in lagvars) df[[paste0(v, "_prev")]] <- lagv(df[[v]])

cand <- which(!is.na(df$arth_prev) & df$arth_prev == 0 & df$arth == 1)
cand <- cand[order(df$id[cand], df$year[cand])]
seen <- new.env(); first_idx <- integer(0)
for (i in cand) {
  k <- df$id[i]
  if (!exists(k, envir = seen, inherits = FALSE)) { assign(k, TRUE, envir = seen); first_idx <- c(first_idx, i) }
}
df$incident <- FALSE; df$incident[first_idx] <- TRUE
inc_ids <- unique(df$id[first_idx])

expo <- data.frame(
  id = df$id[first_idx], prev_year = df$year_prev[first_idx],
  stringsAsFactors = FALSE
)

inc_year <- setNames(df$year[first_idx], df$id[first_idx])
tp <- df[df$id %in% inc_ids & df$year >= inc_year[df$id], ]
tp <- tp[order(tp$id, tp$year), ]
tp$state_to <- unlist(tapply(tp$state, tp$id, function(z) c(z[-1], NA_integer_)), use.names = FALSE)
tp$year_to <- unlist(tapply(tp$year, tp$id, function(z) c(z[-1], NA_real_)), use.names = FALSE)
tp$gap_years <- tp$year_to - tp$year

dy <- tp$death_year
is_last <- is.na(tp$year_to)
death_between <- !is.na(dy) & !is.na(tp$year_to) & dy > tp$year & dy <= tp$year_to
death_after <- !is.na(dy) & is_last & dy >= tp$year
tp$state_to[death_between | death_after] <- 4L
tp$year_to[death_between | death_after] <- dy[death_between | death_after]
tp$gap_years[death_between | death_after] <- dy[death_between | death_after] - tp$year[death_between | death_after]

tr <- tp[!is.na(tp$state_to) & tp$gap_years > 0, ]
tr <- tr[, c("cohort", "id", "year", "age", "sex", "educ", "state", "state_to", "gap_years", "arth",
             "bmi", "smoke", "cesd", "adl", "iadl", "met", "grip", "rxarthr", "death_year")]
names(tr)[names(tr) == "state"] <- "state_from"
tr <- merge(tr, expo, by = "id", all.x = TRUE, sort = FALSE)
tr <- tr[order(tr$cohort, tr$id, tr$year), ]

inc <- df[first_idx, c("cohort", "id", "year", "age", "sex", "educ", "arth", "pain_raw", "state", "bmi", "smoke", "cesd", "adl", "met", "death_year")]
inc$prev_year <- expo$prev_year[match(inc$id, expo$id)]

write.csv(tr,  file.path(outdir, "share_w7_transitions.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(inc, file.path(outdir, "share_w7_incident_cases.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat("SHARE with w7: raw_rows", n0, "incident", length(first_idx), "transitions", nrow(tr),
    "death_transitions", sum(tr$state_to == 4), "\n")
cat("waves present:", paste(sort(unique(df$wave)), collapse = "/"), "\n")
cat("DONE\n")
