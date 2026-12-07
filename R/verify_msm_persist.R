Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

cat("libPaths:\n"); print(.libPaths())
cat("\nmsm available:", requireNamespace("msm", quietly = TRUE), "\n")
cat("expm available:", requireNamespace("expm", quietly = TRUE), "\n")
cat("repos:", getOption("repos"), "\n")
if (requireNamespace("msm", quietly = TRUE)) cat("msm version:", as.character(packageVersion("msm")), "\n")
