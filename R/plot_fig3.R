Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

root <- PROJECT_ROOT
source(file.path(root, "fig_theme.R"))
fd <- file.path(root, "out/week4/figdata")
figdir <- file.path(root, "out/week4/figures")

COH <- c("HRS" = "#2F6F73", "SHARE" = "#4A7BA7",
         "ELSA" = "#7A8C3E", "KLoSA" = "#B08968", "Main" = "#1A1A1A")

sens <- read.csv(file.path(root, "out/week2/week3/sensitivity_results.csv"), stringsAsFactors = FALSE)
loo_d <- read.csv(file.path(fd, "loo_delta.csv"), stringsAsFactors = FALSE)
loo_b <- read.csv(file.path(fd, "loo_beta.csv"), stringsAsFactors = FALSE)
meta <- read.csv(file.path(root, "out/week2/week3/meta_random_effects.csv"))
md60 <- meta[meta$outcome == "delta_npms60_years", ]
mb   <- meta[meta$outcome == "beta_activity_deterioration", ]

sens$cohort_short <- ifelse(grepl("^HRS\\+", sens$cohort), "Pooled",
                     ifelse(grepl("^HRS", sens$cohort), "HRS",
                     ifelse(grepl("^ELSA", sens$cohort), "ELSA",
                     ifelse(grepl("^5-cohort", sens$cohort), "Pooled", "SHARE"))))
sens$lab <- c("S4a  HRS, activity >= 15 MET",
              "S4b  SHARE, vigorous activity only",
              "S5   SHARE, no direct 1<->3 jump",
              "S6   SHARE, baseline no pain only",
              "S8   HRS, intervals <= 2 years",
              "S9   SHARE, no death within 2 years",
              "S13  ELSA, intervals end <= 2012",
              "S14  ELSA, intervals start <= 2010",
              "S1   severe-only outcome",
              "S7   HRS, multiple imputation",
              "S10  HRS+SHARE, survey weights",
              "S3   SHARE, wave 7 included")

## ---------------- a: sensitivity, delta ----------------
sa <- sens
sa$lab <- factor(sa$lab, levels = rev(sa$lab))
pa <- ggplot(sa, aes(x = delta60, y = lab, colour = cohort_short)) +
  geom_vline(xintercept = md60$est, linetype = "22", linewidth = 0.32, colour = "grey35") +
  geom_errorbar(aes(xmin = delta60 - 1.96*delta60_se, xmax = delta60 + 1.96*delta60_se),
                orientation = "y", width = 0, linewidth = 0.45) +
  geom_point(size = 1.6) +
  scale_colour_manual(values = c(HRS = COH[["HRS"]], SHARE = COH[["SHARE"]], ELSA = COH[["ELSA"]], Pooled = COH[["Main"]]), name = NULL) +
  scale_x_continuous(limits = c(-2.6, 12.2), breaks = seq(-2, 12, 2)) +
  labs(x = "Delta at age 60 (years)", y = NULL,
       title = "Sensitivity analyses",
       subtitle = sprintf("main estimate %.2f y (dashed); all twelve analyses fall on the same side", md60$est)) +
  theme(legend.position = c(0.90, 0.86), legend.direction = "vertical",
        legend.background = element_blank(),
        axis.text.y = element_text(size = 5.5),
        plot.subtitle = element_text(size = 5.4))

## ---------------- b: leave-one-cohort-out ----------------
ld <- loo_d
ld$excluded <- factor(ld$excluded, levels = rev(ld$excluded))

pb <- ggplot(ld, aes(y = excluded)) +
  geom_vline(xintercept = 0, linewidth = 0.28, colour = "grey55") +
  geom_vline(xintercept = md60$est, linetype = "22", linewidth = 0.32, colour = "grey35") +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y",
                width = 0, linewidth = 0.45, colour = COH[["Main"]]) +
  geom_point(aes(x = est), size = 1.6, colour = COH[["Main"]]) +
  geom_text(aes(x = 7.15, label = sprintf("%.2f", est)), size = 1.9,
            colour = "grey20", family = FONT, hjust = 1) +
  scale_x_continuous(limits = c(-0.4, 7.6), breaks = seq(0, 6, 2)) +
  labs(x = "Delta at age 60 (years)", y = NULL,
       title = "Leave-one-cohort-out",
       subtitle = sprintf("dashed: all four cohorts, %.2f y", md60$est)) +
  theme(axis.text.y = element_text(size = 5.8),
        plot.subtitle = element_text(size = 5.4))

## ---------------- c: sensitivity, beta ----------------
sc2 <- sens
sc2$lab <- factor(sc2$lab, levels = rev(sc2$lab))
pc <- ggplot(sc2, aes(x = beta, y = lab, colour = cohort_short)) +
  geom_vline(xintercept = mb$est, linetype = "22", linewidth = 0.32, colour = "grey35") +
  geom_errorbar(aes(xmin = beta - 1.96*beta_se, xmax = beta + 1.96*beta_se),
                orientation = "y", width = 0, linewidth = 0.45) +
  geom_point(size = 1.6) +
  geom_vline(xintercept = 0, linewidth = 0.28, colour = "grey55") +
  scale_colour_manual(values = c(HRS = COH[["HRS"]], SHARE = COH[["SHARE"]], ELSA = COH[["ELSA"]], Pooled = COH[["Main"]]), name = NULL) +
  scale_x_continuous(limits = c(-1.15, 0.30), breaks = c(-1.0, -0.8, -0.6, -0.4, -0.2, 0)) +
  labs(x = "Log hazard ratio for deterioration", y = NULL,
       title = "Effect direction is unchanged",
       subtitle = sprintf("main beta %.3f (dashed); no analysis crosses zero", mb$est)) +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 5.5),
        plot.subtitle = element_text(size = 5.4))

fig3 <- (pa | pb) / pc +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(tag_levels = "a")

save_pub(fig3, file.path(figdir, "Fig3_robustness"), 183, 150)
cat("FIG3 saved\n")
