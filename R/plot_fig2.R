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
         "ELSA" = "#7A8C3E", "KLoSA" = "#B08968")
STCOL <- c("No pain" = "#2F6F73", "Mild" = "#7FB3AE",
           "Moderate-severe" = "#A8595B")

hr  <- read.csv(file.path(fd, "transition_hr.csv"), stringsAsFactors = FALSE)
occ <- read.csv(file.path(fd, "occupancy.csv"), stringsAsFactors = FALSE)
los <- read.csv(file.path(fd, "los_long.csv"), stringsAsFactors = FALSE)

## ---------------- a ----------------
hp <- hr[hr$cohort == "Pooled", ]
hp$transition <- factor(hp$transition,
                        levels = rev(c("1->2","1->3","1->4","2->3","2->4","3->4",
                                       "2->1","3->1","3->2")))
hp$grp <- factor(ifelse(hp$worsening, "Deterioration", "Improvement"),
                 levels = c("Deterioration", "Improvement"))

pa <- ggplot(hp, aes(x = HR, y = transition)) +
  geom_vline(xintercept = 1, linewidth = 0.28, colour = "grey55") +
  geom_hline(yintercept = 3.5, linetype = "dotted", linewidth = 0.30, colour = "grey70") +
  geom_errorbar(aes(xmin = lo, xmax = hi, colour = grp), orientation = "y",
                width = 0, linewidth = 0.42) +
  geom_point(aes(colour = grp), size = 1.6) +
  annotate("text", x = 1.49, y = 9.2, label = "Deterioration", hjust = 1,
           size = 2.2, fontface = "bold", colour = COL$worse) +
  annotate("text", x = 1.49, y = 2.1, label = "Improvement (fixed = 1)", hjust = 1,
           size = 2.2, fontface = "bold", colour = COL$better) +
  scale_colour_manual(values = c(Deterioration = COL$worse, Improvement = COL$better),
                      guide = "none") +
  scale_x_log10(limits = c(0.55, 1.52), breaks = c(0.6, 0.7, 0.8, 1.0, 1.3),
                labels = c("0.6","0.7","0.8","1.0","1.3")) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.8))) +
  labs(x = "Hazard ratio, active vs inactive (log scale)", y = NULL,
       title = "Activity acts on deterioration only",
       subtitle = "pooled estimates; improvement transitions constrained to 1") +
  theme(axis.text.y = element_text(size = 5.9))

## ---------------- b ----------------
ob <- occ[occ$cohort %in% c("HRS","SHARE","ELSA","KLoSA"), ]
ob$cohort <- factor(ob$cohort, levels = c("HRS","SHARE","ELSA","KLoSA"))
ob$arm <- factor(ifelse(ob$active == 1, "Active", "Inactive"), levels = c("Active","Inactive"))

pb <- ggplot(ob, aes(x = age, y = no_modsevere*100, colour = arm)) +
  geom_line(linewidth = 0.62) +
  facet_wrap(~ cohort, nrow = 2) +
  scale_colour_manual(values = c(Active = COL$active, Inactive = COL$inactive), name = NULL) +
  scale_x_continuous(breaks = c(60, 75, 90)) +
  scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  labs(x = "Age (years)", y = "Without moderate-severe pain (%)",
       title = "Active individuals stay pain-free longer",
       subtitle = "model-implied probability, starting at age 60") +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.key.size = unit(0.28, "cm"),
        strip.text = element_text(size = 6.0),
        panel.spacing.x = unit(0.20, "cm"),
        panel.spacing.y = unit(0.28, "cm"),
        axis.text = element_text(size = 5.5),
        plot.subtitle = element_text(size = 5.5))

## ---------------- c ----------------
lc <- los[los$start_age == 60 & los$cohort %in% c("HRS","SHARE","ELSA","KLoSA"), ]
lc$cohort <- factor(lc$cohort, levels = rev(c("HRS","SHARE","ELSA","KLoSA")))
lc$arm <- factor(ifelse(lc$active == 1, "Active", "Inactive"), levels = c("Inactive","Active"))
lc$state <- factor(lc$state, levels = c("No pain","Mild","Moderate-severe"))

pc <- ggplot(lc, aes(x = years, y = cohort, fill = state)) +
  geom_col(width = 0.62, colour = NA, position = position_stack(reverse = TRUE)) +
  facet_wrap(~ arm, ncol = 2) +
  scale_fill_manual(values = STCOL, breaks = c("No pain","Mild","Moderate-severe"), name = NULL) +
  scale_x_continuous(breaks = c(0, 10, 20, 30), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Expected years from age 60", y = NULL,
       title = "Where the added years sit",
       subtitle = "state-specific life expectancy by baseline activity") +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.key.size = unit(0.26, "cm"),
        strip.text = element_text(size = 6.0),
        axis.text.y = element_text(size = 6.0),
        panel.spacing.x = unit(0.40, "cm"),
        plot.subtitle = element_text(size = 5.5))

fig2 <- (pa | pb) / pc +
  plot_layout(heights = c(1, 0.66), widths = c(1, 1.45)) +
  plot_annotation(tag_levels = "a")

save_pub(fig2, file.path(figdir, "Fig2_where_the_effect_operates"), 183, 168)
cat("FIG2 saved\n")
