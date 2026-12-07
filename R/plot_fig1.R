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
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

COH <- c("HRS" = "#2F6F73", "SHARE" = "#4A7BA7",
         "ELSA" = "#7A8C3E", "KLoSA" = "#B08968", "Pooled" = "#1A1A1A")

flow <- read.csv(file.path(fd, "flow.csv"), stringsAsFactors = FALSE)
conv <- read.csv(file.path(root, "out/week2/week3/main_convergence.csv"))
conv$cohort <- c("HRS","SHARE","ELSA","KLoSA","MHAS")
meta <- read.csv(file.path(root, "out/week2/week3/meta_random_effects.csv"))
md60 <- meta[meta$outcome == "delta_npms60_years", ]
agr  <- read.csv(file.path(fd, "age_gradient.csv"))
qest <- read.csv(file.path(root, "out/week2/week3/main_Q_estimates.csv"))

## ---------------- a ----------------
fa <- flow %>%
  mutate(cohort = factor(cohort, levels = rev(c("HRS","SHARE","ELSA","KLoSA","MHAS")))) %>%
  ggplot(aes(x = incident, y = cohort)) +
  geom_col(fill = COL$active, width = 0.6) +
  geom_text(aes(label = paste0(comma(incident), " / ", comma(persons))),
            hjust = -0.06, size = 2.0, colour = "grey25") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.62)), labels = comma,
                     limits = c(0, 9200)) +
  labs(x = "Incident cases / eligible persons", y = NULL,
       title = "Cohort assembly", subtitle = "5 cohorts; incident = first positive wave after a negative wave") +
  theme(axis.text.y = element_text(size = 6.0))

## ---------------- b ----------------
q <- qest[qest$cohort == "HRS", ]
rate_of <- function(f, t) {
  r <- q[q$transition == paste0(f, "->", t), "rate"]
  if (length(r) == 0) NA_real_ else r
}
nodes <- data.frame(
  x = c(1, 2.15, 3.3, 2.15), y = c(3, 3, 3, 0.95),
  lab = c("1\nno pain", "2\nmild", "3\nmod-severe", "4\ndeath")
)
fb <- ggplot() + coord_cartesian(xlim = c(0.3, 3.8), ylim = c(0.30, 4.02)) + theme_void(base_size = 6.5)

## horizontal bidirectional pairs
pair <- data.frame(
  xa = c(1.32, 1.32, 2.47, 2.47), ya = c(3.13, 2.87, 3.13, 2.87),
  xb = c(1.83, 1.83, 2.98, 2.98), yb = c(3.13, 2.87, 3.13, 2.87),
  lab = c(rate_of(1,2), rate_of(2,1), rate_of(2,3), rate_of(3,2)),
  lx = c(1.57, 1.57, 2.72, 2.72), ly = c(3.29, 2.71, 3.29, 2.71),
  grp = c("worse","better","worse","better"), stringsAsFactors = FALSE)
for (i in seq_len(nrow(pair))) {
  d <- pair[i, ]
  fb <- fb + geom_segment(data = d, aes(x = xa, y = ya, xend = xb, yend = yb, colour = grp),
                          linewidth = 0.38, show.legend = (i == 1),
                          arrow = arrow(length = unit(0.055, "cm"), type = "closed"))
}
fb <- fb +
  geom_text(data = pair, aes(x = lx, y = ly, label = sprintf("%.2f", lab)),
            size = 1.8, colour = "grey20")

## arcs for 1<->3 : both arch upward so they never cross the death flow
arc <- data.frame(xa = c(1.0, 1.0), ya = c(3.02, 3.0), xb = c(3.3, 3.3), yb = c(3.02, 3.0),
                  lab = c(rate_of(1,3), rate_of(3,1)), lx = c(2.15, 2.15),
                  ly = c(3.86, 3.60), curv = c(-0.26, -0.58),
                  grp = c("worse","better"), stringsAsFactors = FALSE)
for (i in seq_len(nrow(arc))) {
  d <- arc[i, ]
  fb <- fb + geom_curve(data = d, aes(x = xa, y = ya, xend = xb, yend = yb, colour = grp),
                        curvature = d$curv, linewidth = 0.38, show.legend = FALSE,
                        arrow = arrow(length = unit(0.055, "cm"), type = "closed"))
}
fb <- fb + geom_text(data = arc, aes(x = lx, y = ly, label = sprintf("%.2f", lab)),
                     size = 1.8, colour = "grey20")

## deaths
dd <- data.frame(xa = c(1, 2.1, 3.2), ya = rep(2.78, 3),
                 xb = c(2.02, 2.32, 2.18), yb = rep(1.28, 3),
                 lab = c(rate_of(1,4), rate_of(2,4), rate_of(3,4)),
                 lx = c(1.02, 2.1, 3.18), ly = c(1.98, 1.72, 1.98),
                 curv = c(0.22, 0, -0.22), stringsAsFactors = FALSE)
for (i in seq_len(nrow(dd))) {
  d <- dd[i, ]
  fb <- fb + geom_curve(data = d, aes(x = xa, y = ya, xend = xb, yend = yb),
                        curvature = d$curv, linewidth = 0.38, colour = COL$worse,
                        arrow = arrow(length = unit(0.055, "cm"), type = "closed"))
}
fb <- fb +
  geom_text(data = dd, aes(x = lx, y = ly, label = sprintf("%.2f", lab)),
            size = 1.8, colour = "grey20") +
  geom_point(data = nodes, aes(x = x, y = y), shape = 21, size = 15,
             fill = "white", colour = "black", stroke = 0.45) +
  geom_text(data = nodes, aes(x = x, y = y, label = lab), size = 1.8, lineheight = 0.92) +
  scale_colour_manual(values = c(worse = COL$worse, better = COL$better),
                      labels = c(worse = "Deterioration", better = "Improvement"), name = NULL) +
  labs(title = "Four-state structure", subtitle = "HRS rates per year at age 65, inactive") +
  theme(plot.title = element_text(size = 7.2, face = "bold", hjust = 0, margin = margin(b = 2)),
        plot.subtitle = element_text(size = 5.5, colour = "grey35", hjust = 0),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-6, 0, 0, 0),
        legend.text = element_text(size = 5.2),
        legend.key.size = unit(0.26, "cm"),
        plot.margin = margin(3, 2, 3, 2))

## ---------------- c ----------------
fr <- rbind(
  data.frame(cohort = conv$cohort[conv$cohort != "MHAS"],
             est = conv$delta60[conv$cohort != "MHAS"],
             se  = conv$delta60_se[conv$cohort != "MHAS"]),
  data.frame(cohort = "Pooled", est = md60$est, se = md60$se)
)
fr$lo <- fr$est - 1.96*fr$se; fr$hi <- fr$est + 1.96*fr$se
fr$cohort <- factor(fr$cohort, levels = rev(c("Pooled","HRS","SHARE","ELSA","KLoSA")))
fr$pooled <- fr$cohort == "Pooled"
fr$ylab <- sprintf("%s\n%.2f [%.2f, %.2f]", as.character(fr$cohort), fr$est, fr$lo, fr$hi)
fc <- ggplot(fr, aes(y = cohort)) +
  geom_vline(xintercept = 0, linewidth = 0.28, colour = "grey55") +
  geom_vline(xintercept = md60$est, linetype = "22", linewidth = 0.32, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi, colour = cohort), orientation = "y",
                width = 0, linewidth = 0.45) +
  geom_point(aes(x = est, colour = cohort, size = pooled, shape = pooled), show.legend = FALSE) +
  scale_colour_manual(values = COH, guide = "none") +
  scale_size_manual(values = c(`FALSE` = 1.5, `TRUE` = 2.4)) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 23)) +
  scale_y_discrete(labels = setNames(fr$ylab, as.character(fr$cohort))) +
  scale_x_continuous(limits = c(-2.0, 11.4), breaks = seq(0, 10, 2),
                     expand = expansion(mult = c(0.01, 0.01))) +
  labs(x = "Extra years without moderate-to-severe pain at age 60 (active - inactive)", y = NULL,
       title = "Primary effect",
       subtitle = sprintf("pooled \u0394 = %.2f y (95%% CI %.2f-%.2f), I\u00b2 = %.0f%%;  mean [95%% CI]",
                          md60$est, md60$ci_lo, md60$ci_hi, md60$I2)) +
  theme(axis.text.y = element_text(size = 5.4, colour = "black", lineheight = 0.95),
        plot.subtitle = element_text(size = 5.5),
        plot.margin = margin(3, 4, 3, 14))

## ---------------- d ----------------
agr$cohort <- factor(agr$cohort, levels = c("HRS","SHARE","ELSA","KLoSA"))
fdp <- ggplot(agr, aes(x = start_age, y = delta, colour = cohort, group = cohort)) +
  geom_line(linewidth = 0.45) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = COH[names(COH) != "Pooled"], name = NULL) +
  scale_x_continuous(breaks = c(60, 70, 80), limits = c(56, 92)) +
  scale_y_continuous(limits = c(0.6, 6.8)) +
  labs(x = "Starting age (years)", y = "Extra years without mod-severe pain",
       title = "Attenuation with age", subtitle = "same contrast, three baseline ages") +
  theme(legend.position = c(0.80, 0.84), legend.direction = "vertical",
        legend.background = element_blank(),
        plot.subtitle = element_text(size = 5.5))

fig1 <- (fa | fb) / (fc | fdp) +
  plot_layout(heights = c(0.9, 1.1)) +
  plot_annotation(tag_levels = "a")

save_pub(fig1, file.path(figdir, "Fig1_design_and_effect"), 183, 145)
cat("FIG1 saved\n")
