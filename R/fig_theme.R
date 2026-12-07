Sys.setlocale("LC_ALL", "English")

## Portable paths. Override with environment variables; no local dataset is bundled.
PROJECT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_ROOT", unset = getwd())
CODE_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_CODE", unset = file.path(PROJECT_ROOT, "R"))
OUTPUT_ROOT <- Sys.getenv("ARTHRITIS_PAINKEEP_OUT", unset = file.path(PROJECT_ROOT, "out"))
AGING_DB_R <- Sys.getenv("AGING_DB_R", unset = file.path(PROJECT_ROOT, "data", "AGING_DB_R"))

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(ggrepel)
  library(dplyr); library(tidyr); library(forcats); library(scales)
})

## ---- shared publication theme ----
FONT <- "Arial"
COL <- list(
  active    = "#2F6F73",   # teal - exposed / active
  inactive  = "#B08968",   # warm sand - unexposed
  worse     = "#8C3A3A",   # muted brick - deterioration
  better    = "#7D8E9E",   # slate - improvement / null
  neutral   = "#8A8A8A",
  ink       = "#1A1A1A",
  light     = "#D9D9D9"
)

theme_nf <- function(base_size = 6.5) {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(
      axis.line        = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks       = element_line(linewidth = 0.35, colour = "black"),
      axis.text        = element_text(size = 5.8, colour = "black"),
      axis.title       = element_text(size = 6.3, colour = "black"),
      legend.title     = element_text(size = 6.0),
      legend.text      = element_text(size = 5.6),
      legend.key.size  = unit(0.28, "cm"),
      legend.background = element_blank(),
      strip.text       = element_text(size = 6.2, face = "bold"),
      plot.title       = element_text(size = 7.2, face = "bold", hjust = 0, colour = "black"),
      plot.subtitle    = element_text(size = 5.8, colour = "grey35", hjust = 0),
      plot.tag         = element_text(size = 9, face = "bold", family = FONT),
      panel.grid       = element_blank(),
      plot.margin      = margin(3, 4, 3, 3)
    )
}
theme_set(theme_nf())

save_pub <- function(plot, stem, width_mm = 183, height_mm = 120, dpi = 600) {
  w <- width_mm / 25.4; h <- height_mm / 25.4
  svglite::svglite(paste0(stem, ".svg"), width = w, height = h)
  print(plot); dev.off()
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = w, height = h, family = FONT)
  print(plot); dev.off()
  ragg::agg_tiff(paste0(stem, ".tiff"), width = w, height = h, units = "in", res = dpi, compression = "lzw")
  print(plot); dev.off()
  ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "in", res = 300)
  print(plot); dev.off()
  invisible(stem)
}
