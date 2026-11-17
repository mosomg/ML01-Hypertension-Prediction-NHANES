# 00_theme.R
# Shared look for every figure in the project (report and scripts).
# Usage at the top of a script:  source("R/00_theme.R")
# It sets the default theme and colours, and defines save_fig().

library(ggplot2)

# Colour-blind-safe colours (Okabe-Ito). The same meaning always gets the same colour.
PAL_OUTCOME <- c("No hypertension" = "#0072B2", "Hypertension" = "#D55E00")
PAL_SEX     <- c(Male = "#009E73", Female = "#CC79A7")
PAL_MODELS  <- c(LM = "#999999", GLM = "#0072B2", GAM = "#009E73",
                 SVM = "#E69F00", NN = "#CC79A7")

theme_report <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 3),
      plot.subtitle    = element_text(colour = "grey30", margin = margin(b = 8)),
      plot.caption     = element_text(colour = "grey40", size = base_size - 2,
                                      hjust = 0, margin = margin(t = 8)),
      plot.title.position   = "plot",
      plot.caption.position = "plot",
      strip.text       = element_text(face = "bold"),
      axis.title       = element_text(colour = "grey20"),
      panel.grid.minor = element_blank(),
      legend.position  = "bottom",
      legend.title     = element_text(face = "bold")
    )
}
theme_set(theme_report())

# Continuous scales use viridis by default
options(ggplot2.continuous.colour = "viridis",
        ggplot2.continuous.fill   = "viridis")

# Saves a figure for the report with a consistent size and resolution
save_fig <- function(plot, name, width = 7, height = 4.5) {
  dir.create("results/figures/report", recursive = TRUE, showWarnings = FALSE)
  path <- file.path("results/figures/report", name)
  ggsave(path, plot, width = width, height = height, dpi = 200, bg = "white")
  message("Saved ", path)
  invisible(path)
}