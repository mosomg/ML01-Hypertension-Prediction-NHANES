# 05b_report_figures.R
# Polished figures for the report (curated set). Reads the frozen model data
# and writes to results/figures/report/. Run from the project folder.

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
source("R/00_theme.R")
library(dplyr)
library(tidyr)

d     <- readRDS("data/processed/model_data.rds")
train <- d[d$set == "train", ]
train$outcome <- factor(train$hypertension, levels = c(0, 1),
                        labels = names(PAL_OUTCOME))
n_train <- format(nrow(train), big.mark = ",")
overall <- mean(train$hypertension)
caption_base <- paste0("NHANES 2017-2018, training rows (n = ", n_train, "). ")

# Wraps long titles so they fit on the page
wrap_text <- function(x, width = 70) paste(strwrap(x, width), collapse = "\n")

# ---- Figure 1: hypertension by age and sex -----------------------------------
p1 <- ggplot(train, aes(age, hypertension, colour = sex, fill = sex)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"),
              method.args = list(family = binomial),
              linewidth = 1.2, alpha = 0.18) +
  scale_colour_manual(values = PAL_SEX) +
  scale_fill_manual(values = PAL_SEX) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(
    title    = "Diagnosed hypertension rises with age, and differently by sex",
    subtitle = "Men are higher until about age 60; women catch up and end higher, though the bands overlap",
    x = "Age (years)", y = "Probability of diagnosed hypertension",
    colour = NULL, fill = NULL,
    caption = paste0(caption_base, "Smoother: binomial GAM with 95% band.")
  )
save_fig(p1, "fig_age_by_sex.png")

# ---- Figure 2: distributions of the continuous predictors by outcome ---------
vars <- c(age = "Age (years)", bmi = "BMI (kg/m2)",
          cholesterol = "Total cholesterol (mg/dL)",
          income_ratio = "Income-to-poverty ratio", sleep = "Sleep (hours)")
long <- train |>
  select(outcome, all_of(names(vars))) |>
  pivot_longer(-outcome, names_to = "variable", values_to = "value") |>
  mutate(variable = factor(variable, levels = names(vars), labels = unname(vars)))

p2 <- ggplot(long, aes(value, fill = outcome, colour = outcome)) +
  geom_density(alpha = 0.35, linewidth = 0.7) +
  facet_wrap(~ variable, scales = "free", ncol = 3) +
  scale_fill_manual(values = PAL_OUTCOME) +
  scale_colour_manual(values = PAL_OUTCOME) +
  labs(
    title    = "Age and BMI separate the two groups; the other predictors hardly do",
    subtitle = "Distributions are almost identical for cholesterol, income and sleep",
    x = NULL, y = "Density", fill = NULL, colour = NULL,
    caption = paste0(caption_base, "Kernel density estimates. NHANES caps the income ratio at 5, which causes the spike at 5.")
  )
save_fig(p2, "fig_distributions_by_outcome.png", width = 9, height = 5.5)

# ---- Figure 3: prevalence by group with 95% confidence intervals -------------
cats <- c(sex = "Sex", race = "Race/ethnicity", education = "Education",
          smoking = "Smoking", alcohol = "Alcohol", diabetes = "Diabetes")
wilson_lo <- function(k, n, z = 1.96) {
  p <- k / n
  (p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / (1 + z^2 / n)
}
wilson_hi <- function(k, n, z = 1.96) {
  p <- k / n
  (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / (1 + z^2 / n)
}
prev <- bind_rows(lapply(seq_along(cats), function(i) {
  v <- names(cats)[i]
  train |>
    group_by(level = as.character(.data[[v]])) |>
    summarise(n = n(), k = sum(hypertension), .groups = "drop") |>
    mutate(variable = cats[[v]], var_order = i,
           level_order = match(level, levels(train[[v]])))
})) |>
  mutate(p = k / n, lo = wilson_lo(k, n), hi = wilson_hi(k, n),
         key = paste(variable, level, sep = "|")) |>
  arrange(var_order, level_order)
prev$key      <- factor(prev$key, levels = rev(prev$key))
prev$variable <- factor(prev$variable, levels = unname(cats))

p3 <- ggplot(prev, aes(p, key)) +
  geom_vline(xintercept = overall, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi),
                  colour = PAL_OUTCOME[["Hypertension"]], size = 0.45) +
  facet_grid(variable ~ ., scales = "free_y", space = "free_y") +
  scale_y_discrete(labels = function(x) sub("^.*\\|", "", x)) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 0.8)) +
  theme(strip.text.y = element_text(angle = 0, hjust = 0)) +
  labs(
    title    = "Diagnosed hypertension by group",
    subtitle = paste0("Dashed line: overall share (", round(100 * overall), "%). Unadjusted shares, not effects"),
    x = "Share with diagnosed hypertension (95% confidence interval)", y = NULL,
    caption = caption_base
  )
save_fig(p3, "fig_prevalence_by_group.png", width = 8, height = 6.5)

# ---- Figure 4: measured systolic pressure by diagnosis -----------------------
share_low  <- mean(train$sbp[train$hypertension == 1] < 130)
share_high <- mean(train$sbp[train$hypertension == 0] >= 140)

p4 <- ggplot(train, aes(outcome, sbp, fill = outcome)) +
  geom_violin(alpha = 0.45, colour = NA) +
  geom_boxplot(width = 0.15, outlier.size = 0.6, fill = "white") +
  geom_hline(yintercept = c(130, 140), linetype = "dashed", colour = "grey40") +
  annotate("text", x = 2.48, y = c(130, 140), label = c("130", "140"),
           vjust = -0.4, hjust = 1, size = 3, colour = "grey30") +
  scale_fill_manual(values = PAL_OUTCOME, guide = "none") +
  labs(
    title    = wrap_text("Measured pressure overlaps strongly between diagnosed and undiagnosed adults", 60),
    subtitle = wrap_text(sprintf("%.0f%% of adults with a diagnosis measure below 130 mmHg; %.0f%% of adults without one measure 140 or higher",
                                 100 * share_low, 100 * share_high), 85),
    x = NULL, y = "Measured systolic pressure (mmHg)",
    caption = paste0(caption_base, "Mean of the available oscillometric readings.")
  )
save_fig(p4, "fig_sbp_by_diagnosis.png", width = 7, height = 5.5)