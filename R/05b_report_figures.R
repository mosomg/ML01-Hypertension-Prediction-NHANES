# 05b_report_figures.R
# Polished figures and Table 1 for the report (curated set). Reads the frozen
# model data and writes to results/figures/report/ and results/table1.csv.
# Run from the project folder:  source("R/05b_report_figures.R")

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
source("R/00_theme.R")
source("R/functions.R")   # defines PREDICTORS
library(dplyr)
library(tidyr)

d     <- readRDS("data/processed/model_data.rds")
train <- d[d$set == "train", ]
train$outcome <- factor(train$hypertension, levels = c(0, 1),
                        labels = names(PAL_OUTCOME))
n_train <- format(nrow(train), big.mark = ",")
overall <- mean(train$hypertension)
caption_base <- paste0("NHANES 2017-2018, training rows (n = ", n_train, "). ")

# Wraps long titles and captions so they fit on the page
wrap_text <- function(x, width = 70) paste(strwrap(x, width), collapse = "\n")

# Wilson 95% confidence interval for a share k / n
wilson_lo <- function(k, n, z = 1.96) {
  p <- k / n
  (p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / (1 + z^2 / n)
}
wilson_hi <- function(k, n, z = 1.96) {
  p <- k / n
  (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / (1 + z^2 / n)
}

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

# ---- Figure 5: hypertension by BMI within age bands --------------------------
train$age_band <- cut(train$age, breaks = c(19, 39, 59, Inf),
                      labels = c("20-39", "40-59", "60 and over"))
p5 <- ggplot(train, aes(bmi, hypertension, colour = age_band, fill = age_band)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"),
              method.args = list(family = binomial),
              linewidth = 1.1, alpha = 0.15) +
  scale_colour_viridis_d(end = 0.85) +
  scale_fill_viridis_d(end = 0.85) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(
    title    = wrap_text("Higher BMI goes with more diagnosed hypertension in every age band", 65),
    subtitle = wrap_text("Age sets the level; within each band the curve rises and levels off at high BMI, where few people are and the bands widen", 85),
    x = "BMI (kg/m2)", y = "Probability of diagnosed hypertension",
    colour = "Age band", fill = "Age band",
    caption = paste0(caption_base, "Smoother: binomial GAM with 95% band.")
  )
save_fig(p5, "fig_bmi_by_age_band.png")

# ---- Figure 6: hypertension by days of vigorous activity ---------------------
vig <- train |>
  group_by(days = vigorous_days) |>
  summarise(n = n(), k = sum(hypertension), .groups = "drop") |>
  mutate(p = k / n, lo = wilson_lo(k, n), hi = wilson_hi(k, n))
share_zero <- mean(train$vigorous_days == 0)
r_age_vig  <- cor(train$age, train$vigorous_days, method = "spearman")

p6 <- ggplot(vig, aes(days, p)) +
  geom_pointrange(aes(ymin = lo, ymax = hi),
                  colour = PAL_OUTCOME[["Hypertension"]], size = 0.5) +
  geom_text(aes(y = hi, label = paste0("n=", n)), vjust = -0.8, size = 3,
            colour = "grey30") +
  scale_x_continuous(breaks = 0:7) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 0.8)) +
  labs(
    title    = wrap_text("Diagnosed hypertension is highest among adults with no vigorous activity", 65),
    subtitle = wrap_text(sprintf("%.0f%% of adults report zero days. Unadjusted shares: older adults are less active (Spearman %.2f with age), so age explains part of the pattern",
                                 100 * share_zero, r_age_vig), 85),
    x = "Days of vigorous recreational activity per week",
    y = "Share with diagnosed hypertension",
    caption = paste0(caption_base, "95% confidence intervals.")
  )
save_fig(p6, "fig_vigorous_days.png", height = 5)

# ---- Figure 7: hypertension by sleep duration --------------------------------
train$sleep_band <- cut(train$sleep, breaks = c(-Inf, 6, 7, 8, 9, Inf),
                        right = FALSE,
                        labels = c("under 6", "6 to 6.9", "7 to 7.9",
                                   "8 to 8.9", "9 or more"))
slp <- train |>
  group_by(band = sleep_band) |>
  summarise(n = n(), k = sum(hypertension), .groups = "drop") |>
  mutate(p = k / n, lo = wilson_lo(k, n), hi = wilson_hi(k, n))

p7 <- ggplot(slp, aes(band, p)) +
  geom_hline(yintercept = overall, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(ymin = lo, ymax = hi),
                  colour = PAL_OUTCOME[["Hypertension"]], size = 0.5) +
  geom_text(aes(y = hi, label = paste0("n=", n)), vjust = -0.8, size = 3,
            colour = "grey30") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 0.8)) +
  labs(
    title    = "Sleep duration shows only a faint U shape",
    subtitle = paste0("Dashed line: overall share (", round(100 * overall), "%). Unadjusted; most intervals include the overall share"),
    x = "Usual sleep on workdays (hours)",
    y = "Share with diagnosed hypertension",
    caption = paste0(caption_base, "95% confidence intervals.")
  )
save_fig(p7, "fig_sleep.png")

# ---- Figure 8: hypertension by age and diabetes ------------------------------
PAL_DIABETES <- c(No = "#999999", Yes = "#E69F00")
p8 <- ggplot(train, aes(age, hypertension, colour = diabetes, fill = diabetes)) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"),
              method.args = list(family = binomial),
              linewidth = 1.2, alpha = 0.18) +
  scale_colour_manual(values = PAL_DIABETES) +
  scale_fill_manual(values = PAL_DIABETES) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(
    title    = "The diabetes gap is largest in middle age",
    subtitle = wrap_text("Cross-validation did not support an age-by-diabetes interaction in the models, so the models keep a single diabetes effect", 85),
    x = "Age (years)", y = "Probability of diagnosed hypertension",
    colour = "Diabetes", fill = "Diabetes",
    caption = wrap_text(paste0(caption_base, "Smoother: binomial GAM with 95% band. Few people with diabetes are under 30, so the band is wide there."), 100)
  )
save_fig(p8, "fig_age_by_diabetes.png")

# ---- Figure 9: correlations between the numeric variables --------------------
num <- c(age = "Age", bmi = "BMI", waist = "Waist", cholesterol = "Cholesterol",
         income_ratio = "Income ratio", sleep = "Sleep",
         vigorous_days = "Vigorous days", sbp = "Systolic BP")
cm <- cor(train[names(num)], method = "spearman")
cl <- as.data.frame(as.table(cm))
names(cl) <- c("x", "y", "r")
cl$x <- factor(cl$x, levels = names(num), labels = unname(num))
cl$y <- factor(cl$y, levels = rev(names(num)), labels = rev(unname(num)))

p9 <- ggplot(cl, aes(x, y, fill = r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00",
                       limits = c(-1, 1), name = "Spearman") +
  coord_fixed() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        panel.grid = element_blank()) +
  labs(
    title    = "Correlations between the numeric variables",
    subtitle = wrap_text(sprintf("Waist circumference and BMI: Spearman %.2f, so waist is not used as a predictor",
                                 cm["bmi", "waist"]), 90),
    x = NULL, y = NULL,
    caption = caption_base
  )
save_fig(p9, "fig_correlations.png", width = 7, height = 6.5)

# ---- Figure 10a: sample selection --------------------------------------------
flow <- read.csv("data/processed/n_flow.csv")
flow$step <- sub("13 predictors", "model variables (12 predictors plus waist)",
                 flow$step)
flow$step <- factor(flow$step, levels = rev(flow$step))

p10a <- ggplot(flow, aes(n, step)) +
  geom_col(fill = "#56B4E9", width = 0.7) +
  geom_text(aes(label = format(n, big.mark = ",")), hjust = -0.15, size = 3.5) +
  scale_x_continuous(labels = scales::comma,
                     expand = expansion(mult = c(0, 0.12))) +
  scale_y_discrete(labels = function(x) vapply(x, function(s)
    paste(strwrap(s, 38), collapse = "\n"), character(1))) +
  labs(
    title    = "From all participants to the final sample",
    subtitle = "Number of people remaining after each selection step",
    x = "Number of people", y = NULL,
    caption = "NHANES 2017-2018."
  )
save_fig(p10a, "fig_sample_selection.png", width = 8, height = 4)

# ---- Figure 10b: missing values by variable ----------------------------------
adults <- readRDS("data/processed/adults_all.rds")
mv <- intersect(c(PREDICTORS, "waist", "sbp", "hypertension"), names(adults))
miss <- data.frame(variable = mv,
                   pct = vapply(mv, function(v) 100 * mean(is.na(adults[[v]])),
                                numeric(1)))
miss$variable <- factor(miss$variable, levels = miss$variable[order(miss$pct)])

p10b <- ggplot(miss, aes(pct, variable)) +
  geom_col(fill = "#56B4E9", width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), hjust = -0.15, size = 3.5) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title    = "Share of missing values by variable",
    subtitle = wrap_text(sprintf("%s adults in the cleaned file; %s have every model variable complete",
                                 format(nrow(adults), big.mark = ","),
                                 format(nrow(d), big.mark = ",")), 80),
    x = "Missing (%)", y = NULL,
    caption = "NHANES 2017-2018, adults aged 20 and over."
  )
save_fig(p10b, "fig_missingness.png", width = 7, height = 5)

# ---- Figure 11: measured systolic pressure against the continuous predictors --
# The linear model's response, shown on the log scale it is modelled on.
# Smoothers are fitted separately for men and women (brief: smoothers on
# exploratory graphs of the response against a predictor).
sbp_long <- train |>
  select(sbp, sex, all_of(names(vars))) |>
  pivot_longer(all_of(names(vars)), names_to = "variable", values_to = "value") |>
  mutate(variable = factor(variable, levels = names(vars), labels = unname(vars)))
r_age_sbp <- cor(train$age, train$sbp, method = "spearman")

p11 <- ggplot(sbp_long, aes(value, sbp, colour = sex, fill = sex)) +
  geom_point(alpha = 0.08, size = 0.4) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"),
              linewidth = 1, alpha = 0.2) +
  facet_wrap(~ variable, scales = "free_x", ncol = 3) +
  scale_y_log10(breaks = c(80, 100, 120, 140, 160, 200)) +
  scale_colour_manual(values = PAL_SEX) +
  scale_fill_manual(values = PAL_SEX) +
  labs(
    title    = "Measured systolic pressure against the continuous predictors",
    subtitle = wrap_text(sprintf("Age shows the clearest trend (Spearman %.2f with systolic pressure). Smoothers by sex, on the log scale used by the linear model", r_age_sbp), 90),
    x = NULL, y = "Measured systolic pressure (mmHg, log scale)",
    colour = NULL, fill = NULL,
    caption = paste0(caption_base, "Smoother: GAM with 95% band, fitted on the log scale.")
  )
save_fig(p11, "fig_sbp_vs_predictors.png", width = 9, height = 5.5)

# ---- Figure 12: diagnosis against cholesterol, income and sleep (smoothers) ---
# Replaces the binned sleep plot in the report: one smoother per predictor,
# with a rug that shows where the data are.
weak <- c(cholesterol = "Total cholesterol (mg/dL)",
          income_ratio = "Income-to-poverty ratio",
          sleep = "Sleep (hours)")
weak_long <- train |>
  select(hypertension, all_of(names(weak))) |>
  pivot_longer(-hypertension, names_to = "variable", values_to = "value") |>
  mutate(variable = factor(variable, levels = names(weak), labels = unname(weak)))

p12 <- ggplot(weak_long, aes(value, hypertension)) +
  geom_hline(yintercept = overall, linetype = "dashed", colour = "grey50") +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"),
              method.args = list(family = binomial),
              colour = PAL_OUTCOME[["Hypertension"]],
              fill   = PAL_OUTCOME[["Hypertension"]],
              linewidth = 1.1, alpha = 0.18) +
  geom_rug(sides = "b", alpha = 0.05, length = unit(0.03, "npc")) +
  facet_wrap(~ variable, scales = "free_x", ncol = 3) +
  scale_y_continuous(labels = scales::percent) +
  coord_cartesian(ylim = c(0, 0.8)) +   # zoom only; does not drop data
  labs(
    title    = "Diagnosed hypertension against cholesterol, income and sleep",
    subtitle = paste0("Dashed line: overall share (", round(100 * overall),
                      "%). Unadjusted; the rug at the bottom shows where the data are"),
    x = NULL, y = "Probability of diagnosed hypertension",
    caption = paste0(caption_base, "Smoother: binomial GAM with 95% band.")
  )
save_fig(p12, "fig_weak_predictors.png", width = 9, height = 4)

# ---- Table 1: descriptive statistics by outcome (training rows) --------------
fmt_mean_sd <- function(x) sprintf("%.1f (%.1f)", mean(x), sd(x))
fmt_n_pct   <- function(k, n) sprintf("%d (%.0f%%)", k, 100 * k / n)
y0 <- train$hypertension == 0
y1 <- !y0

t1_num <- c(age = "Age (years)", bmi = "BMI (kg/m2)", waist = "Waist (cm)",
            cholesterol = "Total cholesterol (mg/dL)",
            income_ratio = "Income-to-poverty ratio", sleep = "Sleep (hours)",
            vigorous_days = "Vigorous activity (days per week)",
            sbp = "Systolic pressure (mmHg)")

n_row <- data.frame(Variable = "N", Level = "",
                    `No hypertension` = as.character(sum(y0)),
                    Hypertension = as.character(sum(y1)),
                    Overall = as.character(nrow(train)),
                    check.names = FALSE, stringsAsFactors = FALSE)
num_rows <- do.call(rbind, lapply(names(t1_num), function(v) {
  data.frame(Variable = t1_num[[v]], Level = "mean (SD)",
             `No hypertension` = fmt_mean_sd(train[[v]][y0]),
             Hypertension = fmt_mean_sd(train[[v]][y1]),
             Overall = fmt_mean_sd(train[[v]]),
             check.names = FALSE, stringsAsFactors = FALSE)
}))
cat_rows <- do.call(rbind, lapply(names(cats), function(v) {
  do.call(rbind, lapply(levels(train[[v]]), function(l) {
    in_l <- train[[v]] == l
    data.frame(Variable = cats[[v]], Level = l,
               `No hypertension` = fmt_n_pct(sum(in_l & y0), sum(y0)),
               Hypertension = fmt_n_pct(sum(in_l & y1), sum(y1)),
               Overall = fmt_n_pct(sum(in_l), nrow(train)),
               check.names = FALSE, stringsAsFactors = FALSE)
  }))
}))
table1 <- rbind(n_row, num_rows, cat_rows)
write.csv(table1, "results/table1.csv", row.names = FALSE)
message("Saved results/table1.csv")
