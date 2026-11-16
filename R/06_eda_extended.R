# 06_eda_extended.R
# Extended exploratory analysis. Uses the TRAINING rows, except for the comparison of
# included and excluded adults. Run after 05_eda.R:  source("R/06_eda_extended.R")

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
library(dplyr)
library(tidyr)
library(ggplot2)

a      <- readRDS("data/processed/analytic.rds")
adults <- readRDS("data/processed/adults_all.rds")
train  <- a |> filter(set == "train")

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
theme_set(theme_minimal(base_size = 11))
save_fig <- function(name, p, w = 8, h = 5) {
  ggsave(file.path("results/figures", name), p, width = w, height = h, dpi = 150)
}

cont <- c("age", "bmi", "waist", "cholesterol", "sleep", "income_ratio", "vigorous_days")
cats <- c("sex", "race", "education", "smoking", "alcohol", "diabetes")
all_vars <- c("hypertension", "sbp", cont, cats)

# ---- 1. Who is excluded? -------------------------------------------------------
adults$included <- adults$SEQN %in% a$SEQN
cmp <- adults |>
  group_by(included) |>
  summarise(n = n(), mean_age = mean(age), pct_female = 100 * mean(sex == "Female"),
            pct_hypertension = 100 * mean(hypertension, na.rm = TRUE),
            mean_bmi = mean(bmi, na.rm = TRUE), .groups = "drop")
cat("\n1. Included vs excluded adults:\n")
print(as.data.frame(cmp), digits = 3)
write.csv(cmp, "results/excluded_vs_included.csv", row.names = FALSE)

race_cmp <- round(100 * prop.table(table(adults$included, adults$race), 1), 1)
cat("\nRace mix (% within group; first row = excluded, second = included):\n")
print(race_cmp)
write.csv(as.data.frame.matrix(race_cmp), "results/excluded_vs_included_race.csv")

miss <- data.frame(variable = all_vars,
                   pct_missing = unname(sapply(all_vars,
                                  function(v) 100 * mean(is.na(adults[[v]])))))
p <- ggplot(miss, aes(reorder(variable, pct_missing), pct_missing)) +
  geom_col() + coord_flip() +
  labs(x = NULL, y = "Missing among adults (%)")
save_fig("06_missingness.png", p, 6, 5)

# ---- 2. Diagnosis and measured blood pressure ------------------------------------
train$ht_label <- factor(train$hypertension, levels = c(0, 1),
                         labels = c("No diagnosis", "Diagnosed hypertension"))
p <- ggplot(train, aes(ht_label, sbp)) +
  geom_boxplot(outlier.alpha = 0.3) +
  geom_hline(yintercept = c(130, 140), linetype = "dashed") +
  labs(x = NULL, y = "Systolic blood pressure (mmHg)")
save_fig("07_sbp_by_diagnosis.png", p, 6, 5)
cat("\n2. Diagnosed but systolic below 130:",
    round(100 * mean(train$sbp[train$hypertension == 1] < 130), 1), "%\n")
cat("   Not diagnosed but systolic 140 or above:",
    round(100 * mean(train$sbp[train$hypertension == 0] >= 140), 1), "%\n")

# ---- 3. Outliers -----------------------------------------------------------------
out_vars <- c("sbp", "bmi", "waist", "cholesterol", "income_ratio")
long_out <- train |>
  pivot_longer(all_of(out_vars), names_to = "variable", values_to = "value")
p <- ggplot(long_out, aes(y = value)) +
  geom_boxplot() +
  facet_wrap(~variable, scales = "free_y") +
  labs(y = NULL)
save_fig("08_outliers.png", p, 8, 5)
iqr_out <- sapply(out_vars, function(v) {
  x <- train[[v]]
  q <- quantile(x, c(0.25, 0.75))
  lim <- q + c(-1.5, 1.5) * diff(q)
  c(min = min(x), max = max(x), n_outside_1.5IQR = sum(x < lim[1] | x > lim[2]))
})
cat("\n3. Extremes and number of values outside 1.5 x IQR:\n")
print(round(t(iqr_out), 1))

# ---- 4. Interactions: smoothers by group -------------------------------------------
smooth_binary <- function(data, x, group, file, xlab) {
  p <- ggplot(data, aes(.data[[x]], hypertension,
                        colour = .data[[group]], fill = .data[[group]])) +
    geom_smooth(method = "gam", formula = y ~ s(x, k = 6),
                method.args = list(family = binomial), alpha = 0.15) +
    labs(x = xlab, y = "Probability of hypertension", colour = group, fill = group)
  save_fig(file, p, 7, 5)
}
train$age_band <- cut(train$age, breaks = c(19, 39, 59, Inf),
                      labels = c("20-39", "40-59", "60+"))
smooth_binary(train, "age", "sex", "09_age_by_sex.png", "Age (years)")
smooth_binary(train, "bmi", "age_band", "10_bmi_by_age_band.png", "BMI")
smooth_binary(train, "age", "diabetes", "11_age_by_diabetes.png", "Age (years)")

# ---- 5. Sleep: is there a U-shape? ----------------------------------------------------
train$sleep_band <- cut(train$sleep, breaks = c(0, 5, 6, 7, 8, 9, Inf),
                        labels = c("<=5", "5-6", "6-7", "7-8", "8-9", ">9"))
sleep_tab <- train |>
  group_by(sleep_band) |>
  summarise(n = n(), share = mean(hypertension), .groups = "drop") |>
  mutate(se = sqrt(share * (1 - share) / n))
cat("\n5. Hypertension by sleep band:\n")
print(as.data.frame(sleep_tab), digits = 3)
p <- ggplot(sleep_tab, aes(sleep_band, share)) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = share - 1.96 * se, ymax = share + 1.96 * se), width = 0.2) +
  geom_text(aes(label = paste0("n=", n)), vjust = -1.5, size = 3) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Hours of sleep (weekdays)", y = "Share with hypertension (95% interval)")
save_fig("12_sleep_bands.png", p, 7, 5)

# ---- 6. Vigorous recreational days (count variable) -----------------------------------
vig_tab <- train |>
  group_by(vigorous_days) |>
  summarise(n = n(), share = mean(hypertension), .groups = "drop")
cat("\n6. Hypertension by days of vigorous activity:\n")
print(as.data.frame(vig_tab), digits = 3)
p <- ggplot(vig_tab, aes(factor(vigorous_days), share)) +
  geom_col() +
  geom_text(aes(label = paste0("n=", n)), vjust = -0.4, size = 3) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Days of vigorous recreational activity per week",
       y = "Share with hypertension")
save_fig("13_vigorous_days.png", p, 7, 5)

# ---- 7. Systolic blood pressure by category ------------------------------------------
long_cat <- train |>
  mutate(across(all_of(cats), as.character)) |>
  pivot_longer(all_of(cats), names_to = "variable", values_to = "level")
p <- ggplot(long_cat, aes(level, sbp)) +
  geom_boxplot(outlier.alpha = 0.3) +
  facet_wrap(~variable, scales = "free_x") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = "Systolic blood pressure (mmHg)")
save_fig("14_sbp_by_category.png", p, 10, 7)

# ---- 8. Are train and test alike? -------------------------------------------------------
bal <- a |>
  group_by(set) |>
  summarise(n = n(), mean_age = mean(age), pct_female = 100 * mean(sex == "Female"),
            mean_bmi = mean(bmi), mean_chol = mean(cholesterol), mean_sleep = mean(sleep),
            mean_sbp = mean(sbp), pct_hypertension = 100 * mean(hypertension),
            .groups = "drop")
cat("\n8. Train vs test:\n")
print(as.data.frame(bal), digits = 3)
write.csv(bal, "results/train_vs_test.csv", row.names = FALSE)

# ---- 9. Do log transformations help? ------------------------------------------------------
skew <- function(x) mean((x - mean(x))^3) / sd(x)^3
sv <- c("sbp", "bmi", "waist", "cholesterol", "income_ratio")
skew_tab <- data.frame(variable = sv,
                       skew_raw = sapply(sv, function(v) skew(train[[v]])),
                       skew_log1p = sapply(sv, function(v) skew(log1p(train[[v]]))),
                       row.names = NULL)
cat("\n9. Skewness before and after log(1 + x):\n")
print(skew_tab, digits = 3)
write.csv(skew_tab, "results/skewness.csv", row.names = FALSE)

mk <- function(v) {
  rbind(data.frame(variable = v, scale = "raw", value = train[[v]]),
        data.frame(variable = v, scale = "log", value = log(train[[v]])))
}
tr <- do.call(rbind, lapply(c("sbp", "bmi", "cholesterol"), mk))
p <- ggplot(tr, aes(value)) +
  geom_histogram(bins = 30) +
  facet_grid(scale ~ variable, scales = "free") +
  labs(x = NULL, y = "Count")
save_fig("15_log_transform.png", p, 9, 5)

# ---- 10. Rank correlations (Spearman), including systolic blood pressure ------------------
cm <- cor(train[, c(cont, "sbp")], method = "spearman")
cm_df <- as.data.frame(as.table(cm))
p <- ggplot(cm_df, aes(Var1, Var2, fill = Freq)) +
  geom_tile() +
  geom_text(aes(label = round(Freq, 2)), size = 3) +
  scale_fill_gradient2(limits = c(-1, 1), low = "#2166ac", mid = "white", high = "#b2182b") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = NULL, fill = "Spearman")
save_fig("16_correlation_heatmap.png", p, 7, 6)

# ---- 11. Survey weights (indicative only) --------------------------------------------------
# The weights belong to all examined people, not to our complete-case subset,
# so these numbers only show how much the weights vary.
cat("\n11. Survey weight WTMEC2YR in the training rows: min", round(min(train$weight)),
    ", median", round(median(train$weight)), ", max", round(max(train$weight)), "\n")
cat("    Hypertension share, unweighted:", round(mean(train$hypertension), 3),
    " weighted:", round(weighted.mean(train$hypertension, train$weight), 3), "\n")

message("Saved figures 06-16 and tables to results/")