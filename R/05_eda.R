# 05_eda.R
# Exploratory analysis on the TRAINING rows only.
# Saves tables and figures to results/.  Run:  source("R/05_eda.R")

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
library(dplyr)
library(tidyr)
library(ggplot2)

a <- readRDS("data/processed/analytic.rds")
train <- a |> filter(set == "train")
cat("Training rows:", nrow(train), "\n")

dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
theme_set(theme_minimal(base_size = 11))

cont <- c("age", "bmi", "waist", "cholesterol", "sleep", "income_ratio", "vigorous_days")
cats <- c("sex", "race", "education", "smoking", "alcohol", "diabetes")

# ---- Tables ------------------------------------------------------------------
long <- train |>
  pivot_longer(all_of(cont), names_to = "variable", values_to = "value")

desc_cont <- long |>
  group_by(variable, hypertension) |>
  summarise(mean = mean(value), sd = sd(value), median = median(value),
            .groups = "drop")
cat("\nContinuous predictors by hypertension status:\n")
print(as.data.frame(desc_cont), digits = 3)
write.csv(desc_cont, "results/descriptive_continuous.csv", row.names = FALSE)

desc_cat <- bind_rows(lapply(cats, function(v) {
  train |>
    group_by(level = as.character(.data[[v]])) |>
    summarise(n = n(), share_hypertension = mean(hypertension), .groups = "drop") |>
    mutate(variable = v, .before = 1)
}))
cat("\nShare with hypertension by category:\n")
print(as.data.frame(desc_cat), digits = 3)
write.csv(desc_cat, "results/descriptive_categorical.csv", row.names = FALSE)

cat("\nCorrelations between continuous predictors:\n")
cor_mat <- round(cor(train[, cont]), 2)
print(cor_mat)
write.csv(cor_mat, "results/correlations.csv")

# ---- Figures -----------------------------------------------------------------
# 1. Distribution of the continuous response
p1 <- ggplot(train, aes(sbp)) +
  geom_histogram(bins = 40) +
  labs(x = "Systolic blood pressure (mmHg)", y = "Count")
ggsave("results/figures/01_sbp_distribution.png", p1, width = 6, height = 4, dpi = 150)

# 2. Distribution of each continuous predictor (to judge skewness)
p2 <- ggplot(long, aes(value)) +
  geom_histogram(bins = 30) +
  facet_wrap(~variable, scales = "free") +
  labs(x = NULL, y = "Count")
ggsave("results/figures/02_predictor_distributions.png", p2, width = 9, height = 6, dpi = 150)

# 3. Hypertension against each continuous predictor, with a smoother
p3 <- ggplot(long, aes(value, hypertension)) +
  geom_jitter(height = 0.03, alpha = 0.08, size = 0.6) +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 6),
              method.args = list(family = binomial)) +
  facet_wrap(~variable, scales = "free_x") +
  labs(x = NULL, y = "Probability of hypertension")
ggsave("results/figures/03_hypertension_vs_continuous.png", p3, width = 9, height = 6, dpi = 150)

# 4. Systolic blood pressure against each continuous predictor, with a smoother
p4 <- ggplot(long, aes(value, sbp)) +
  geom_point(alpha = 0.08, size = 0.6) +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 6)) +
  facet_wrap(~variable, scales = "free_x") +
  labs(x = NULL, y = "Systolic blood pressure (mmHg)")
ggsave("results/figures/04_sbp_vs_continuous.png", p4, width = 9, height = 6, dpi = 150)

# 5. Share with hypertension in each category
p5 <- ggplot(desc_cat, aes(level, share_hypertension)) +
  geom_col() +
  facet_wrap(~variable, scales = "free_x") +
  scale_y_continuous(labels = scales::percent) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = "Share with hypertension")
ggsave("results/figures/05_hypertension_by_category.png", p5, width = 9, height = 6, dpi = 150)

message("Saved tables and figures to results/")