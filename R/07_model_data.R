# 07_model_data.R
# Builds the model-ready data set from the frozen analytic.rds (run after 04_split.R).
# 1. Checks columns and types
# 2. Decides whether the LM response is sbp or log(sbp) (decision log row 11)
# 3. Saves data/processed/model_data.rds and the scaling values for NN and SVM
# Run from the project folder:  source("R/07_model_data.R")

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
library(dplyr)
library(ggplot2)
library(splines)
source("R/00_theme.R")

d <- readRDS("data/processed/analytic.rds")

# ---- 1. Checks ---------------------------------------------------------------
needed <- c("SEQN", "hypertension", "sbp", "age", "sex", "race", "education",
            "income_ratio", "bmi", "cholesterol", "sleep", "vigorous_days",
            "smoking", "alcohol", "diabetes", "set", "fold")
stopifnot("Columns missing in analytic.rds" = all(needed %in% names(d)))

# fold is assigned to training rows only, so test rows have NA there by design
stopifnot("Missing values left in the model columns" =
            !anyNA(d[, setdiff(needed, "fold")]))
stopifnot("Every training row needs a fold, and test rows must have none" =
            !anyNA(d$fold[d$set == "train"]) && all(is.na(d$fold[d$set == "test"])))

cat("Rows:", nrow(d), "\n")
print(table(d$set))
cat("\nTypes of the predictors:\n")
print(sapply(d[, setdiff(needed, c("SEQN", "set", "fold"))], class))

# Categorical predictors as factors (levels keep their current order)
cat_vars <- c("sex", "race", "education", "smoking", "alcohol", "diabetes")
for (v in cat_vars) d[[v]] <- factor(d[[v]])

# Decision log row 12: NH White (largest group) is the reference level for race
d$race <- relevel(d$race, ref = "NH White")
stopifnot("Race reference level was not set to NH White" =
            levels(d$race)[1] == "NH White")

cat("\nLevels (the first level is the reference in the GLM and LM):\n")
for (v in cat_vars) cat(sprintf("  %-10s %s\n", v, paste(levels(d[[v]]), collapse = " | ")))

# ---- 2. Log or raw systolic pressure for the LM ------------------------------
train <- d[d$set == "train", ]
f <- sbp ~ ns(age, 3) + ns(bmi, 3) + sex + race + education + income_ratio +
  cholesterol + sleep + vigorous_days + smoking + alcohol + diabetes
fit_raw <- lm(f, data = train)
fit_log <- lm(update(f, log(sbp) ~ .), data = train)

skew <- function(x) { x <- x - mean(x); mean(x^3) / mean(x^2)^1.5 }
# Spread of residuals across fitted values: correlation of |resid| with fitted
spread <- function(m) cor(abs(resid(m)), fitted(m))

cmp <- data.frame(
  response = c("sbp", "log(sbp)"),
  residual_skewness = c(skew(resid(fit_raw)), skew(resid(fit_log))),
  abs_resid_vs_fitted = c(spread(fit_raw), spread(fit_log)),
  r_squared = c(summary(fit_raw)$r.squared, summary(fit_log)$r.squared)
)
cat("\nResidual comparison on the training rows (closer to 0 is better for the first two):\n")
print(cmp, digits = 3)
write.csv(cmp, "results/lm_response_comparison.csv", row.names = FALSE)

# Residual figures for the report (shared theme and colours)
scale_labels <- c("sbp" = "Original scale (sbp)", "log(sbp)" = "Log scale (log sbp)")
res <- bind_rows(
  data.frame(model = "sbp", fitted = fitted(fit_raw),
             resid = resid(fit_raw) / sd(resid(fit_raw))),
  data.frame(model = "log(sbp)", fitted = fitted(fit_log),
             resid = resid(fit_log) / sd(resid(fit_log)))
)
res$model <- factor(res$model, levels = names(scale_labels),
                    labels = unname(scale_labels))
cap_lm <- paste0("Linear model with all predictors, training rows (n = ",
                 format(nrow(train), big.mark = ","), ").")

p_qq <- ggplot(res, aes(sample = resid)) +
  stat_qq(size = 0.6, alpha = 0.6, colour = "#0072B2") +
  stat_qq_line(colour = "#D55E00", linewidth = 0.8) +
  facet_wrap(~ model) +
  labs(title    = "Residuals are closer to normal on the log scale",
       subtitle = "Points on the line mean normal residuals; the original scale curves away in the upper tail",
       x = "Theoretical quantiles", y = "Standardized residuals",
       caption = cap_lm)
save_fig(p_qq, "fig_lm_residual_qq.png", width = 8, height = 4.5)

p_fit <- ggplot(res, aes(fitted, resid)) +
  geom_point(alpha = 0.25, size = 0.6, colour = "#0072B2") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"),
              colour = "#D55E00", fill = "#D55E00", alpha = 0.2) +
  facet_wrap(~ model, scales = "free_x") +
  labs(title    = "Residual spread depends less on the fitted value on the log scale",
       subtitle = "On the original scale the spread widens as the fitted value rises",
       x = "Fitted value", y = "Standardized residuals",
       caption = cap_lm)
save_fig(p_fit, "fig_lm_residual_fitted.png", width = 8, height = 4.5)

# Rule fixed before looking at the result: use log(sbp) only if it lowers the
# residual skewness AND the spread-with-fitted correlation (in absolute value).
use_log <- abs(cmp$residual_skewness[2]) < abs(cmp$residual_skewness[1]) &&
  abs(cmp$abs_resid_vs_fitted[2]) < abs(cmp$abs_resid_vs_fitted[1])
cat("\nDecision: LM response =", if (use_log) "log(sbp)" else "sbp", "\n")
d$lm_response <- if (use_log) log(d$sbp) else d$sbp

# ---- 3. Scaling values for NN and SVM (training rows only) -------------------
num_vars <- c("age", "bmi", "income_ratio", "cholesterol", "sleep", "vigorous_days")
scaling <- data.frame(
  variable = num_vars,
  mean = sapply(train[num_vars], mean),
  sd   = sapply(train[num_vars], sd)
)
write.csv(scaling, "results/scaling_values.csv", row.names = FALSE)
cat("\nScaling values (training rows only, so no test information leaks):\n")
print(scaling, digits = 4)

d$hypertension_f <- factor(d$hypertension, levels = c(0, 1), labels = c("No", "Yes"))
attr(d, "lm_log") <- use_log
saveRDS(d, "data/processed/model_data.rds")
cat("\nSaved data/processed/model_data.rds (", nrow(d), "rows,", ncol(d), "columns )\n")