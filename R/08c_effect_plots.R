# 08c_effect_plots.R
# Effect plots for the SELECTED linear model and binomial GLM: how age changes
# systolic pressure and the probability of a diagnosis, for men and women.
# The other predictors are held at a typical adult (training median for numbers,
# most common level for categories). Reads the models saved by 08_lm_glm.R and
# fits nothing new.
# Run from the project folder:  source("R/08c_effect_plots.R")

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
library(dplyr)
library(ggplot2)
library(splines)   # needed to predict from models with ns() terms
source("R/00_theme.R")

# ---- 1. Saved models and training rows ----------------------------------------
mods <- readRDS("results/models/lm_glm_models.rds")
cat("Objects in lm_glm_models.rds:", paste(names(mods), collapse = ", "), "\n")
glm_name <- grep("^glm_ext", names(mods), value = TRUE)
stopifnot("lm_ext not found in lm_glm_models.rds"  = "lm_ext" %in% names(mods),
          "glm_ext not found in lm_glm_models.rds" = length(glm_name) == 1)
lm_ext  <- mods$lm_ext
glm_ext <- mods[[glm_name]]
lm_log  <- isTRUE(mods$lm_log)
cat("Selected LM:", mods$sel_lm, "| selected GLM:", mods$sel_glm,
    "| LM on log scale:", lm_log, "\n")

d <- readRDS("data/processed/model_data.rds")
train <- d[d$set == "train", ]

# ---- 2. A typical adult, for every age 20-80 and both sexes -------------------
num_vars <- c("bmi", "income_ratio", "cholesterol", "sleep", "vigorous_days")
cat_vars <- c("race", "education", "smoking", "alcohol", "diabetes")
mode_level <- function(x) names(which.max(table(x)))

grid <- expand.grid(age = 20:80, sex = levels(train$sex))
grid$sex <- factor(grid$sex, levels = levels(train$sex))
profile <- data.frame(variable = character(), value = character())
for (v in num_vars) {
  grid[[v]] <- rep(median(train[[v]]), nrow(grid))
  profile <- rbind(profile, data.frame(variable = v, value = format(median(train[[v]]))))
}
for (v in cat_vars) {
  lev <- mode_level(train[[v]])
  grid[[v]] <- factor(rep(lev, nrow(grid)), levels = levels(train[[v]]))
  profile <- rbind(profile, data.frame(variable = v, value = lev))
}
cat("\nTypical adult used for the effect plots:\n")
print(profile, row.names = FALSE)

# ---- 3. Predictions with 95% confidence bands ---------------------------------
back <- if (lm_log) exp else identity
p_lm <- predict(lm_ext, newdata = grid, interval = "confidence")
lm_df <- data.frame(model = "LM", age = grid$age, sex = grid$sex,
                    fit  = back(p_lm[, "fit"]),
                    low  = back(p_lm[, "lwr"]),
                    high = back(p_lm[, "upr"]))

p_glm <- predict(glm_ext, newdata = grid, type = "link", se.fit = TRUE)
glm_df <- data.frame(model = "GLM", age = grid$age, sex = grid$sex,
                     fit  = plogis(p_glm$fit),
                     low  = plogis(p_glm$fit - 1.96 * p_glm$se.fit),
                     high = plogis(p_glm$fit + 1.96 * p_glm$se.fit))

# ---- 4. Values at 30, 50 and 70, and the change per decade -------------------
at <- function(df, a, s) df$fit[df$age == a & df$sex == s]
summ <- do.call(rbind, lapply(levels(train$sex), function(s) data.frame(
  sex    = s,
  sbp_30 = at(lm_df, 30, s),  sbp_50 = at(lm_df, 50, s),  sbp_70 = at(lm_df, 70, s),
  p_30   = at(glm_df, 30, s), p_50   = at(glm_df, 50, s), p_70   = at(glm_df, 70, s))))
summ$sbp_per_decade <- (summ$sbp_70 - summ$sbp_30) / 4   # mmHg per 10 years, 30 to 70
summ$p_per_decade   <- (summ$p_70   - summ$p_30)   / 4   # probability points per 10 years
cat("\nPredicted values for the typical adult:\n")
print(summ, digits = 3, row.names = FALSE)

# Titles follow the results instead of assuming them
faster <- function(col) {
  f <- summ[[col]][summ$sex == "Female"]; m <- summ[[col]][summ$sex == "Male"]
  if (f > m) "faster for women" else "faster for men"
}

# ---- 5. Figures ------------------------------------------------------------------
pal_sex <- if (exists("PAL_SEX")) PAL_SEX else c(Male = "#009E73", Female = "#CC79A7")
cap <- paste0("NHANES 2017-2018, training rows (n = ", format(nrow(train), big.mark = ","), ").\n",
              "Other predictors at the training median or most common level; 95% confidence band.")

p1 <- ggplot(lm_df, aes(age, fit, colour = sex, fill = sex)) +
  geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = pal_sex) + scale_fill_manual(values = pal_sex) +
  labs(title    = paste("Measured systolic pressure rises with age,", faster("sbp_per_decade")),
       subtitle = "Selected linear model: splines for age and BMI, separate age curve for each sex",
       x = "Age (years)", y = "Systolic pressure (mmHg)",
       colour = NULL, fill = NULL, caption = cap)
save_fig(p1, "fig_lm_age_sex.png", width = 7, height = 4.5)

p2 <- ggplot(glm_df, aes(age, fit, colour = sex, fill = sex)) +
  geom_ribbon(aes(ymin = low, ymax = high), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = pal_sex) + scale_fill_manual(values = pal_sex) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(title    = paste("The probability of a diagnosis rises with age,", faster("p_per_decade")),
       subtitle = "Selected logistic model: splines for age and BMI, separate age curve for each sex",
       x = "Age (years)", y = "Probability of diagnosis",
       colour = NULL, fill = NULL, caption = cap)
save_fig(p2, "fig_glm_age_sex.png", width = 7, height = 4.5)

# ---- 6. Save the numbers for the report ------------------------------------------
write.csv(rbind(lm_df, glm_df), "results/effects_age_sex.csv", row.names = FALSE)
write.csv(summ, "results/effects_age_sex_summary.csv", row.names = FALSE)
write.csv(profile, "results/effects_typical_profile.csv", row.names = FALSE)
cat("\nSaved fig_lm_age_sex.png, fig_glm_age_sex.png and three CSV files in results/\n")