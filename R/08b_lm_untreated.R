# 08b_lm_untreated.R
# Sensitivity check for the linear model:
# is the weak effect of BMI and diabetes on MEASURED pressure due to treatment?
#   1. How many diagnosed adults take blood-pressure medicine (training rows)
#   2. Base linear model on all training rows vs. training rows NOT on medication
# Medication is used ONLY here. It is never a predictor of the diagnosis,
# because taking medicine implies a diagnosis (that would be leakage).
# Run from the project folder:  source("R/08b_lm_untreated.R")

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
library(dplyr)
library(haven)

d <- readRDS("data/processed/model_data.rds")
use_log <- isTRUE(attr(d, "lm_log"))
cat("LM response on the log scale:", use_log, "\n")

# ---- Medication status from the blood-pressure questionnaire ----------------
bpq <- as.data.frame(read_xpt("data/raw/BPQ_J.xpt"))[, c("SEQN", "BPQ020", "BPQ040A", "BPQ050A")]
bpq[] <- lapply(bpq, as.numeric)

# BPQ040A and BPQ050A are asked in a chain, so a blank does NOT mean "treated".
d <- d |>
  left_join(bpq, by = "SEQN") |>
  mutate(bp_med = case_when(BPQ050A == 1 ~ "treated",     # taking prescribed medicine now
                            BPQ020  == 2 ~ "untreated",   # never told
                            BPQ040A == 2 ~ "untreated",   # told, but not advised medicine
                            BPQ050A == 2 ~ "untreated",   # advised, but not taking it now
                            TRUE ~ NA_character_))        # refused / don't know

train <- d[d$set == "train", ]
cat("\nMedication status, training rows:\n")
print(table(train$bp_med, useNA = "ifany"))

# ---- 1. Treatment among the diagnosed ----------------------------------------
treat_summary <- train |>
  filter(hypertension == 1) |>
  group_by(bp_med) |>
  summarise(n = n(),
            mean_sbp = mean(sbp),
            share_sbp_below_130 = mean(sbp < 130),
            .groups = "drop") |>
  mutate(share_of_diagnosed = n / sum(n))

cat("\nDiagnosed adults (training rows) by medication status:\n")
print(as.data.frame(treat_summary), digits = 3)

# ---- 2. Base LM: all training rows vs. untreated training rows ---------------
f_base <- lm_response ~ age + sex + race + education + income_ratio + bmi +
  cholesterol + sleep + vigorous_days + smoking + alcohol + diabetes

untreated <- train[!is.na(train$bp_med) & train$bp_med == "untreated", ]
fits <- list(all_training = lm(f_base, data = train),
             untreated    = lm(f_base, data = untreated))

terms_keep <- c("age", "sexFemale", "bmi", "cholesterol", "diabetesYes")

rows <- lapply(names(fits), function(nm) {
  m  <- fits[[nm]]
  ci <- confint(m)[terms_keep, , drop = FALSE]
  data.frame(sample    = nm,
             n         = nobs(m),
             r_squared = summary(m)$r.squared,
             term      = terms_keep,
             estimate  = unname(coef(m)[terms_keep]),
             ci_low    = unname(ci[, 1]),
             ci_high   = unname(ci[, 2]),
             p_value   = unname(summary(m)$coefficients[terms_keep, 4]))
})
res <- do.call(rbind, rows)

if (use_log) {
  # percentage change in systolic pressure per unit (or vs. the reference level)
  res$pct_change <- 100 * (exp(res$estimate) - 1)
  res$pct_low    <- 100 * (exp(res$ci_low)   - 1)
  res$pct_high   <- 100 * (exp(res$ci_high)  - 1)
}

cat("\nBase linear model, selected terms: all training rows vs. untreated only\n")
show_cols <- intersect(c("sample", "n", "r_squared", "term", "pct_change",
                         "pct_low", "pct_high", "p_value"), names(res))
print(res[, show_cols], digits = 3, row.names = FALSE)

# ---- Save ---------------------------------------------------------------------
write.csv(treat_summary, "results/treatment_among_diagnosed.csv", row.names = FALSE)
write.csv(res, "results/lm_untreated_comparison.csv", row.names = FALSE)
cat("\nSaved results/treatment_among_diagnosed.csv and results/lm_untreated_comparison.csv\n")