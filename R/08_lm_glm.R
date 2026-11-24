# 08_lm_glm.R
# Workstream A: linear model (on log systolic pressure) and binomial GLM.
# Everything here uses TRAINING rows only; the test set is not touched.
#
# Models (decision log rows 13 to 15, 18, 19, 24 to 27):
#   LM : base (all predictors linear) and extended (splines + interactions kept only if CV improves)
#   GLM: base (all predictors linear) and extended (same terms as the extended LM)
# Interactions tested: age x sex, age x diabetes, bmi x age (and all three together).
# Selection rule: the simplest candidate whose CV score is within a small margin
# of the best one (refined after the first run, see decision log row 26).
#
# Run from the project folder:  source("R/08_lm_glm.R")

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
source("R/functions.R")
library(splines)

dat   <- load_model_data()
train <- dat$train
back  <- if (dat$lm_log) exp else identity   # back to mmHg for the LM
dir.create("results/models", recursive = TRUE, showWarnings = FALSE)

# ---- Model terms -------------------------------------------------------------
rhs_linear <- paste(PREDICTORS, collapse = " + ")
rhs_spline <- paste("ns(age, 3) + ns(bmi, 3) + sex + race + education + income_ratio",
                    "+ cholesterol + sleep + vigorous_days + smoking + alcohol + diabetes")
# Listed from simplest to most complex; the order matters for pick_extended()
interactions <- list(
  none         = "",
  age_sex      = " + ns(age, 3):sex",
  age_diabetes = " + ns(age, 3):diabetes",
  bmi_age      = " + bmi:age",
  all_three    = " + ns(age, 3):sex + ns(age, 3):diabetes + bmi:age"
)
candidates <- c(
  list(base = rhs_linear),
  setNames(lapply(interactions, function(s) paste0(rhs_spline, s)),
           paste0("ext_", names(interactions)))
)

# Picks the first (= simplest) extended candidate whose score is within `margin`
# of the best score (lower is better). If "ext_none" is within the margin,
# the extended model has no interactions.
pick_extended <- function(values, margin) {
  ext <- values[grepl("^ext_", names(values))]
  names(ext)[which(ext <= min(ext) + margin)[1]]
}

# ============================================================================
# LINEAR MODEL (response: lm_response = log(sbp) or sbp, see 07_model_data.R)
# ============================================================================
cat("\n=== LM: 5-fold cross-validation of the candidates ===\n")
lm_oof <- list()
lm_rows <- list()
for (nm in names(candidates)) {
  f <- as.formula(paste("lm_response ~", candidates[[nm]]))
  oof <- cv_predict(train,
                    fit_fun     = function(df) lm(f, data = df),
                    predict_fun = function(m, nd) predict(m, newdata = nd))
  lm_oof[[nm]] <- oof
  lm_rows[[nm]] <- cbind(
    model = nm,
    reg_metrics(train$lm_response, oof),
    rmse_mmHg = sqrt(mean((train$sbp - back(oof))^2))
  )
}
lm_cv <- do.call(rbind, lm_rows)
rownames(lm_cv) <- NULL
print(lm_cv, digits = 4)
write.csv(lm_cv, "results/cv_lm_models.csv", row.names = FALSE)

sel_lm <- pick_extended(setNames(lm_cv$rmse, lm_cv$model), margin = 0.0005)
cat("\nExtended LM keeps:", sel_lm, "\n")

# ============================================================================
# BINOMIAL GLM (response: hypertension 0/1)
# ============================================================================
cat("\n=== GLM: 5-fold cross-validation of the candidates ===\n")
glm_oof <- list()
glm_rows <- list()
for (nm in names(candidates)) {
  f <- as.formula(paste("hypertension ~", candidates[[nm]]))
  oof <- cv_predict(train,
                    fit_fun     = function(df) glm(f, family = binomial, data = df),
                    predict_fun = function(m, nd) predict(m, newdata = nd, type = "response"))
  glm_oof[[nm]] <- oof
  thr <- youden_threshold(train$hypertension, oof)
  glm_rows[[nm]] <- cbind(model = nm, class_metrics(train$hypertension, oof, thr))
}
glm_cv <- do.call(rbind, glm_rows)
rownames(glm_cv) <- NULL
print(glm_cv, digits = 4)
write.csv(glm_cv, "results/cv_glm_models.csv", row.names = FALSE)

sel_glm <- pick_extended(setNames(glm_cv$log_loss, glm_cv$model), margin = 0.001)
cat("\nExtended GLM keeps:", sel_glm, "\n")

# ============================================================================
# FINAL FITS on all training rows
# ============================================================================
f_lm_base  <- as.formula(paste("lm_response ~", candidates$base))
f_lm_ext   <- as.formula(paste("lm_response ~", candidates[[sel_lm]]))
f_glm_base <- as.formula(paste("hypertension ~", candidates$base))
f_glm_ext  <- as.formula(paste("hypertension ~", candidates[[sel_glm]]))

lm_base_fit  <- lm(f_lm_base, data = train)
lm_ext_fit   <- lm(f_lm_ext, data = train)
glm_base_fit <- glm(f_glm_base, family = binomial, data = train)
glm_ext_fit  <- glm(f_glm_ext, family = binomial, data = train)

saveRDS(list(lm_base = lm_base_fit, lm_ext = lm_ext_fit,
             glm_base = glm_base_fit, glm_ext = glm_ext_fit,
             sel_lm = sel_lm, sel_glm = sel_glm, lm_log = dat$lm_log),
        "results/models/lm_glm_models.rds")

# ---- Coefficients of the base models (readable effects) ----------------------
co_lm <- summary(lm_base_fit)$coefficients
ci_lm <- confint(lm_base_fit)
pct <- if (dat$lm_log) 100 * (exp(co_lm[, 1]) - 1) else rep(NA_real_, nrow(co_lm))
pct[rownames(co_lm) == "(Intercept)"] <- NA   # not interpretable
lm_coef <- data.frame(
  term = rownames(co_lm),
  estimate = co_lm[, 1],
  ci_low = ci_lm[, 1], ci_high = ci_lm[, 2],
  p_value = co_lm[, 4],
  pct_change = pct
)
write.csv(lm_coef, "results/coef_lm_base.csv", row.names = FALSE)
cat("\n=== LM base: coefficients (pct_change = % change in systolic pressure) ===\n")
print(lm_coef, digits = 3, row.names = FALSE)

co_glm <- summary(glm_base_fit)$coefficients
ci_glm <- confint.default(glm_base_fit)
glm_coef <- data.frame(
  term = rownames(co_glm),
  log_odds = co_glm[, 1],
  odds_ratio = exp(co_glm[, 1]),
  or_low = exp(ci_glm[, 1]), or_high = exp(ci_glm[, 2]),
  p_value = co_glm[, 4]
)
write.csv(glm_coef, "results/coef_glm_base.csv", row.names = FALSE)
cat("\n=== GLM base: odds ratios with 95% confidence intervals ===\n")
print(glm_coef, digits = 3, row.names = FALSE)

# ---- Influential points of the base LM (decision log row 12: outliers are kept) ----
cd <- cooks.distance(lm_base_fit)
infl <- data.frame(
  n_train = nrow(train),
  cutoff_4_over_n = 4 / nrow(train),
  n_above_cutoff = sum(cd > 4 / nrow(train)),
  max_cooks_distance = max(cd)
)
write.csv(infl, "results/lm_influence.csv", row.names = FALSE)
cat("\n=== Influence (Cook's distance) of the base LM ===\n")
print(infl, digits = 3)

# ---- Out-of-fold predictions of the chosen models, for the final comparison ----
oof_out <- data.frame(
  SEQN = train$SEQN, fold = train$fold, hypertension = train$hypertension,
  sbp = train$sbp,
  lm_base_pred = back(lm_oof[["base"]]),
  lm_ext_pred  = back(lm_oof[[sel_lm]]),
  glm_base_p   = glm_oof[["base"]],
  glm_ext_p    = glm_oof[[sel_glm]]
)
write.csv(oof_out, "results/oof_lm_glm.csv", row.names = FALSE)

# ---- Out-of-fold predictions of ALL candidates (fold-to-fold spread, 08d) ----
# LM predictions stay on the scale of lm_response (log scale if lm_log).
lm_all  <- data.frame(SEQN = train$SEQN, fold = train$fold,
                      lm_response = train$lm_response, lm_oof)
glm_all <- data.frame(SEQN = train$SEQN, fold = train$fold,
                      hypertension = train$hypertension, glm_oof)
write.csv(lm_all,  "results/oof_lm_candidates.csv",  row.names = FALSE)
write.csv(glm_all, "results/oof_glm_candidates.csv", row.names = FALSE)

cat("\nDone. Saved: results/cv_lm_models.csv, cv_glm_models.csv, coef_lm_base.csv,",
    "coef_glm_base.csv, lm_influence.csv, oof_lm_glm.csv, oof_lm_candidates.csv,",
    "oof_glm_candidates.csv, results/models/lm_glm_models.rds\n")
