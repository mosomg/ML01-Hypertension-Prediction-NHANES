# 09_gam.R
# GAM (generalized additive model) for diagnosed hypertension.
# Decision log row 13: smooth terms for age, BMI, cholesterol and sleep;
# the other predictors stay parametric; vigorous days stay linear.
# Two candidates, compared by 5-fold CV on the fixed folds (training rows only):
#   gam_base    : smooths, no interaction
#   gam_age_sex : the age smooth is fitted separately for men and women
# Rule (as for the GLM): the simplest candidate within 0.001 of the best log loss.
# The test set is not touched.
#
# Run from the project folder:  source("R/09_gam.R")

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
source("R/00_theme.R")
source("R/functions.R")
library(mgcv)
library(dplyr)

dat   <- load_model_data()
train <- dat$train
dir.create("results/models", recursive = TRUE, showWarnings = FALSE)

# ---- Candidates --------------------------------------------------------------
rhs_param <- paste("sex + race + education + income_ratio + vigorous_days",
                   "+ smoking + alcohol + diabetes")
rhs_smooth_rest <- "s(bmi, bs = 'cs') + s(cholesterol, bs = 'cs') + s(sleep, bs = 'cs', k = 8)"
candidates <- list(
  gam_base    = paste("s(age, bs = 'cs') +", rhs_smooth_rest, "+", rhs_param),
  gam_age_sex = paste("s(age, bs = 'cs', by = sex) +", rhs_smooth_rest, "+", rhs_param)
)

# ---- 5-fold cross-validation -------------------------------------------------
cat("\n=== GAM: 5-fold cross-validation of the candidates ===\n")
gam_oof  <- list()
cv_rows  <- list()
for (nm in names(candidates)) {
  f <- as.formula(paste("hypertension ~", candidates[[nm]]))
  oof <- cv_predict(
    train,
    fit_fun     = function(df) gam(f, family = binomial, data = df, method = "REML"),
    predict_fun = function(m, nd) predict(m, newdata = nd, type = "response")
  )
  gam_oof[[nm]] <- oof
  thr <- youden_threshold(train$hypertension, oof)
  cv_rows[[nm]] <- cbind(model = nm, class_metrics(train$hypertension, oof, thr))
}
gam_cv <- do.call(rbind, cv_rows)
rownames(gam_cv) <- NULL
print(gam_cv, digits = 4)
write.csv(gam_cv, "results/cv_gam.csv", row.names = FALSE)

# For comparison: the logistic models from script 08
if (file.exists("results/cv_glm_models.csv")) {
  glm_cv <- read.csv("results/cv_glm_models.csv")
  cat("\nFor comparison, the GLMs (same folds):\n")
  print(glm_cv[glm_cv$model %in% c("base", "ext_age_sex"),
               c("model", "auc", "log_loss", "brier")], digits = 4)
}

best <- min(gam_cv$log_loss)
sel  <- gam_cv$model[which(gam_cv$log_loss <= best + 0.001)[1]]
cat("\nGAM keeps:", sel, "\n")

# ---- Final fit on all training rows ------------------------------------------
f_sel   <- as.formula(paste("hypertension ~", candidates[[sel]]))
gam_fit <- gam(f_sel, family = binomial, data = train, method = "REML")
saveRDS(list(gam = gam_fit, selected = sel), "results/models/gam.rds")

cat("\n=== GAM summary ===\n")
print(summary(gam_fit))

# Is the basis size large enough? (k-index near or above 1 and a large p-value are good)
set.seed(2026)
cat("\n=== Basis dimension check ===\n")
print(k.check(gam_fit))

# Tables for the report
sm <- as.data.frame(summary(gam_fit)$s.table)
sm$term <- rownames(sm)
write.csv(sm[, c("term", setdiff(names(sm), "term"))],
          "results/gam_smooth_terms.csv", row.names = FALSE)

pt <- summary(gam_fit)$p.table
gam_par <- data.frame(
  term       = rownames(pt),
  log_odds   = pt[, 1],
  odds_ratio = exp(pt[, 1]),
  or_low     = exp(pt[, 1] - 1.96 * pt[, 2]),
  or_high    = exp(pt[, 1] + 1.96 * pt[, 2]),
  p_value    = pt[, 4]
)
write.csv(gam_par, "results/gam_parametric_terms.csv", row.names = FALSE)

# Out-of-fold predictions of the chosen candidate, for the final comparison
write.csv(data.frame(SEQN = train$SEQN, fold = train$fold,
                     hypertension = train$hypertension, p = gam_oof[[sel]]),
          "results/oof_gam.csv", row.names = FALSE)

# ---- Figure: estimated smooth effects ----------------------------------------
# plot.gam returns, for every smooth, the curve (fit) and the 95% limits (ll, ul;
# se.mult = 1.96). We use ll/ul directly so the band is correct by construction.
pdf(NULL)   # draw into a null device; we only want the plot data
pl <- plot(gam_fit, pages = 1, seWithMean = TRUE)
invisible(dev.off())

smooth_df <- bind_rows(lapply(pl, function(s) {
  if (is.null(s$fit) || !is.numeric(s$x) || is.null(s$ul)) return(NULL)
  data.frame(term = gsub(",[0-9.]+\\)", ")", s$ylab), x = s$x,
             fit = as.numeric(s$fit),
             lower = as.numeric(s$ll), upper = as.numeric(s$ul),
             stringsAsFactors = FALSE)
}))
labels <- c("s(age):sexMale" = "Age (years), men",
            "s(age):sexFemale" = "Age (years), women",
            "s(age)" = "Age (years)", "s(bmi)" = "BMI (kg/m2)",
            "s(cholesterol)" = "Total cholesterol (mg/dL)",
            "s(sleep)" = "Sleep (hours)")
smooth_df$label <- ifelse(smooth_df$term %in% names(labels),
                          labels[smooth_df$term], smooth_df$term)
smooth_df$label <- factor(smooth_df$label, levels = unique(smooth_df$label))

p_gam <- ggplot(smooth_df, aes(x, fit)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lower, ymax = upper),
              fill = PAL_MODELS[["GAM"]], alpha = 0.2) +
  geom_line(colour = PAL_MODELS[["GAM"]], linewidth = 1.1) +
  facet_wrap(~ label, scales = "free_x") +
  labs(
    title    = "Age and BMI shape the risk; cholesterol and sleep add nothing",
    subtitle = "Effect on the log odds of diagnosed hypertension; the other variables are held fixed",
    x = NULL, y = "Effect on the log odds (centred)",
    caption = paste0("NHANES 2017-2018, training rows (n = ",
                     format(nrow(train), big.mark = ","),
                     "). Shaded band: approximate 95% confidence band.")
  )
save_fig(p_gam, "fig_gam_smooths.png", width = 9, height = 6)

cat("\nDone. Saved: results/cv_gam.csv, gam_smooth_terms.csv,",
    "gam_parametric_terms.csv, oof_gam.csv, results/models/gam.rds,",
    "results/figures/report/fig_gam_smooths.png\n")