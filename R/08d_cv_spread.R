# 08d_cv_spread.R
# How much do the cross-validated scores vary from fold to fold, and are the
# differences between models larger than that variation?
# Uses only out-of-fold predictions already saved by 08_lm_glm.R and 09_gam.R:
# fold k's predictions come from a model that never saw fold k, so the per-fold
# scores need no refitting.
# Paired comparison: every model is scored on the SAME five folds, so we look at
# the difference fold by fold (some folds are harder for every model).
# Note: with only 5 folds, and folds that share training data, the intervals
# below are rough; they show the size of the noise, not exact significance.
# Run from the project folder:  source("R/08d_cv_spread.R")

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
source("R/functions.R")

lm_o  <- read.csv("results/oof_lm_candidates.csv")
glm_o <- read.csv("results/oof_glm_candidates.csv")
gam_o <- read.csv("results/oof_gam.csv")
sel   <- readRDS("results/models/lm_glm_models.rds")[c("sel_lm", "sel_glm")]
folds <- sort(unique(lm_o$fold))
tq    <- qt(0.975, df = length(folds) - 1)   # for a rough 95% interval over 5 folds

rmse_f <- function(o, col) sapply(folds, function(k) {
  i <- o$fold == k; sqrt(mean((o$lm_response[i] - o[[col]][i])^2)) })
ll_f   <- function(y, p, fold) sapply(folds, function(k) {
  i <- fold == k; log_loss(y[i], p[i]) })
auc_f  <- function(y, p, fold) sapply(folds, function(k) {
  i <- fold == k; auc_value(y[i], p[i]) })

# score and ref_score are per-fold values; lower is better for RMSE and log loss.
# folds_ref_better = number of folds in which the REFERENCE model is better.
paired <- function(model, score, ref_score, lower_better = TRUE) {
  d <- score - ref_score
  data.frame(model = model,
             fold_sd = sd(score),
             diff_mean = mean(d),
             diff_low  = mean(d) - tq * sd(d) / sqrt(length(d)),
             diff_high = mean(d) + tq * sd(d) / sqrt(length(d)),
             folds_ref_better = sum(if (lower_better) d > 0 else d < 0))
}

# ---- 1. LM candidates vs. the selected LM (RMSE, log scale) -------------------
lm_models <- setdiff(names(lm_o), c("SEQN", "fold", "lm_response"))
ref_lm <- rmse_f(lm_o, sel$sel_lm)
lm_pair <- do.call(rbind, lapply(lm_models, function(m) paired(m, rmse_f(lm_o, m), ref_lm)))
cat("\n=== LM: RMSE (log scale) per fold, paired with", sel$sel_lm, "===\n")
cat("diff > 0 means worse than the selected model; folds_ref_better = folds (of 5) where the selected model wins\n")
print(lm_pair, digits = 3, row.names = FALSE)

# ---- 2. GLM candidates vs. the selected GLM (log loss) -------------------------
glm_models <- setdiff(names(glm_o), c("SEQN", "fold", "hypertension"))
ref_glm <- ll_f(glm_o$hypertension, glm_o[[sel$sel_glm]], glm_o$fold)
glm_pair <- do.call(rbind, lapply(glm_models, function(m)
  paired(m, ll_f(glm_o$hypertension, glm_o[[m]], glm_o$fold), ref_glm)))
cat("\n=== GLM: log loss per fold, paired with", sel$sel_glm, "===\n")
cat("diff > 0 means worse than the selected model; folds_ref_better = folds (of 5) where the selected model wins\n")
print(glm_pair, digits = 3, row.names = FALSE)

# ---- 3. Selected GAM vs. selected GLM (same rows, matched by SEQN) -------------
m <- merge(gam_o[, c("SEQN", "fold", "hypertension", "p")],
           glm_o[, c("SEQN", sel$sel_glm)], by = "SEQN")
stopifnot("GAM and GLM rows do not match" = nrow(m) == nrow(glm_o))
ll_gam  <- ll_f(m$hypertension, m$p, m$fold)
ll_glm  <- ll_f(m$hypertension, m[[sel$sel_glm]], m$fold)
auc_gam <- auc_f(m$hypertension, m$p, m$fold)
auc_glm <- auc_f(m$hypertension, m[[sel$sel_glm]], m$fold)
gam_vs_glm <- rbind(
  cbind(metric = "log_loss", paired("GAM vs GLM", ll_gam,  ll_glm,  lower_better = TRUE)),
  cbind(metric = "auc",      paired("GAM vs GLM", auc_gam, auc_glm, lower_better = FALSE)))
# Count the folds where the GAM (not the reference GLM) is better
gam_vs_glm$folds_gam_better <- c(sum(ll_gam < ll_glm), sum(auc_gam > auc_glm))
gam_vs_glm$folds_ref_better <- NULL
cat("\n=== Selected GAM vs. selected GLM, per fold ===\n")
cat("log_loss: diff < 0 means the GAM is better; auc: diff > 0 means the GAM is better\n")
print(gam_vs_glm, digits = 3, row.names = FALSE)

cat("\nPer-fold log loss  GLM:", round(ll_glm, 4), "\n")
cat("Per-fold log loss  GAM:", round(ll_gam, 4), "\n")

# ---- Save ----------------------------------------------------------------------
write.csv(lm_pair,    "results/cv_lm_paired.csv",        row.names = FALSE)
write.csv(glm_pair,   "results/cv_glm_paired.csv",       row.names = FALSE)
write.csv(gam_vs_glm, "results/cv_gam_vs_glm_paired.csv", row.names = FALSE)
cat("\nSaved results/cv_lm_paired.csv, cv_glm_paired.csv and cv_gam_vs_glm_paired.csv\n")