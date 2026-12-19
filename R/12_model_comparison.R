# 12_model_comparison.R
# Final comparison of all models on the held-out TEST rows (used once, here only).
# Run after 08 to 11 from the project folder:  source("R/12_model_comparison.R")
#
# Nothing is refitted or tuned here. Every model is the one saved by its own
# script, and every classification threshold is the one chosen on the
# out-of-fold (OOF) training predictions. The only new fit is the simple
# age-and-sex screening baseline (section 7), fitted on the training rows.
#
# Outputs
#   results/test_classifiers.csv       AUC (95% CI), log loss, Brier, sens/spec at the OOF threshold
#   results/test_lm.csv                LM on measured SBP: RMSE / MAE in mmHg, R-squared
#   results/test_paired_bootstrap.csv  difference of each model vs the reference (bootstrap 95% CI)
#   results/test_screening.csv         screening yield among undiagnosed test adults
#                                      (incl. found per 100 invited and the random baseline)
#   results/test_predictions.csv       all test predictions (for the report)
#   results/figures/report/fig_test_roc.png
#   results/figures/report/fig_test_calibration.png
#   results/figures/report/fig_test_screening.png
#
# Smoke test without looking at the test rows:  Sys.setenv(SMOKE_TEST = "1")
# (uses training fold 1 as a fake test set; the numbers are meaningless,
#  it only checks that the code runs). Unset it for the real run.
  
stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
source("R/functions.R")
source("R/00_theme.R")
suppressPackageStartupMessages({
  library(splines); library(mgcv); library(e1071); library(nnet); library(pROC)
})
  
smoke <- identical(Sys.getenv("SMOKE_TEST"), "1")
dat   <- load_model_data()
train <- dat$train
test  <- if (smoke) train[train$fold == 1, ] else dat$test
if (smoke) {
  test$fold <- NA_integer_   # make the fake test rows look like real test rows
  message("SMOKE TEST: fold 1 of the training rows is used as a fake test set.")
}
stopifnot("Test rows must not contain missing predictors" =
            !anyNA(test[, c(PREDICTORS, "hypertension", "sbp")]))
out <- function(name) file.path("results", if (smoke) paste0("smoke_", name) else name)
  
y   <- test$hypertension
REF <- "GLM (splines + age by sex)"   # reference model for the paired comparison
  
# ---- 1. Load the saved models ------------------------------------------------
lmglm <- readRDS("results/models/lm_glm_models.rds")
gamm  <- readRDS("results/models/gam.rds")$gam
svm   <- readRDS("results/models/svm.rds")
nn    <- readRDS("results/models/nn.rds")
back  <- if (isTRUE(lmglm$lm_log)) exp else identity
  
# OOF thresholds (chosen on training predictions only)
thr <- c(
  "Prevalence only"            = mean(train$hypertension),
  "GLM base (all linear)"      = read.csv("results/cv_glm_models.csv")$threshold[1],
  "GLM (splines + age by sex)" = with(read.csv("results/cv_glm_models.csv"),
                                      threshold[model == lmglm$sel_glm]),
  "GAM"                        = with(read.csv("results/cv_gam.csv"),
                                      threshold[model == readRDS("results/models/gam.rds")$selected]),
  "SVM (radial)"               = readRDS("results/models/svm_threshold.rds"),
  "NN (27-3-1)"                = readRDS("results/models/nn_threshold.rds")
)
  
# ---- 2. Test predictions -----------------------------------------------------
# predict.svm() runs na.omit() on the WHOLE data frame before it picks the
# predictors. Test rows have fold = NA by design, so pass the predictors only,
# otherwise every test row is dropped.
predict_svm <- function(model, newdata) {
  pr <- predict(model, newdata = newdata[, PREDICTORS, drop = FALSE], probability = TRUE)
  p  <- as.numeric(attr(pr, "probabilities")[, "Yes"])
  stopifnot(length(p) == nrow(newdata))
  p
}
P <- data.frame(
  "Prevalence only"            = rep(mean(train$hypertension), nrow(test)),
  "GLM base (all linear)"      = predict(lmglm$glm_base, test, type = "response"),
  "GLM (splines + age by sex)" = predict(lmglm$glm_ext,  test, type = "response"),
  "GAM"                        = as.numeric(predict(gamm, test, type = "response")),
  "SVM (radial)"               = predict_svm(svm, test),
  "NN (27-3-1)"                = nn$predict(nn, test),
  check.names = FALSE
)
stopifnot(all(names(P) == names(thr)), !anyNA(P), all(P >= 0 & P <= 1))
  
sbp_hat <- data.frame(
  "Training mean"             = rep(mean(train$sbp), nrow(test)),
  "LM base (all linear)"      = back(predict(lmglm$lm_base, test)),
  "LM (splines + age by sex)" = back(predict(lmglm$lm_ext, test)),
  check.names = FALSE
)
  
write.csv(data.frame(SEQN = test$SEQN, hypertension = y, sbp = test$sbp,
                     P, sbp_hat, check.names = FALSE),
          out("test_predictions.csv"), row.names = FALSE)
  
# ---- 3. Classifier metrics on the test rows -----------------------------------
cls <- do.call(rbind, lapply(names(P), function(m) {
  p  <- P[[m]]
  cm <- class_metrics(y, p, threshold = thr[[m]])
  ci <- if (sd(p) > 0) as.numeric(ci.auc(roc(y, p, levels = c(0, 1), direction = "<",
                                             quiet = TRUE), method = "delong"))
        else c(0.5, 0.5, 0.5)
  data.frame(model = m, auc = cm$auc, auc_low = ci[1], auc_high = ci[3],
             log_loss = cm$log_loss, brier = cm$brier,
             threshold = cm$threshold, sensitivity = cm$sensitivity,
             specificity = cm$specificity, accuracy = cm$accuracy,
             mean_predicted = mean(p), observed = mean(y))
}))
  
# OOF values next to the test values: a big drop would signal overfitting to the folds
oof_ll <- c("Prevalence only" = NA,
            "GLM base (all linear)"      = read.csv("results/cv_glm_models.csv")$log_loss[1],
            "GLM (splines + age by sex)" = with(read.csv("results/cv_glm_models.csv"),
                                                log_loss[model == lmglm$sel_glm]),
            "GAM"          = min(read.csv("results/cv_gam.csv")$log_loss),
            "SVM (radial)" = read.csv("results/cv_svm_selected.csv")$log_loss,
            "NN (27-3-1)"  = read.csv("results/nn_selected.csv")$log_loss)
cls$oof_log_loss <- unname(oof_ll[cls$model])
write.csv(cls, out("test_classifiers.csv"), row.names = FALSE)
print(cls[, c("model", "auc", "auc_low", "auc_high", "log_loss", "brier",
              "sensitivity", "specificity", "oof_log_loss")], digits = 3)
  
# ---- 4. Linear model on measured SBP -----------------------------------------
lm_tab <- do.call(rbind, lapply(names(sbp_hat), function(m) {
  r <- reg_metrics(test$sbp, sbp_hat[[m]])
  data.frame(model = m, rmse_mmHg = r$rmse, mae_mmHg = r$mae, r2 = r$r2)
}))
write.csv(lm_tab, out("test_lm.csv"), row.names = FALSE)
print(lm_tab, digits = 3)
  
# ---- 5. Paired bootstrap: each model minus the reference -----------------------
# Same resampled rows for every model, so the difference is paired.
set.seed(2026)
B   <- 2000
idx <- replicate(B, sample.int(nrow(test), replace = TRUE))
boot_diff <- function(metric, a, b) {
  apply(idx, 2, function(i) metric(y[i], P[[a]][i]) - metric(y[i], P[[b]][i]))
}
auc_fast <- function(yy, pp) {           # Mann-Whitney AUC, fast enough for the bootstrap
  r <- rank(pp); n1 <- sum(yy == 1); n0 <- length(yy) - n1
  (sum(r[yy == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
pair <- do.call(rbind, lapply(setdiff(names(P), c(REF, "Prevalence only")), function(m) {
  d_ll  <- boot_diff(log_loss, m, REF)
  d_auc <- boot_diff(auc_fast, m, REF)
  data.frame(model = m, reference = REF,
             log_loss_diff = log_loss(y, P[[m]]) - log_loss(y, P[[REF]]),
             log_loss_low = quantile(d_ll, .025), log_loss_high = quantile(d_ll, .975),
             auc_diff = auc_fast(y, P[[m]]) - auc_fast(y, P[[REF]]),
             auc_low = quantile(d_auc, .025), auc_high = quantile(d_auc, .975),
             row.names = NULL)
}))
write.csv(pair, out("test_paired_bootstrap.csv"), row.names = FALSE)
print(pair, digits = 4)   # 4 digits: shows whether an interval really includes zero
  
# ---- 6. Figures: ROC and calibration -----------------------------------------
model_col <- c("GLM base (all linear)" = "#56B4E9", "GLM (splines + age by sex)" = "#0072B2",
               "GAM" = "#009E73", "SVM (radial)" = "#E69F00", "NN (27-3-1)" = "#CC79A7")
roc_df <- do.call(rbind, lapply(names(model_col), function(m) {
  r <- roc(y, P[[m]], levels = c(0, 1), direction = "<", quiet = TRUE)
  data.frame(model = m, fpr = 1 - r$specificities, tpr = r$sensitivities)
}))
p_roc <- ggplot(roc_df, aes(fpr, tpr, colour = model)) +
  geom_abline(linetype = 2, colour = "grey60") +
  geom_step(linewidth = 0.7) +
  scale_colour_manual(values = model_col) +
  coord_equal() +
  labs(title = "The five classifiers are almost indistinguishable on the test rows",
       x = "False-positive rate (1 - specificity)", y = "Sensitivity", colour = NULL,
       caption = sprintf("Test rows, n = %d.", nrow(test))) +
  guides(colour = guide_legend(nrow = 2))
if (!smoke) save_fig(p_roc, "fig_test_roc.png", width = 6.5, height = 6)
  
cal_df <- do.call(rbind, lapply(names(model_col), function(m) {
  b <- cut(P[[m]], breaks = quantile(P[[m]], 0:5 / 5), include.lowest = TRUE)  # quintiles
  data.frame(model = m,
             predicted = tapply(P[[m]], b, mean),
             observed  = tapply(y, b, mean),
             n         = as.numeric(table(b)))
}))
p_cal <- ggplot(cal_df, aes(predicted, observed, colour = model)) +
  geom_abline(linetype = 2, colour = "grey60") +
  geom_line() + geom_point(size = 2) +
  scale_colour_manual(values = model_col) +
  scale_x_continuous(limits = c(0, 1), labels = scales::percent) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  coord_equal() +
  labs(title = "Calibration on the test rows",
       subtitle = "Each point is one fifth of the test rows, ordered by predicted probability",
       x = "Mean predicted probability", y = "Observed share diagnosed", colour = NULL) +
  guides(colour = guide_legend(nrow = 2))
if (!smoke) save_fig(p_cal, "fig_test_calibration.png", width = 6.5, height = 6)
  
# ---- 7. Screening: who to invite among UNDIAGNOSED test adults ----------------
# Same logic as in 10_SVM.R / 11_NN.R, now on the test rows and for all models.
# The LM is included with its predicted SBP as the score: it predicts the
# screening target (measured pressure) directly, the classifiers only indirectly.
# Two simple rules serve as baselines: the oldest first ('Age only') and a
# logistic model with age and sex only ('Age and sex'), fitted on training rows.
und <- y == 0
  
fit_agesex <- glm(hypertension ~ age * sex, family = binomial, data = train)
  
# Expected number of elevated adults among the top k scores, with ties broken
# at random. Needed because age is top-coded at 80, so many adults share the
# highest score and a plain order() would pick among them by row order.
found_at <- function(s, el, k) {
  v     <- sort(s, decreasing = TRUE)[k]
  above <- s > v
  tied  <- s == v
  sum(el[above]) + (k - sum(above)) * mean(el[tied])
}
  
scores <- c(as.list(P[und, names(model_col)]),
            list("LM (splines + age by sex)" = sbp_hat[und, "LM (splines + age by sex)"]),
            list("Age only" = test$age[und]),
            list("Age and sex" = as.numeric(predict(fit_agesex, test[und, ], type = "response"))))
screen <- do.call(rbind, lapply(names(scores), function(m) {
  s <- scores[[m]]; sbp <- test$sbp[und]
  do.call(rbind, lapply(c(0.1, 0.2, 0.3), function(budget) {
    k <- floor(budget * length(s))
    do.call(rbind, lapply(c(130, 140), function(cut) {
      el <- sbp >= cut
      found <- found_at(s, el, k)
      data.frame(model = m, budget = budget, sbp_cutoff = cut, eligible = length(s),
                 invitations = k, elevated_total = sum(el), found = found,
                 expected_random = k * mean(el), lift = found / (k * mean(el)),
                 coverage = found / sum(el),
                 per100 = 100 * found / k, per100_random = 100 * mean(el))
    }))
  }))
}))
write.csv(screen, out("test_screening.csv"), row.names = FALSE)
print(subset(screen, budget == 0.2 & sbp_cutoff == 140), digits = 3)
  
p_scr <- ggplot(subset(screen, sbp_cutoff == 140),
                aes(budget, lift, colour = model)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey60") +
  geom_line() + geom_point(size = 2) +
  scale_colour_manual(values = c(model_col, "LM (splines + age by sex)" = "#999999",
                                 "Age only" = "black", "Age and sex" = "#666666")) +
  scale_x_continuous(labels = scales::percent, breaks = c(.1, .2, .3)) +
  labs(title = "Screening lift among undiagnosed adults (test rows, SBP >= 140 mmHg)",
       subtitle = "Lift 1 = random invitations; 'Age only' invites the oldest first",
       x = "Share of undiagnosed adults invited", y = "Lift over random", colour = NULL) +
  guides(colour = guide_legend(nrow = 3))
if (!smoke) save_fig(p_scr, "fig_test_screening.png", width = 7, height = 4.8)
  
cat("\nModel comparison complete.", if (smoke) "(SMOKE TEST: do not report these numbers)" else "", "\n")
 
