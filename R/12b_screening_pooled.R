# 12b_screening_pooled.R
# Screening check on ALL adults: out-of-fold (OOF) predictions for the training
# rows pooled with the test predictions. Every score is out-of-sample: a training
# row is scored by a model fitted without its fold, a test row by the final model.
# This gives about five times more undiagnosed adults with high pressure than the
# test rows alone (results/test_screening.csv stays the strict check).
#
# Run after 12_model_comparison.R from the project folder:
#   source("R/12b_screening_pooled.R")
#
# Caveat for the report: SVM and NN settings were chosen on these OOF predictions,
# which can flatter them slightly. The age rules need no fitting at all.
#
# Questionnaire-only models: the selected GLM and LM refitted WITHOUT the two
# examination/lab predictors (BMI, total cholesterol). They use only what a county
# could collect with a short questionnaire (age, sex, race/ethnicity, education,
# income, sleep, activity, smoking, alcohol, self-reported diabetes). Same formula
# and same folds as the selected models; fitted out of fold for the training rows
# and on all training rows for the test rows.
#
# Outputs
#   results/screening_pooled.csv       found per 100 invited, lift, coverage, for
#                                      10/20/30% invited and SBP >= 130 / 140 mmHg
#   results/screening_pooled_boot.csv  each strategy minus 'Age only', found per
#                                      100 invited (bootstrap 95% CI), 20% invited

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
source("R/functions.R")
suppressPackageStartupMessages(library(splines))

dat   <- load_model_data()
train <- dat$train
test  <- dat$test

# ---- 1. Scores for the training rows (OOF) ---------------------------------------
o_lg  <- read.csv("results/oof_lm_glm.csv")
o_gam <- read.csv("results/oof_gam.csv")
o_svm <- read.csv("results/oof_svm.csv")
o_nn  <- read.csv("results/oof_nn.csv")
stopifnot(identical(o_lg$SEQN, o_gam$SEQN), identical(o_lg$SEQN, o_svm$SEQN),
          identical(o_lg$SEQN, o_nn$SEQN))

tr <- train[match(o_lg$SEQN, train$SEQN), ]
stopifnot(!anyNA(tr$SEQN))

# ---- Questionnaire-only formulas: drop every term that uses BMI or cholesterol ----
lmglm <- readRDS("results/models/lm_glm_models.rds")
back  <- if (isTRUE(lmglm$lm_log)) exp else identity
drop_exam <- function(f) {
  tl   <- attr(terms(f), "term.labels")
  keep <- tl[!grepl("bmi|cholesterol", tl)]
  stopifnot(length(keep) < length(tl))   # something must have been dropped
  reformulate(keep, response = f[[2]], env = globalenv())
}
f_glm_q <- drop_exam(formula(lmglm$glm_ext))
f_lm_q  <- drop_exam(formula(lmglm$lm_ext))
cat("Questionnaire GLM:", deparse(f_glm_q, width.cutoff = 500), "\n")
cat("Questionnaire LM: ", deparse(f_lm_q,  width.cutoff = 500), "\n")

# Age-and-sex baseline, out of fold: fitted without the fold it scores
p_agesex_oof <- p_glmq_oof <- p_lmq_oof <- rep(NA_real_, nrow(tr))
for (k in sort(unique(tr$fold))) {
  d_k <- train[train$fold != k, ]
  i   <- tr$fold == k
  fit <- glm(hypertension ~ age * sex, family = binomial, data = d_k)
  p_agesex_oof[i] <- predict(fit, newdata = tr[i, ], type = "response")
  fq  <- glm(f_glm_q, family = binomial, data = d_k)
  p_glmq_oof[i] <- predict(fq, newdata = tr[i, ], type = "response")
  lq  <- lm(f_lm_q, data = d_k)
  p_lmq_oof[i] <- back(predict(lq, newdata = tr[i, ]))
}

S_train <- data.frame(
  SEQN = o_lg$SEQN, set = "train",
  hypertension = o_lg$hypertension, sbp = o_lg$sbp,
  "GLM base (all linear)"      = o_lg$glm_base_p,
  "GLM (splines + age by sex)" = o_lg$glm_ext_p,
  "GAM"                        = o_gam$p,
  "SVM (radial)"               = o_svm$p,
  "NN (27-3-1)"                = o_nn$p,
  "LM (splines + age by sex)"  = o_lg$lm_ext_pred,
  "GLM, questionnaire only"    = p_glmq_oof,
  "LM, questionnaire only"     = p_lmq_oof,
  "Age only"                   = tr$age,
  "Age and sex"                = p_agesex_oof,
  check.names = FALSE
)

# ---- 2. Scores for the test rows (final models, saved by script 12) -------------
tp <- read.csv("results/test_predictions.csv", check.names = FALSE)
te <- test[match(tp$SEQN, test$SEQN), ]
stopifnot(!anyNA(te$SEQN))
fit_all <- glm(hypertension ~ age * sex, family = binomial, data = train)
fq_all  <- glm(f_glm_q, family = binomial, data = train)
lq_all  <- lm(f_lm_q, data = train)

S_test <- data.frame(
  SEQN = tp$SEQN, set = "test",
  hypertension = tp$hypertension, sbp = tp$sbp,
  "GLM base (all linear)"      = tp[["GLM base (all linear)"]],
  "GLM (splines + age by sex)" = tp[["GLM (splines + age by sex)"]],
  "GAM"                        = tp[["GAM"]],
  "SVM (radial)"               = tp[["SVM (radial)"]],
  "NN (27-3-1)"                = tp[["NN (27-3-1)"]],
  "LM (splines + age by sex)"  = tp[["LM (splines + age by sex)"]],
  "GLM, questionnaire only"    = as.numeric(predict(fq_all, newdata = te, type = "response")),
  "LM, questionnaire only"     = as.numeric(back(predict(lq_all, newdata = te))),
  "Age only"                   = te$age,
  "Age and sex"                = as.numeric(predict(fit_all, newdata = te, type = "response")),
  check.names = FALSE
)

S <- rbind(S_train, S_test)
strategies <- c("GLM base (all linear)", "GLM (splines + age by sex)", "GAM",
                "SVM (radial)", "NN (27-3-1)", "LM (splines + age by sex)",
                "GLM, questionnaire only", "LM, questionnaire only",
                "Age only", "Age and sex")
stopifnot(!anyNA(S[, c("hypertension", "sbp", strategies)]))

und <- S[S$hypertension == 0, ]
cat("Undiagnosed adults:", nrow(und), " (training", sum(und$set == "train"),
    "+ test", sum(und$set == "test"), ")\n")

# ---- 3. Screening table -----------------------------------------------------------
# Expected number found among the top k, with ties broken at random (age is
# top-coded at 80, so many adults share the highest score).
found_at <- function(s, el, k) {
  v     <- sort(s, decreasing = TRUE)[k]
  above <- s > v
  tied  <- s == v
  sum(el[above]) + (k - sum(above)) * mean(el[tied])
}

screen <- do.call(rbind, lapply(strategies, function(m) {
  s <- und[[m]]
  do.call(rbind, lapply(c(0.1, 0.2, 0.3), function(budget) {
    k <- floor(budget * nrow(und))
    do.call(rbind, lapply(c(130, 140), function(cut) {
      el <- und$sbp >= cut
      found <- found_at(s, el, k)
      data.frame(model = m, budget = budget, sbp_cutoff = cut, eligible = nrow(und),
                 invitations = k, elevated_total = sum(el), found = found,
                 expected_random = k * mean(el), lift = found / (k * mean(el)),
                 coverage = found / sum(el),
                 per100 = 100 * found / k, per100_random = 100 * mean(el))
    }))
  }))
}))
write.csv(screen, "results/screening_pooled.csv", row.names = FALSE)
print(subset(screen, budget == 0.2 & sbp_cutoff == 140)[,
      c("model", "found", "per100", "per100_random", "coverage")], digits = 3)

# ---- 4. Bootstrap: each strategy minus 'Age only' (20% invited, 140 mmHg) ----------
# Resample the undiagnosed adults, re-rank, recount. Same resamples for every
# strategy, so the differences are paired.
set.seed(2026)
B   <- 2000
n   <- nrow(und)
k   <- floor(0.2 * n)
el  <- und$sbp >= 140
per100_of <- function(i) sapply(strategies, function(m) 100 * found_at(und[[m]][i], el[i], k) / k)
boot <- t(replicate(B, per100_of(sample.int(n, replace = TRUE))))
obs  <- per100_of(seq_len(n))
d    <- boot - boot[, "Age only"]
boot_tab <- data.frame(model = strategies, reference = "Age only",
                       per100 = obs, diff = obs - obs["Age only"],
                       diff_low = apply(d, 2, quantile, 0.025),
                       diff_high = apply(d, 2, quantile, 0.975), row.names = NULL)
write.csv(boot_tab, "results/screening_pooled_boot.csv", row.names = FALSE)
print(boot_tab, digits = 3)

cat("\nSaved results/screening_pooled.csv and results/screening_pooled_boot.csv\n")


# ---- 5. What a county can do: oldest first among ALL adults -----------------------
# A list of birth dates does not show who is diagnosed. Two ways to use it:
#   (a) invite the oldest adults among everyone (diagnosed adults included);
#   (b) first remove known diagnoses, from health records or by asking "Has a doctor
#       ever told you that you have high blood pressure?". This gives the undiagnosed
#       group analysed above; here we count the contacts needed when asking.
age_all <- S[["Age only"]]
county <- do.call(rbind, lapply(c(0.1, 0.2, 0.3), function(budget) {
  do.call(rbind, lapply(c(130, 140), function(cut) {
    k_all <- floor(budget * nrow(S))
    el    <- S$hypertension == 0 & S$sbp >= cut              # undetected high pressure
    found <- found_at(age_all, el, k_all)
    diag  <- found_at(age_all, S$hypertension == 1, k_all)   # invited, already diagnosed
    k_und <- floor(budget * nrow(und))                       # screening slots in (b)
    ord   <- order(age_all, decreasing = TRUE)
    contacts <- which(cumsum(S$hypertension[ord] == 0) >= k_und)[1]
    data.frame(budget = budget, sbp_cutoff = cut, adults = nrow(S),
               invitations = k_all, found = found, per100 = 100 * found / k_all,
               per100_random = 100 * mean(el), coverage = found / sum(el),
               share_diagnosed = diag / k_all,
               slots = k_und, contacts = contacts, contacts_share = contacts / nrow(S),
               youngest_contacted = age_all[ord][contacts],
               undetected_under65 = mean(age_all[el] < 65),
               undetected_under60 = mean(age_all[el] < 60))
  }))
}))
write.csv(county, "results/screening_county.csv", row.names = FALSE)
print(subset(county, budget == 0.2), digits = 3)


# Record R and package versions for the whole project
writeLines(capture.output(sessionInfo()), "results/session_info.txt")