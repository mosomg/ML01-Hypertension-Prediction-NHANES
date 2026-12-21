# functions.R
# Shared helpers for all models (LM, GLM, GAM, NN, SVM) so that the comparison is fair.
# Usage at the top of every model script:  source("R/functions.R")
# Nothing here reads the test set; test predictions are made only once, in the
# final comparison script.

library(pROC)

# The 12 predictors (decision log rows 4 and 5; waist is not a predictor)
PREDICTORS <- c("age", "sex", "race", "education", "income_ratio", "bmi",
                "cholesterol", "sleep", "vigorous_days", "smoking", "alcohol",
                "diabetes")

# ---- Data --------------------------------------------------------------------
# Returns the frozen model data split into train and test.
#   train has the cross-validation folds 1 to 5 in the column `fold`
#   lm_log tells whether the LM response is log(sbp) (see 07_model_data.R)
load_model_data <- function(path = "data/processed/model_data.rds") {
  stopifnot("Run 07_model_data.R first" = file.exists(path))
  d <- readRDS(path)
  list(
    train  = d[d$set == "train", ],
    test   = d[d$set == "test", ],
    lm_log = isTRUE(attr(d, "lm_log"))
  )
}

# Standardizes the numeric predictors with the TRAINING means and sds
# (results/scaling_values.csv). Used for the neural network and the SVM.
standardize <- function(df, scaling_path = "results/scaling_values.csv") {
  sc <- read.csv(scaling_path)
  for (i in seq_len(nrow(sc))) {
    v <- sc$variable[i]
    df[[v]] <- (df[[v]] - sc$mean[i]) / sc$sd[i]
  }
  df
}

# ---- Classification metrics (y must be 0/1, p a probability) ----------------
auc_value <- function(y, p) {
  as.numeric(pROC::auc(pROC::roc(y, p, levels = c(0, 1), direction = "<",
                                 quiet = TRUE)))
}

log_loss <- function(y, p, eps = 1e-15) {
  p <- pmin(pmax(p, eps), 1 - eps)
  -mean(y * log(p) + (1 - y) * log(1 - p))
}

sens_spec <- function(y, p, threshold = 0.5) {
  pred <- p >= threshold
  c(sensitivity = sum(pred & y == 1) / sum(y == 1),
    specificity = sum(!pred & y == 0) / sum(y == 0))
}

# Threshold that maximizes sensitivity + specificity (Youden). Choose it on
# training/cross-validated predictions only, never on the test set.
youden_threshold <- function(y, p, grid = seq(0.05, 0.95, by = 0.005)) {
  score <- sapply(grid, function(t) sum(sens_spec(y, p, t)) - 1)
  grid[which.max(score)]
}

# One row with all classification metrics
class_metrics <- function(y, p, threshold = 0.5) {
  ss <- sens_spec(y, p, threshold)
  data.frame(
    auc         = auc_value(y, p),
    log_loss    = log_loss(y, p),
    brier       = mean((y - p)^2),
    accuracy    = mean((p >= threshold) == (y == 1)),
    sensitivity = unname(ss["sensitivity"]),
    specificity = unname(ss["specificity"]),
    threshold   = threshold
  )
}

# ---- Regression metrics (for the LM) -----------------------------------------
reg_metrics <- function(obs, pred) {
  data.frame(
    rmse = sqrt(mean((obs - pred)^2)),
    mae  = mean(abs(obs - pred)),
    r2   = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
  )
}

# ---- Cross-validation on the fixed folds -------------------------------------
# train      : the training rows (has the column `fold`)
# fit_fun    : function(df) that fits a model on df and returns it
# predict_fun: function(model, newdata) that returns numeric predictions
#              (probabilities for classifiers, values for the LM)
# Returns the out-of-fold predictions, in the same order as the rows of train.
cv_predict <- function(train, fit_fun, predict_fun) {
  stopifnot("Training rows need a fold" = !anyNA(train$fold))
  oof <- rep(NA_real_, nrow(train))
  for (k in sort(unique(train$fold))) {
    idx <- train$fold == k
    model <- fit_fun(train[!idx, ])
    oof[idx] <- as.numeric(predict_fun(model, train[idx, ]))
  }
  stopifnot(!anyNA(oof))
  oof
}
