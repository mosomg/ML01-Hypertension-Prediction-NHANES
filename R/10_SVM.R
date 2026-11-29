# 10_SVM

source("R/functions.R")
library(e1071)

# Load Data
data <- load_model_data()
data.train <- data$train

# check dimensions
dim(data.train)

# checking the class distribution
table(data.train$hypertension_f)

# definiing the prediction target and predictors
# using PREDICTORS to ensure that the SVM has the smae predictors as the other models

f_svm <- reformulate( PREDICTORS, response = "hypertension_f")

print(f_svm)

# training a simple SVM using a standard linear kernel 

svm_simple <- svm( formula = 
                    f_svm, 
                    data = data.train,
                    kernel = "linear",
                    cost = 1,
                    scale = TRUE,
                    probability = TRUE
)

print(svm_simple)

# the most important parameter is "cost" ; cost = 1 is a baseline to determine which is the best setting 

# ------ COMPARING DIFFERENT KERNELS AND COST VALUES ----------------------------------
# linear SVM: uses linear decision boundary 
# radial SVM: can capture nonlinear realtionships between predictos and hypertension

# Candidate models

grid <- rbind(
              expand.grid(
                kernel = "linear",
                cost = c(0.1, 1,10),
                gamma = NA_real_
),
              expand.grid(
                kernel = "radial",
                cost = c(0.1,1,10),
                gamma = c(0.01,0.1, 1)
  )
)

print(grid)

# --------- CROSS-VALIDATION ------------------------------------------------------------

# Extract probability of hypertension = Yes

predict_svm <- function(model, newdata) {

  pred <- predict(
    model,
    newdata = newdata,
    probability = TRUE
  )

  probs <- attr(pred, "probabilities")

  as.numeric(probs[, "Yes"])
}

# Perform cross-validation for each candidate

set.seed(2026)

cv_results <- list()
oof_predictions <- list()

for (i in seq_len(nrow(grid))) {

  config <- grid[i, ]

  # Define model-fitting function
  fit_fun <- function(df) {

    args <- list(
      formula = f_svm,
      data = df,
      kernel = as.character(config$kernel),
      cost = config$cost,
      scale = TRUE,
      probability = TRUE
    )

    if (config$kernel == "radial") {
      args$gamma <- config$gamma
    }

    do.call(e1071::svm, args)
  }

  # 5 fold cross validation using existing fucntion
  oof <- cv_predict(
    train = data.train,
    fit_fun = fit_fun,
    predict_fun = predict_svm
  )

  # Selecting threshold using Youden's J 
  thr <- youden_threshold(
    y = data.train$hypertension,
    p = oof
  )

   # Calculate metrics using selected threshold
  metrics <- class_metrics(
    y = data.train$hypertension,
    p = oof,
    threshold = thr
  )

  # Store results
  cv_results[[i]] <- cbind(
    config,
    metrics
  )

  oof_predictions[[i]] <- oof
}

# Combine results
cv_table <- do.call(rbind, cv_results)

rownames(cv_table) <- NULL

# Display results
print(cv_table, digits = 4)


# Save results
write.csv (
  cv_table,
  "results/cv_svm.csv",
  row.names = FALSE
)

# ------------- SELECTING THE BEST MODEL --------------------------------------------------

# Select configuration with lowest log loss
best_idx <- which.min(cv_table$log_loss)

best_config <- grid[best_idx, ]

# Extract the corresponding threshold
best_threshold <- cv_table$threshold[best_idx]

# Extract out-of-fold predictions
best_oof <- oof_predictions[[best_idx]]

# Display selection
cat("Best SVM configuration:\n")
print(best_config)

cat("\nSelected Youden threshold:", best_threshold, "\n")

cat("\nCross-validation performance:\n")
print(cv_table[best_idx, ])

# ----------- REFINE HYPERPARAMETER SEARCH -------------------------------------------------

# Refined grid based on the initial CV results
grid_refined <- expand.grid(
  kernel = "radial",
  cost = c(1, 3, 10, 30, 100),
  gamma = c(0.001, 0.003, 0.01, 0.03)
)

# Display candidate configurations
print(grid_refined)

# Number of configurations
nrow(grid_refined)

# ------------- CROSS-VALIDATION: REFINED GRID ----------------------------------------------


# -------- CROSS-VALIDATION: REFINED GRID --------

# Store results
cv_results_refined <- list()
oof_predictions_refined <- list()

# Reproducible probability estimation
set.seed(2026)

for (i in seq_len(nrow(grid_refined))) {

  config <- grid_refined[i, ]

  # Define the SVM fitting function
  fit_fun <- function(df) {

    e1071::svm(
      formula = f_svm,
      data = df,
      kernel = "radial",
      cost = config$cost,
      gamma = config$gamma,
      scale = TRUE,
      probability = TRUE
    )
  }

  # Five-fold cross-validation
  oof <- cv_predict(
    train = data.train,
    fit_fun = fit_fun,
    predict_fun = predict_svm
  )

  # Calculate Youden threshold
  thr <- youden_threshold(
    y = data.train$hypertension,
    p = oof
  )

  # Calculate model performance
  metrics <- class_metrics(
    y = data.train$hypertension,
    p = oof,
    threshold = thr
  )

  # Store metrics and predictions
  cv_results_refined[[i]] <- cbind(
    config,
    metrics
  )

  oof_predictions_refined[[i]] <- oof

  cat("Completed configuration", i,
      "of", nrow(grid_refined), "\n")
}

# Combine results
cv_refined <- do.call(
  rbind,
  cv_results_refined
)

rownames(cv_refined) <- NULL

# Rank models by log loss
cv_refined <- cv_refined[
  order(cv_refined$log_loss),
]

print(cv_refined, digits = 4)

# Save refined CV results
write.csv(
  cv_refined,
  "results/cv_svm_refined.csv",
  row.names = FALSE
)

# -------- COMPARE INITIAL AND REFINED SEARCH ----------------------------------------------

# Best model from original Step 5
initial_best <- cv_table[
  which.min(cv_table$log_loss),
  ,
  drop = FALSE
]

# Best model from refined search
refined_best <- cv_refined[1, , drop = FALSE]

comparison <- rbind(
  data.frame(
    search = "Initial",
    initial_best
  ),
  data.frame(
    search = "Refined",
    refined_best
  )
)

print(comparison, digits = 4)


# ------- FINAL SVM WITH SELECTED HYPERPARAMETERS ---------------------------------------------

set.seed(2026)

svm_final <- e1071::svm(
  formula = f_svm,
  data = data.train,
  kernel = "radial",
  cost = 3,
  gamma = 0.01,
  scale = TRUE,
  probability = TRUE
)

# --------- INSPECT FINAL SVM --------------------------------------------------------------------

# Number of support vectors

n_support_vectors <- nrow(svm_final$SV)
cat("Number of support vectors:", n_support_vectors, "\n")

# model summary

print(svm_final)

# save model

dir.create("results/models", recursive = TRUE,
           showWarnings = FALSE)

saveRDS(
  svm_final,
  "results/models/svm.rds"
)

# Save cross-validation-selected classification threshold
saveRDS(
  best_threshold,
  "results/models/svm_threshold.rds"
)