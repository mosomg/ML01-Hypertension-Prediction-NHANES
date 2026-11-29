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
rank_idx <- order(cv_refined$log_loss)

cv_refined <- cv_refined[rank_idx, ]

# Reorder corresponding OOF predictions
oof_predictions_refined <-
  oof_predictions_refined[rank_idx]

rownames(cv_refined) <- NULL

# Extract OOF predictions of best refined SVM
best_oof_refined <- oof_predictions_refined[[1]]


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

# -------- LINEAR VS RADIAL KERNEL --------

# Extract linear configurations
linear_results <- cv_table[
  cv_table$kernel == "linear",
]

# Select best linear SVM by log loss
best_linear <- linear_results[
  which.min(linear_results$log_loss),
  ,
  drop = FALSE
]

# Extract best radial SVM across both searches
radial_results <- rbind(
  cv_table[cv_table$kernel == "radial", ],
  cv_refined
)

best_radial <- radial_results[
  which.min(radial_results$log_loss),
  ,
  drop = FALSE
]

# Compare best linear and radial SVM
kernel_comparison <- rbind(
  best_linear,
  best_radial
)

print(kernel_comparison, digits = 4)

# Save kernel comparison
write.csv(
  kernel_comparison,
  "results/cv_svm_kernel_comparison.csv",
  row.names = FALSE
)

# ------- FINAL SVM WITH SELECTED HYPERPARAMETERS ---------------------------------------------

# Extract best refined configuration
best_refined <- cv_refined[1, , drop = FALSE]

# Extract selected hyperparameters
final_cost <- best_refined$cost
final_gamma <- best_refined$gamma

# Extract corresponding classification threshold
final_threshold <- best_refined$threshold

# Display final configuration
print(best_refined)

set.seed(2026)

# Train final SVM on complete training dataset
svm_final <- e1071::svm(
  formula = f_svm,
  data = data.train,
  kernel = "radial",
  cost = final_cost,
  gamma = final_gamma,
  scale = TRUE,
  probability = TRUE
)

# --------- SAVE FINAL MODEL AND THRESHOLD-------------------------------------------------------

dir.create(
  "results/models",
  recursive = TRUE,
  showWarnings = FALSE
)

# Save trained SVM model
saveRDS(
  svm_final,
  "results/models/svm.rds"
)

# Save corresponding CV-selected threshold
saveRDS(
  final_threshold,
  "results/models/svm_threshold.rds"
)

cat("\nFinal SVM configuration:\n")
cat("Kernel: Radial\n")
cat("Cost:", final_cost, "\n")
cat("Gamma:", final_gamma, "\n")
cat("Threshold:", final_threshold, "\n")

# -------- SAVE OUT-OF-FOLD PREDICTIONS ----------

stopifnot(
  length(best_oof_refined) == nrow(data.train),
  !anyNA(best_oof_refined)
)

svm_oof <- data.frame(
  SEQN = data.train$SEQN,
  fold = data.train$fold,
  hypertension = data.train$hypertension,
  p = best_oof_refined
)

write.csv(
  svm_oof,
  "results/oof_svm.csv",
  row.names = FALSE
)

# -------- SVM INTERPRETATION --------

source("R/functions.R")
source("R/00_theme.R")

library(e1071)

# Load training data and saved final model
svm_effect_train <- load_model_data()$train

svm_effect_model <- readRDS(
  "results/models/svm.rds"
)

# Create a typical adult profile
make_svm_profile <- function(grid) {

  for (v in PREDICTORS) {

    x <- svm_effect_train[[v]]

    if (!v %in% names(grid)) {

      if (is.factor(x)) {

        grid[[v]] <- names(which.max(table(x)))

      } else {

        grid[[v]] <- median(x)

      }
    }

    if (is.factor(x)) {

      grid[[v]] <- factor(
        grid[[v]],
        levels = levels(x)
      )
    }
  }

  grid
}

# Extract predicted hypertension probabilities
svm_effect_prob <- function(newdata) {

  pred <- predict(
    svm_effect_model,
    newdata = newdata,
    probability = TRUE
  )

  as.numeric(
    attr(pred, "probabilities")[, "Yes"]
  )
}

# -------- EFFECT PLOT: AGE BY SEX --------

# Create prediction grid
svm_age_grid <- expand.grid(
  age = 20:80,
  sex = levels(svm_effect_train$sex)
)

# Hold remaining predictors constant
svm_age_grid <- make_svm_profile(svm_age_grid)

# Predict hypertension probabilities
svm_age_grid$probability <-
  svm_effect_prob(svm_age_grid)

# Create figure
p_svm_age <- ggplot(
  svm_age_grid,
  aes(
    x = age,
    y = probability,
    colour = sex
  )
) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = PAL_SEX) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 1)
  ) +
  labs(
    title = "Predicted hypertension probability by age",
    subtitle = "Selected radial SVM",
    x = "Age (years)",
    y = "Probability of diagnosis",
    colour = NULL,
    caption = paste(
      "Other predictors held at training medians",
      "or most common categories."
    )
  )

# Display figure
print(p_svm_age)

# Save figure
save_fig(
  p_svm_age,
  "fig_svm_age_sex.png",
  width = 7,
  height = 4.5
)

# Save predicted probabilities
write.csv(
  svm_age_grid,
  "results/effects_svm_age_sex.csv",
  row.names = FALSE
)

# -------- EFFECT PLOT: BMI BY SEX --------

# Determine BMI range from training data
bmi_range <- quantile(
  svm_effect_train$bmi,
  probs = c(0.05, 0.95)
)

# Create prediction grid
svm_bmi_grid <- expand.grid(
  bmi = seq(
    bmi_range[1],
    bmi_range[2],
    length.out = 100
  ),
  sex = levels(svm_effect_train$sex)
)

# Hold remaining predictors constant
svm_bmi_grid <- make_svm_profile(svm_bmi_grid)

# Predict hypertension probabilities
svm_bmi_grid$probability <-
  svm_effect_prob(svm_bmi_grid)

# Create figure
p_svm_bmi <- ggplot(
  svm_bmi_grid,
  aes(
    x = bmi,
    y = probability,
    colour = sex
  )
) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = PAL_SEX) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 1)
  ) +
  labs(
    title = "Predicted hypertension probability by BMI",
    subtitle = "Selected radial SVM",
    x = expression("BMI (kg/m"^2*")"),
    y = "Probability of diagnosis",
    colour = NULL,
    caption = paste(
      "Other predictors held at training medians",
      "or most common categories."
    )
  )

# Display figure
print(p_svm_bmi)

# Save figure
save_fig(
  p_svm_bmi,
  "fig_svm_bmi_sex.png",
  width = 7,
  height = 4.5
)

# Save predicted probabilities
write.csv(
  svm_bmi_grid,
  "results/effects_svm_bmi_sex.csv",
  row.names = FALSE
)

# -------- SUPPORT VECTOR SUMMARY --------

# Number of training observations
n_train <- nrow(svm_effect_train)

# Number of support vectors
n_support_vectors <- nrow(svm_effect_model$SV)

# Proportion of support vectors
proportion_sv <- n_support_vectors / n_train

# Create summary table
svm_summary <- data.frame(
  n_train = n_train,
  n_support_vectors = n_support_vectors,
  proportion_support_vectors = proportion_sv
)

# Display results
print(svm_summary)

# Save summary for the report
write.csv(
  svm_summary,
  "results/svm_summary.csv",
  row.names = FALSE
)

# -------- FOLD-LEVEL PERFORMANCE --------

# Load saved out-of-fold predictions
svm_oof <- read.csv("results/oof_svm.csv")

# Identify cross-validation folds
folds <- sort(unique(svm_oof$fold))

# Calculate performance for each fold
svm_fold_results <- do.call(
  rbind,
  lapply(folds, function(k) {

    idx <- svm_oof$fold == k

    data.frame(
      fold = k,
      auc = auc_value(
        svm_oof$hypertension[idx],
        svm_oof$p[idx]
      ),
      log_loss = log_loss(
        svm_oof$hypertension[idx],
        svm_oof$p[idx]
      )
    )
  })
)

# Display results
print(svm_fold_results, digits = 4)

# Save fold-level results
write.csv(
  svm_fold_results,
  "results/cv_svm_folds.csv",
  row.names = FALSE
)

# Calculate variability across folds
cat("\nFold SD of log loss:",
    sd(svm_fold_results$log_loss), "\n")

cat("\nFold SD of AUC:",
    sd(svm_fold_results$auc), "\n")