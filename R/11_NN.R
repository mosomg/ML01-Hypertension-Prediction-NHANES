
# 11_NN.R — Neural Network for Hypertension

source("R/functions.R")
library(nnet)

# -------- STEP 1: LOAD DATA ------------------------------------------------------

data <- load_model_data()
data.train <- data$train

# Check outcome distribution
table(data.train$hypertension_f)

# -------- STEP 2: DEFINE TARGET ----------------------------------------------------

# Binary numeric outcome: 0 = No, 1 = Yes
y_train <- data.train$hypertension

# Same predictors as GLM, GAM and SVM
f_nn <- reformulate(PREDICTORS)

print(f_nn)

# -------- STEP 3: NUMERIC INPUT MATRIX ----------------------------------------------

# Convert categorical predictors to dummy variables
make_nn_matrix <- function(df) {

  x <- model.matrix(
    f_nn,
    data = df
  )

  # Remove intercept column
  x[, colnames(x) != "(Intercept)", drop = FALSE]
}

# Create training input matrix
x_train <- make_nn_matrix(data.train)

# Check input dimensions
dim(x_train)


# -------- STEP 4: BASELINE NN ----------------------------------------------------------

# Calculate means and standard deviations
x_means <- colMeans(x_train)
x_sds <- apply(x_train, 2, sd)

# Avoid division by zero for constant columns
x_sds[!is.finite(x_sds) | x_sds == 0] <- 1

# Standardize input matrix
x_train_scaled <- scale(
  x_train,
  center = x_means,
  scale = x_sds
)

# Reproducible initialization
set.seed(2026)

# Train baseline NN
nn_simple <- nnet::nnet(
  x = x_train_scaled,
  y = y_train,
  size = 3,
  decay = 0.001,
  entropy = TRUE,
  maxit = 300,
  trace = FALSE,
  MaxNWts = 10000
)

print(nn_simple)


# -------- DEFINE NN HYPERPARAMETER GRID -----------------------------------------------------------

# Compare network size and regularization
grid_nn <- expand.grid(
  size = c(1, 3, 5),
  decay = c(0, 0.001, 0.01)
)

# Display all nine configurations
print(grid_nn)

cat("Number of NN configurations:", nrow(grid_nn), "\n")


# -------- STEP 5: FIVE-FOLD CROSS-VALIDATION ------------------------------------------------------

# Function to fit an NN with fold-specific scaling
fit_nn_model <- function(df, size, decay) {

  # Create numerical predictor matrix
  x <- make_nn_matrix(df)

  # Calculate scaling parameters using training rows only
  x_means <- colMeans(x)
  x_sds <- apply(x, 2, sd)

  # Handle constant input columns
  x_sds[!is.finite(x_sds) | x_sds == 0] <- 1

  # Apply scaling
  x_scaled <- scale(
    x,
    center = x_means,
    scale = x_sds
  )


  # Fit neural network
  nn_fit <- nnet::nnet(
    x = x_scaled,
    y = df$hypertension,
    size = size,
    decay = decay,
    entropy = TRUE,
    maxit = 300,
    trace = FALSE,
    MaxNWts = 10000
  )

  # Return model and preprocessing information
  list(
    net = nn_fit,
    formula = f_nn,
    features = colnames(x),
    means = x_means,
    sds = x_sds
  )
}


# Function to predict hypertension probabilities
predict_nn_model <- function(model, newdata) {

  # Recreate the encoded predictor matrix
  x <- model.matrix(
    model$formula,
    data = newdata
  )

  x <- x[
    , colnames(x) != "(Intercept)",
    drop = FALSE
  ]

  # Ensure predictor columns match the fitted model
  if (!all(model$features %in% colnames(x))) {
    stop("NN predictor columns do not match.")
  }

  x <- x[, model$features, drop = FALSE]

  # Apply training-fold scaling parameters
  x_scaled <- scale(
    x,
    center = model$means,
    scale = model$sds
  )

  # Return probability of hypertension = Yes
  as.numeric(
    predict(model$net, x_scaled, type = "raw")
  )
}


# -------- REPRODUCIBLE CROSS-VALIDATION --------

# Use only the project seed
set.seed(2026)

# Three different initializations
# The RNG advances automatically between model fits
n_restarts <- 3L

# Store results and OOF predictions
cv_nn_runs <- list()
cv_nn_oof <- vector("list", nrow(grid_nn))

result_index <- 0L

# Evaluate all hyperparameter configurations
for (i in seq_len(nrow(grid_nn))) {

  config <- grid_nn[i, ]

  cv_nn_oof[[i]] <- vector(
    "list",
    n_restarts
  )

  for (r in seq_len(n_restarts)) {

    # Fit NN on each training fold
    fit_fun <- function(df) {

      fit_nn_model(
        df = df,
        size = config$size,
        decay = config$decay
      )
    }

    # Five-fold cross-validation
    oof <- cv_predict(
      train = data.train,
      fit_fun = fit_fun,
      predict_fun = predict_nn_model
    )

    # Determine Youden threshold
    thr <- youden_threshold(
      y = data.train$hypertension,
      p = oof
    )

    # Calculate classification metrics
    metrics <- class_metrics(
      y = data.train$hypertension,
      p = oof,
      threshold = thr
    )

    # Store results
    result_index <- result_index + 1L

    cv_nn_runs[[result_index]] <- data.frame(
      size = config$size,
      decay = config$decay,
      restart = r,
      metrics
    )

    # Store out-of-fold probabilities
    cv_nn_oof[[i]][[r]] <- oof

    cat(
      "Completed configuration", i,
      "of", nrow(grid_nn),
      "| initialization:", r,
      "of", n_restarts, "\n"
    )
  }
}


# Combine all results
cv_nn_runs <- do.call(rbind, cv_nn_runs)

rownames(cv_nn_runs) <- NULL

# Average metrics across the three initializations
cv_nn_summary <- aggregate(
  cbind(
    auc, log_loss, brier,
    accuracy, sensitivity, specificity
  ) ~ size + decay,
  data = cv_nn_runs,
  FUN = mean
)

# Measure variability in log loss across initializations
cv_nn_sd <- aggregate(
  log_loss ~ size + decay,
  data = cv_nn_runs,
  FUN = sd
)

names(cv_nn_sd)[3] <- "sd_log_loss"

# Combine mean performance and variability
cv_nn_summary <- merge(
  cv_nn_summary,
  cv_nn_sd,
  by = c("size", "decay")
)

# Rank by mean log loss
cv_nn_summary <- cv_nn_summary[
  order(cv_nn_summary$log_loss),
]

rownames(cv_nn_summary) <- NULL

# Display results
print(cv_nn_summary, digits = 4)

# Save results
dir.create("results", showWarnings = FALSE)

write.csv(
  cv_nn_runs,
  "results/cv_nn_runs.csv",
  row.names = FALSE
)

write.csv(
  cv_nn_summary,
  "results/cv_nn_summary.csv",
  row.names = FALSE
)


# -------- STEP 6: SELECT BEST NN CONFIGURATION ---------------------------------------------------

# Best configuration by mean CV log loss
best_nn <- cv_nn_summary[
  which.min(cv_nn_summary$log_loss),
  ,
  drop = FALSE
]

cat("Best NN configuration:\n")
print(best_nn, digits = 4)

# Find corresponding original grid position
best_i <- which(
  grid_nn$size == best_nn$size &
  grid_nn$decay == best_nn$decay
)

stopifnot(length(best_i) == 1L)


# -------- SELECT CLASSIFICATION THRESHOLD --------

# Calculate Youden threshold for each initialization
nn_thresholds <- sapply(
  cv_nn_oof[[best_i]],
  function(p) {
    youden_threshold(
      y = data.train$hypertension,
      p = p
    )
  }
)

# Use median threshold to reduce sensitivity
# to a single random initialization
best_nn_threshold <- median(nn_thresholds)

cat("Thresholds across initializations:\n")
print(nn_thresholds)

cat(
  "\nSelected median Youden threshold:",
  best_nn_threshold, "\n"
)

# -------- SAVE SELECTED CONFIGURATION --------

nn_selected <- data.frame(
  best_nn,
  threshold = best_nn_threshold
)

print(nn_selected, digits = 4)

write.csv(
  nn_selected,
  "results/nn_selected.csv",
  row.names = FALSE
)

print(cv_nn_summary, digits = 4)
