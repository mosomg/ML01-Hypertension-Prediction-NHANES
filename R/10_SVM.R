# 10_SVM.R -- Classification of self-reported hypertension diagnosis

source("R/functions.R")
source("R/00_theme.R")
library(e1071)

set.seed(2026)
data.train <- load_model_data()$train

stopifnot(
  all(c(PREDICTORS, "SEQN", "fold", "hypertension",
        "hypertension_f", "sbp") %in% names(data.train)),
  !anyDuplicated(data.train$SEQN),
  all(data.train$hypertension %in% c(0, 1)),
  identical(as.integer(data.train$hypertension_f == "Yes"),
            as.integer(data.train$hypertension)),
  !anyNA(data.train[, c(PREDICTORS, "fold", "sbp")]),
  length(unique(data.train$fold)) == 5L
)

dir.create("results/models", recursive = TRUE, showWarnings = FALSE)

# ---- 1. HYPERPARAMETER GRIDS -----------------------------------------------

make_linear_grid <- function(cost) {
  data.frame(kernel = "linear", cost = cost, gamma = NA_real_)
}

make_radial_grid <- function(cost, gamma) {
  expand.grid(kernel = "radial", cost = cost, gamma = gamma,
              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
}

# Original coarse search
grid <- rbind(
  make_linear_grid(c(0.1, 1, 10)),
  make_radial_grid(c(0.1, 1, 10), c(0.01, 0.1, 1))
)

# Extended linear search: investigate stronger regularisation
grid_linear_extended <- make_linear_grid(
  c(0.001, 0.01, 0.03, 0.05, 0.3)
)

# Refined radial search
grid_refined <- make_radial_grid(
  c(1, 3, 10, 30, 100), c(0.001, 0.003, 0.01, 0.03)
)

# Remove duplicate configurations
config_key <- function(g) paste(g$kernel, g$cost, g$gamma, sep = ":")
grid_refined <- grid_refined[
  !config_key(grid_refined) %in% config_key(grid), , drop = FALSE
]
rownames(grid_refined) <- NULL

# ---- 2. MODEL FITTING AND PROBABILITY PREDICTION -----------------------------

# Soft-margin classification with scaling within each training fold
fit_svm <- function(df, config, predictors = PREDICTORS) {
  args <- list(
    formula = reformulate(predictors, response = "hypertension_f"),
    data = df, type = "C-classification",
    kernel = as.character(config$kernel), cost = config$cost,
    scale = TRUE, probability = TRUE
  )
  if (config$kernel == "radial") args$gamma <- config$gamma
  do.call(e1071::svm, args)
}

predict_svm <- function(model, newdata) {
  pred <- predict(model, newdata = newdata, probability = TRUE)
  probs <- attr(pred, "probabilities")
  stopifnot(!is.null(probs), "Yes" %in% colnames(probs))
  p <- as.numeric(probs[, "Yes"])
  stopifnot(length(p) == nrow(newdata),
            all(is.finite(p)), all(p >= 0 & p <= 1))
  p
}

# ---- 3. CROSS-VALIDATION ----------------------------------------------------

# Shared function for all three hyperparameter searches
run_svm_grid <- function(g, search, predictors = PREDICTORS) {
  rows <- vector("list", nrow(g))
  predictions <- vector("list", nrow(g))

  for (i in seq_len(nrow(g))) {
    config <- g[i, , drop = FALSE]
    set.seed(2026)

    oof <- cv_predict(
      train = data.train,
      fit_fun = function(df) fit_svm(df, config, predictors),
      predict_fun = predict_svm
    )

    thr <- youden_threshold(data.train$hypertension, oof)
    rows[[i]] <- cbind(
      config, class_metrics(data.train$hypertension, oof, thr),
      search = search, config_id = config_key(config)
    )
    predictions[[i]] <- oof
    cat(search, i, "of", nrow(g), "complete\n")
  }

  results <- do.call(rbind, rows)
  rownames(results) <- NULL
  names(predictions) <- results$config_id
  list(results = results, predictions = predictions)
}

initial <- run_svm_grid(grid, "Initial")
linear_extension <- run_svm_grid(grid_linear_extended, "Linear extension")
refined <- run_svm_grid(grid_refined, "Radial refinement")

cv_table <- initial$results
cv_linear_extended <- linear_extension$results
cv_refined <- refined$results

cv_all <- rbind(cv_table, cv_linear_extended, cv_refined)
all_oof <- c(initial$predictions, linear_extension$predictions,
             refined$predictions)

stopifnot(!anyDuplicated(cv_all$config_id),
          !anyDuplicated(names(all_oof)),
          setequal(cv_all$config_id, names(all_oof)))

# ---- 4. MODEL SELECTION -----------------------------------------------------

# Minimise log loss; prefer linear kernel in an exact tie
rank_svm <- function(d) {
  d[order(d$log_loss, d$kernel != "linear", d$cost,
          d$gamma, na.last = TRUE), , drop = FALSE]
}

cv_all <- rank_svm(cv_all)
cv_refined <- rank_svm(cv_refined)
initial_best <- rank_svm(cv_table)[1, , drop = FALSE]
best_linear <- rank_svm(subset(cv_all, kernel == "linear"))[1, , drop = FALSE]
best_radial <- rank_svm(subset(cv_all, kernel == "radial"))[1, , drop = FALSE]

kernel_comparison <- rbind(best_linear, best_radial)
selected <- cv_all[1, , drop = FALSE]
best_oof <- all_oof[[selected$config_id]]

# Verify alignment of selected configuration and OOF predictions
stopifnot(length(best_oof) == nrow(data.train), !anyNA(best_oof))
check <- class_metrics(data.train$hypertension, best_oof, selected$threshold)

stopifnot(
  isTRUE(all.equal(check$log_loss, selected$log_loss)),
  isTRUE(all.equal(check$auc, selected$auc)),
  isTRUE(all.equal(check$sensitivity, selected$sensitivity)),
  isTRUE(all.equal(check$specificity, selected$specificity))
)

write_results <- function(x, name) {
  write.csv(x, file.path("results", name), row.names = FALSE)
}

write_results(cv_table, "cv_svm.csv")
write_results(cv_linear_extended, "cv_svm_linear_extended.csv")
write_results(cv_refined, "cv_svm_refined.csv")
write_results(cv_all, "cv_svm_all.csv")
write_results(kernel_comparison, "cv_svm_kernel_comparison.csv")
write_results(selected, "cv_svm_selected.csv")

print(kernel_comparison, digits = 4)
print(selected, digits = 4)

# ---- 5. FINAL MODEL AND OOF PREDICTIONS -------------------------------------

set.seed(2026)
svm_final <- fit_svm(data.train, selected)
final_threshold <- selected$threshold

saveRDS(svm_final, "results/models/svm.rds")
saveRDS(final_threshold, "results/models/svm_threshold.rds")

svm_oof <- data.frame(
  SEQN = data.train$SEQN, fold = data.train$fold,
  hypertension = data.train$hypertension, p = best_oof
)
write_results(svm_oof, "oof_svm.csv")

# ---- 6. HYPERPARAMETER VISUALISATIONS ---------------------------------------

# Linear cost optimisation
linear_results <- subset(cv_all, kernel == "linear")

p_linear <- ggplot(linear_results, aes(cost, log_loss)) +
  geom_line(colour = "#0072B2") +
  geom_point(colour = "#0072B2", size = 2) +
  geom_point(data = best_linear, shape = 21, size = 4,
             stroke = 1.2, fill = "white", colour = "#D55E00") +
  scale_x_log10(breaks = sort(unique(linear_results$cost))) +
  labs(title = "Linear SVM: tuning cost",
       x = "Cost C (log scale)", y = "OOF log loss",
       caption = "Outlined point: best linear configuration.")

save_fig(p_linear, "fig_svm_linear_tuning.png", width = 7, height = 3.5)

# Radial cost and gamma optimisation
radial_results <- subset(cv_all, kernel == "radial")
radial_results$cost_label <- factor(
  radial_results$cost, levels = sort(unique(radial_results$cost))
)
radial_results$gamma_label <- factor(
  radial_results$gamma, levels = sort(unique(radial_results$gamma))
)
radial_results$label_colour <- ifelse(
  radial_results$log_loss <= median(radial_results$log_loss),
  "white", "black"
)
best_radial_tile <- radial_results[
  radial_results$config_id == best_radial$config_id, , drop = FALSE
]

p_radial <- ggplot(radial_results, aes(cost_label, gamma_label)) +
  geom_tile(aes(fill = log_loss), colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.3f", log_loss),
                colour = label_colour), size = 3) +
  scale_colour_identity() +
  geom_tile(data = best_radial_tile, fill = NA,
            colour = "#D55E00", linewidth = 1.3) +
  scale_fill_viridis_c(option = "C", name = "OOF log loss") +
  labs(title = "Radial SVM: tuning cost and gamma",
       x = "Cost C", y = "Gamma",
       caption = "Blank cells: not evaluated. Outlined cell: best RBF configuration.") +
  theme(panel.grid = element_blank())

save_fig(p_radial, "fig_svm_radial_tuning.png", width = 7, height = 4)

# ---- 7. CONFUSION MATRIX AND ALTERNATIVE THRESHOLDS --------------------------

y <- svm_oof$hypertension
p <- svm_oof$p

confusion_at <- function(threshold, strategy) {
  pred <- p >= threshold
  tp <- sum(pred & y == 1)
  tn <- sum(!pred & y == 0)
  fp <- sum(pred & y == 0)
  fn <- sum(!pred & y == 1)

  data.frame(
    strategy = strategy, threshold = threshold,
    tn = tn, fp = fp, fn = fn, tp = tp,
    accuracy = (tp + tn) / length(y),
    sensitivity = tp / (tp + fn),
    specificity = tn / (tn + fp),
    flagged = sum(pred), flagged_share = mean(pred)
  )
}

confusion <- confusion_at(final_threshold, "Youden")
stopifnot(sum(confusion[, c("tn", "fp", "fn", "tp")]) == nrow(data.train),
          isTRUE(all.equal(confusion$accuracy, selected$accuracy)))
write_results(confusion, "svm_confusion_oof.csv")

threshold_for_sensitivity <- function(target) {
  positive_scores <- sort(p[y == 1], decreasing = TRUE)
  positive_scores[ceiling(target * length(positive_scores))]
}

threshold_results <- rbind(
  confusion_at(0.5, "Fixed 0.50"),
  confusion,
  confusion_at(threshold_for_sensitivity(0.8), "Sensitivity >= 80%"),
  confusion_at(threshold_for_sensitivity(0.9), "Sensitivity >= 90%")
)
write_results(threshold_results, "svm_threshold_comparison.csv")
print(threshold_results, digits = 4)

# ---- 8. FOLD STABILITY AND SUPPORT VECTORS ----------------------------------

svm_fold_results <- do.call(rbind, lapply(sort(unique(svm_oof$fold)), function(k) {
  idx <- svm_oof$fold == k
  data.frame(fold = k, auc = auc_value(y[idx], p[idx]),
             log_loss = log_loss(y[idx], p[idx]))
}))
write_results(svm_fold_results, "cv_svm_folds.csv")

svm_summary <- data.frame(
  n_train = nrow(data.train),
  n_support_vectors = nrow(svm_final$SV),
  proportion_support_vectors = nrow(svm_final$SV) / nrow(data.train)
)
write_results(svm_summary, "svm_summary.csv")

# ---- 9. CONDITIONAL MODEL INTERPRETATION -------------------------------------

make_svm_profile <- function(grid) {
  for (v in PREDICTORS) {
    x <- data.train[[v]]
    if (!v %in% names(grid)) {
      grid[[v]] <- if (is.factor(x)) names(which.max(table(x))) else median(x)
    }
    if (is.factor(x)) grid[[v]] <- factor(grid[[v]], levels = levels(x))
  }
  grid
}

# Age-by-sex profiles
svm_age_grid <- make_svm_profile(
  expand.grid(age = 20:80, sex = levels(data.train$sex))
)
svm_age_grid$probability <- predict_svm(svm_final, svm_age_grid)
write_results(svm_age_grid, "effects_svm_age_sex.csv")

# BMI-by-sex profiles
bmi_range <- quantile(data.train$bmi, c(0.05, 0.95))
svm_bmi_grid <- make_svm_profile(expand.grid(
  bmi = sort(unique(c(seq(bmi_range[1], bmi_range[2], length.out = 100),
                     c(25, 40)[c(25, 40) >= bmi_range[1] &
                               c(25, 40) <= bmi_range[2]]))),
  sex = levels(data.train$sex)
))
svm_bmi_grid$probability <- predict_svm(svm_final, svm_bmi_grid)
write_results(svm_bmi_grid, "effects_svm_bmi_sex.csv")

profile_plot <- function(d, variable, title, xlab) {
  ggplot(d, aes(x = .data[[variable]], y = probability, colour = sex)) +
    geom_line(linewidth = 1) +
    scale_colour_manual(values = PAL_SEX) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       limits = c(0, 1)) +
    labs(title = title, subtitle = paste("Selected", selected$kernel, "SVM"),
         x = xlab, y = "Probability of reported diagnosis", colour = NULL,
         caption = "Other predictors held at training medians or most common categories.")
}

save_fig(profile_plot(svm_age_grid, "age", "Predicted diagnosis by age", "Age (years)"),
         "fig_svm_age_sex.png", width = 7, height = 4.5)

save_fig(profile_plot(svm_bmi_grid, "bmi", "Predicted diagnosis by BMI",
                      expression("BMI (kg/m"^2 * ")")),
         "fig_svm_bmi_sex.png", width = 7, height = 4.5)

# ---- 10. CUSTOMER GAINS: EXPLORATORY SCREENING YIELD -------------------------

# Elevated SBP at one survey visit is not a clinical hypertension diagnosis.
# Compare targeted and random screening under identical invitation budgets.
# Only training OOF scores are used.

stopifnot(!anyNA(data.train$sbp), all(is.finite(data.train$sbp)))
eligible <- data.train$hypertension == 0

screen <- data.frame(
  SEQN = data.train$SEQN[eligible],
  score = p[eligible], sbp = data.train$sbp[eligible]
)
stopifnot(nrow(screen) > 0)
screen <- screen[order(-screen$score, screen$SEQN), , drop = FALSE]

screening_at <- function(budget, sbp_cutoff) {
  n <- nrow(screen)
  k <- max(1L, floor(budget * n))
  elevated <- screen$sbp >= sbp_cutoff
  n_elevated <- sum(elevated)
  found <- sum(elevated[seq_len(k)])
  expected <- k * mean(elevated)

  data.frame(
    sbp_cutoff = sbp_cutoff, budget = budget, eligible = n,
    invitations = k, elevated_total = n_elevated,
    found_targeted = found, expected_random = expected,
    yield_targeted = found / k, yield_random = mean(elevated),
    extra_found = found - expected,
    yield_gain_pp = 100 * (found / k - mean(elevated)),
    lift = if (expected > 0) found / expected else NA_real_,
    share_elevated_found = if (n_elevated > 0) found / n_elevated else NA_real_
  )
}

scenarios <- expand.grid(
  budget = c(0.10, 0.20, 0.30), sbp_cutoff = c(140, 130)
)
svm_screening <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i) {
  screening_at(scenarios$budget[i], scenarios$sbp_cutoff[i])
}))

write_results(svm_screening, "svm_screening_yield.csv")
print(svm_screening, digits = 4)

# ---- 11. FINAL CONSISTENCY CHECKS -------------------------------------------

stopifnot(
  isTRUE(all.equal(readRDS("results/models/svm_threshold.rds"), selected$threshold)),
  isTRUE(all.equal(as.numeric(svm_final$cost), as.numeric(selected$cost)))
)
if (selected$kernel == "radial") {
  stopifnot(isTRUE(all.equal(as.numeric(svm_final$gamma), as.numeric(selected$gamma))))
}

cat("\nSVM analysis complete. Independent test set not evaluated.\n")

tail(readLines("R/10_SVM.R"), 5)

# ---- HELD-OUT PERMUTATION IMPORTANCE --------------------------------------

source("R/functions.R")
source("R/00_theme.R")
library(e1071)

sv_imp_train <- load_model_data()$train
sv_imp_config <- read.csv("results/cv_svm_selected.csv")
sv_imp_oof <- read.csv("results/oof_svm.csv")
sv_imp_folds <- sort(unique(sv_imp_train$fold))

sv_imp_idx <- match(sv_imp_train$SEQN, sv_imp_oof$SEQN)

stopifnot(
  !anyNA(sv_imp_idx),
  !anyDuplicated(sv_imp_oof$SEQN),
  all(sv_imp_train$fold == sv_imp_oof$fold[sv_imp_idx]),
  all(sv_imp_train$hypertension ==
        sv_imp_oof$hypertension[sv_imp_idx]),
  sv_imp_config$kernel == "radial"
)

sv_imp_y <- sv_imp_train$hypertension
sv_imp_p <- sv_imp_oof$p[sv_imp_idx]

sv_imp_predict <- function(model, newdata) {
  p <- attr(
    predict(model, newdata = newdata, probability = TRUE),
    "probabilities"
  )
  stopifnot("Yes" %in% colnames(p))
  as.numeric(p[, "Yes"])
}

# Reproduce selected fold models before any permutations.
set.seed(2026)

sv_imp_models <- lapply(sv_imp_folds, function(k) {
  e1071::svm(
    formula = reformulate(PREDICTORS,
                          response = "hypertension_f"),
    data = sv_imp_train[sv_imp_train$fold != k, ],
    type = "C-classification",
    kernel = "radial",
    cost = sv_imp_config$cost,
    gamma = sv_imp_config$gamma,
    scale = TRUE,
    probability = TRUE
  )
})

# Verify reproduced predictions against saved OOF results.
sv_imp_check <- numeric(nrow(sv_imp_train))

for (j in seq_along(sv_imp_folds)) {
  idx <- sv_imp_train$fold == sv_imp_folds[j]

  sv_imp_check[idx] <- sv_imp_predict(
    sv_imp_models[[j]],
    sv_imp_train[idx, ]
  )
}

stopifnot(isTRUE(all.equal(
  sv_imp_check,
  sv_imp_p,
  tolerance = 1e-7
)))

sv_imp_base <- log_loss(sv_imp_y, sv_imp_p)

svm_importance <- do.call(rbind, lapply(PREDICTORS, function(v) {

  delta <- sapply(1:5, function(r) {

    pp <- numeric(length(sv_imp_y))

    for (j in seq_along(sv_imp_folds)) {

      idx <- sv_imp_train$fold == sv_imp_folds[j]
      val <- sv_imp_train[idx, ]

      set.seed(5026L + 100L*r + j)

      val[[v]] <- sample(val[[v]], replace = FALSE)

      pp[idx] <- sv_imp_predict(
        sv_imp_models[[j]], val
      )
    }

    log_loss(sv_imp_y, pp) - sv_imp_base
  })

  data.frame(
    variable = v,
    importance = mean(delta),
    sd_importance = sd(delta)
  )
}))

svm_importance <- svm_importance[
  order(-svm_importance$importance), ]

write.csv(
  svm_importance,
  "results/svm_permutation_importance.csv",
  row.names = FALSE
)

svm_importance_plot <- ggplot(
  svm_importance,
  aes(importance, reorder(variable, importance))
) +
  geom_col(fill = PAL_MODELS["SVM"]) +
  geom_errorbar(
    aes(xmin = importance-sd_importance,
        xmax = importance+sd_importance),
    orientation = "y",
    width = .2
  ) +
  geom_vline(xintercept = 0, linetype = 2) +
  labs(
    title = "Held-out SVM permutation importance",
    x = "Increase in OOF log loss",
    y = NULL,
    caption = "Whiskers: one SD across five permutations."
  )

save_fig(
  svm_importance_plot,
  "fig_svm_importance.png",
  width = 7,
  height = 4.5
)

print(svm_importance, digits = 5)
