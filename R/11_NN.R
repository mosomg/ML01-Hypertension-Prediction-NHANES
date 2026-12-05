# 11_NN.R -- Neural network for self-reported hypertension diagnosis
# Run from the project root: source("R/11_NN.R")
stopifnot(file.exists("packages.R"))
source("R/functions.R")
source("R/00_theme.R")
library(nnet)
set.seed(2026)
data.train <- load_model_data()$train
y <- data.train$hypertension
folds <- sort(unique(data.train$fold))
n_restarts <- 3L
stopifnot(nrow(data.train) == 2899L, all(data.train$set == "train"),
          length(PREDICTORS) == 12L,
          !any(c("sbp", "hypertension", "hypertension_f", "SEQN", "fold", "set") %in% PREDICTORS),
          !anyDuplicated(data.train$SEQN), identical(as.integer(folds), 1:5),
          !anyNA(data.train[, c(PREDICTORS, "hypertension", "fold", "sbp")]),
          all(y %in% c(0, 1)), all(is.finite(data.train$sbp)))
dir.create("results/models", recursive = TRUE, showWarnings = FALSE)
unlink("results/nn_complete.txt")
write_nn <- function(x, name) write.csv(x, file.path("results", name), row.names = FALSE)

# ---- 1. MODEL FITTING AND PREPROCESSING -----------------------------------
# Full one-hot for ALL categorical predictors (including binary factors).
# Keep dummy columns at 0/1; scale only original numeric predictors.
cat_vars <- PREDICTORS[vapply(data.train[PREDICTORS], is.factor, logical(1))]
num_vars <- PREDICTORS[vapply(data.train[PREDICTORS], is.numeric, logical(1))]
stopifnot(length(cat_vars) == 6L, length(num_vars) == 6L,
          setequal(cat_vars, c("sex", "race", "education", "smoking", "alcohol", "diabetes")))
print(table(data.train$fold, y))
print(lapply(data.train[cat_vars], levels))

# Indicator encoding avoids artificial ranks; scaling is fitted within each fold.
fit_nn_preprocessing <- function(df, predictors = PREDICTORS) {
  f <- reformulate(predictors, env = baseenv())
  mf <- model.frame(f, df, na.action = na.fail)
  cats <- predictors[vapply(mf[predictors], is.factor, logical(1))]
  nums <- predictors[vapply(mf[predictors], is.numeric, logical(1))]
  stopifnot(length(cats) + length(nums) == length(predictors))
  xlevels <- lapply(mf[cats], levels)
  contrasts <- lapply(xlevels, function(lev) contr.treatment(lev, contrasts = FALSE))
  for (v in cats) stopifnot(all(table(mf[[v]]) > 0L))
  x <- model.matrix(f, mf, contrasts.arg = contrasts)
  assign <- attr(x, "assign")
  for (v in cats) {
    block <- x[, assign == match(v, predictors), drop = FALSE]
    stopifnot(ncol(block) == length(xlevels[[v]]),
              all(block %in% c(0, 1)), all(rowSums(block) == 1))
  }
  x <- x[, assign != 0L, drop = FALSE]
  stopifnot(ncol(x) == length(nums) + sum(lengths(xlevels)),
            !anyDuplicated(colnames(x)), all(is.finite(x)))
  scale_cols <- colnames(x) %in% nums
  means <- setNames(rep(0, ncol(x)), colnames(x))
  sds <- setNames(rep(1, ncol(x)), colnames(x))
  means[scale_cols] <- colMeans(x[, scale_cols, drop = FALSE])
  sds[scale_cols] <- apply(x[, scale_cols, drop = FALSE], 2, sd)
  sds[!is.finite(sds) | sds == 0] <- 1
  xs <- scale(x, center = means, scale = sds)
  stopifnot(all(is.finite(xs)), all(xs[, !scale_cols, drop = FALSE] %in% c(0, 1)))
  list(formula = f, features = colnames(x), means = means, sds = sds,
       contrasts = contrasts, xlevels = xlevels, x = xs)
}

prep_check <- fit_nn_preprocessing(data.train)
stopifnot(ncol(prep_check$x) == 27L)
encoding_summary <- data.frame(
  predictor = PREDICTORS,
  type = ifelse(PREDICTORS %in% cat_vars, "Categorical", "Numerical"),
  n_inputs = vapply(data.train[PREDICTORS], function(x)
    if (is.factor(x)) nlevels(x) else 1L, integer(1)),
  transformation = ifelse(PREDICTORS %in% cat_vars, "Full one-hot (0/1)", "Standardization"),
  levels = vapply(data.train[PREDICTORS], function(x)
    if (is.factor(x)) paste(levels(x), collapse = " | ") else "", character(1)))
write_nn(encoding_summary, "nn_encoding.csv")
print(encoding_summary[, 1:4], row.names = FALSE)
print(dim(prep_check$x))
rm(prep_check)
# nnet uses BFGS (not the lecture's simple gradient-descent update rule).

fit_nn_model <- function(df, size, decay, predictors, seed) {
  prep <- fit_nn_preprocessing(df, predictors)
  xs <- prep$x
  prep$x <- NULL
  nets <- lapply(seq_len(n_restarts), function(r) {
    set.seed(seed + r - 1L)
    net <- nnet::nnet(x = xs, y = df$hypertension, size = size,
                     decay = decay, entropy = TRUE, maxit = 600,
                     trace = FALSE, MaxNWts = 10000)
    if (net$convergence != 0L) {
      net <- nnet::nnet(x = xs, y = df$hypertension, size = size,
                       decay = decay, entropy = TRUE, Wts = net$wts,
                       maxit = 600, trace = FALSE, MaxNWts = 10000)
    }
    net
  })
  c(list(nets = nets, predictors = predictors, size = size, decay = decay), prep)
}

predict_nn_model <- function(model, newdata, members = FALSE) {
  stopifnot(requireNamespace("nnet", quietly = TRUE))
  mf <- stats::model.frame(model$formula, newdata, xlev = model$xlevels,
                           na.action = stats::na.fail)
  x <- stats::model.matrix(model$formula, mf, contrasts.arg = model$contrasts)
  x <- x[, colnames(x) != "(Intercept)", drop = FALSE]
  stopifnot(identical(colnames(x), model$features))
  x <- scale(x[, model$features, drop = FALSE],
             center = model$means, scale = model$sds)
  p <- do.call(cbind, lapply(model$nets, function(net) {
    as.numeric(stats::predict(net, x, type = "raw"))
  }))
  stopifnot(nrow(p) == nrow(newdata), all(is.finite(p)), all(p >= 0 & p <= 1))
  if (members) p else rowMeans(p)
}
environment(predict_nn_model) <- baseenv()

# ---- 2. CANDIDATE CONFIGURATIONS ------------------------------------------
grid_nn <- expand.grid(size = c(1L, 2L, 3L, 5L),
                       decay = c(0, .001, .01, .1, 1, 10))

# ---- 3. FIXED FIVE-FOLD CROSS-VALIDATION ----------------------------------
# Three independently initialised networks per fold; average probabilities.
cv_nn <- function(config, predictors) {
  oof <- matrix(NA_real_, nrow(data.train), n_restarts)
  models <- vector("list", length(folds))
  train_loss <- numeric(length(folds))
  convergence <- matrix(NA_integer_, length(folds), n_restarts)
  for (j in seq_along(folds)) {
    idx <- data.train$fold == folds[j]
    fit <- fit_nn_model(data.train[!idx, ], config$size, config$decay,
                        predictors, seed = 2026L + 100L * j)
    oof[idx, ] <- predict_nn_model(fit, data.train[idx, ], members = TRUE)
    train_loss[j] <- log_loss(y[!idx], predict_nn_model(fit, data.train[!idx, ]))
    convergence[j, ] <- vapply(fit$nets, function(net) as.integer(net$convergence), integer(1))
    models[[j]] <- fit
  }
  stopifnot(!anyNA(oof), all(is.finite(oof)),
            length(models[[1]]$nets[[1]]$wts) == (length(models[[1]]$features) + 2L) * config$size + 1L)
  p <- rowMeans(oof)
  runs <- do.call(rbind, lapply(seq_len(n_restarts), function(r) {
    data.frame(config, restart = r,
               class_metrics(y, oof[, r], youden_threshold(y, oof[, r])),
               nonconverged = sum(convergence[, r] != 0L))
  }))
  summary <- data.frame(config, n_predictors = length(predictors),
                        n_inputs = length(models[[1]]$features),
                        n_weights = length(models[[1]]$nets[[1]]$wts),
                        n_restarts = n_restarts,
                        class_metrics(y, p, youden_threshold(y, p)),
                        mean_run_log_loss = mean(runs$log_loss),
                        sd_log_loss = sd(runs$log_loss),
                        train_log_loss = weighted.mean(train_loss, vapply(folds, function(k)
                           sum(data.train$fold != k), integer(1))),
                        nonconverged = sum(convergence != 0L))
  summary$generalization_gap <- summary$log_loss - summary$train_log_loss
  summary$eligible <- summary$nonconverged == 0L
  list(summary = summary, runs = runs, p = p, models = models)
}

run_nn_grid <- function(grid, predictors, label) {
  summaries <- runs <- vector("list", nrow(grid))
  best <- NULL
  for (i in seq_len(nrow(grid))) {
    fit <- cv_nn(grid[i, , drop = FALSE], predictors)
    summaries[[i]] <- fit$summary
    runs[[i]] <- fit$runs
    if (fit$summary$eligible && (is.null(best) ||
        fit$summary$log_loss < best$summary$log_loss ||
        (fit$summary$log_loss == best$summary$log_loss &&
         (fit$summary$size < best$summary$size ||
          (fit$summary$size == best$summary$size &&
           fit$summary$decay < best$summary$decay))))) best <- fit
    cat(label, i, "of", nrow(grid), "complete\n")
  }
  tab <- do.call(rbind, summaries)
  tab <- tab[order(!tab$eligible, tab$log_loss, tab$size, tab$decay), , drop = FALSE]
  rownames(tab) <- NULL
  list(summary = tab, runs = do.call(rbind, runs), best = best)
}

full <- run_nn_grid(grid_nn, PREDICTORS, "Full NN")
write_nn(full$runs, "cv_nn_runs.csv")
write_nn(full$summary, "cv_nn_summary.csv")
if (is.null(full$best)) stop("No configuration converged in all CV fits. Inspect cv_nn_summary.csv.")
best_nn <- full$best$summary
p <- full$best$p
stopifnot(isTRUE(all.equal(best_nn$log_loss, log_loss(y, p))),
          best_nn$size == full$summary$size[1],
          best_nn$decay == full$summary$decay[1])
width_results <- do.call(rbind, lapply(sort(unique(grid_nn$size)), function(h) {
  d <- subset(full$summary, size == h & eligible)
  if (!nrow(d)) return(NULL)
  d[1, , drop = FALSE]
}))
write_nn(width_results, "cv_nn_width_comparison.csv")
write_nn(subset(full$summary, size == 3 & decay == .001), "nn_baseline.csv")

# ---- 4. FINAL MODEL AND OOF EXPORT -----------------------------------------
nn_final <- fit_nn_model(data.train, best_nn$size, best_nn$decay,
                         PREDICTORS, seed = 3026L)
nn_final$predict <- predict_nn_model
nn_final$threshold <- best_nn$threshold
if (any(vapply(nn_final$nets, function(net) net$convergence != 0L, logical(1)))) {
  stop("Final ensemble did not fully converge; review optimization before using NN results.")
}
write_nn(best_nn, "nn_selected.csv")
saveRDS(nn_final, "results/models/nn.rds")
saveRDS(best_nn$threshold, "results/models/nn_threshold.rds")
base_oof <- data.frame(SEQN = data.train$SEQN, fold = data.train$fold, hypertension = y)
write_nn(data.frame(base_oof, p = p), "oof_nn.csv")
saved_nn <- readRDS("results/models/nn.rds")
stopifnot(isTRUE(all.equal(saved_nn$predict(saved_nn, data.train),
                           predict_nn_model(nn_final, data.train))),
          isTRUE(all.equal(readRDS("results/models/nn_threshold.rds"), best_nn$threshold)))

# ---- 5. FOLD STABILITY, CONVERGENCE AND THRESHOLDS -------------------------
fold_results <- do.call(rbind, lapply(folds, function(k) {
  idx <- data.train$fold == k
  data.frame(fold = k, auc = auc_value(y[idx], p[idx]), log_loss = log_loss(y[idx], p[idx]))
}))
write_nn(fold_results, "cv_nn_folds.csv")
write_nn(data.frame(n_train = nrow(data.train), n_inputs = best_nn$n_inputs,
                    size = best_nn$size, decay = best_nn$decay,
                    n_restarts = n_restarts, weights_per_network = best_nn$n_weights,
                    total_weights = sum(vapply(nn_final$nets, function(net) length(net$wts), integer(1))),
                    final_nonconverged = sum(vapply(nn_final$nets, function(net) net$convergence != 0L, logical(1)))),
         "nn_summary.csv")

confusion_at <- function(threshold, strategy) {
  pred <- p >= threshold
  data.frame(strategy = strategy, threshold = threshold,
             tn = sum(!pred & y == 0), fp = sum(pred & y == 0),
             fn = sum(!pred & y == 1), tp = sum(pred & y == 1),
             accuracy = mean(pred == (y == 1)), sensitivity = sum(pred & y == 1)/sum(y == 1),
             specificity = sum(!pred & y == 0)/sum(y == 0),
             flagged = sum(pred), flagged_share = mean(pred))
}

threshold_for_sensitivity <- function(target) sort(p[y == 1], decreasing = TRUE)[ceiling(target * sum(y == 1))]
cm <- confusion_at(best_nn$threshold, "Youden")
stopifnot(isTRUE(all.equal(cm$accuracy, best_nn$accuracy)))
write_nn(cm, "nn_confusion_oof.csv")
threshold_results <- rbind(confusion_at(.5, "Fixed 0.50"), cm,
                           confusion_at(threshold_for_sensitivity(.8), "Sensitivity >= 80%"),
                           confusion_at(threshold_for_sensitivity(.9), "Sensitivity >= 90%"))
write_nn(threshold_results, "nn_threshold_comparison.csv")

# ---- 6. TUNING FIGURE AND TRAIN-VALIDATION LOSS ---------------------------

tuning <- full$summary
tuning$decay_label <- factor(tuning$decay, levels = sort(unique(tuning$decay)))
tuning$size_label <- factor(tuning$size, levels = sort(unique(tuning$size)))
tile <- subset(tuning, size == best_nn$size & decay == best_nn$decay)
tuning_plot <- ggplot(tuning, aes(decay_label, size_label)) +
  geom_tile(aes(fill = log_loss), colour = "white") +
  geom_text(aes(label = paste0(sprintf("%.3f", log_loss), ifelse(eligible, "", "*")),
                colour = log_loss > median(log_loss)), size = 3) +
  scale_colour_manual(values = c("FALSE" = "white", "TRUE" = "black"), guide = "none") +
  geom_tile(data = tile, fill = NA, colour = "#D55E00", linewidth = 1.2) +
  scale_fill_viridis_c(option = "D", end = .8, name = "OOF log loss") +
  labs(title = "NN tuning: hidden neurons and weight decay", x = "Weight decay", y = "Hidden neurons",
       caption = "Outlined: selected configuration. * At least one CV fit did not converge.") + theme(panel.grid = element_blank())
save_fig(tuning_plot, "fig_nn_tuning.png", width = 7, height = 4)

gap_data <- rbind(data.frame(size = tuning$size, decay = tuning$decay, loss = tuning$train_log_loss, sample = "Training"),
                  data.frame(size = tuning$size, decay = tuning$decay, loss = tuning$log_loss, sample = "OOF validation"))
save_fig(ggplot(gap_data, aes(size, loss, colour = sample)) + geom_line() + geom_point() +
           facet_wrap(~ decay) + labs(title = "NN training and validation log loss",
           x = "Hidden neurons", y = "Unpenalised log loss", colour = NULL,
           caption = "Training losses are in-sample; validation losses use pooled OOF predictions."),
         "fig_nn_train_validation.png", width = 8, height = 5)

# ---- 7. HELD-OUT PERMUTATION IMPORTANCE -----------------------------------
# Shuffle each original predictor within held-out folds, not dummy columns.
importance <- do.call(rbind, lapply(PREDICTORS, function(v) {
  delta <- sapply(1:5, function(r) {
    pp <- numeric(length(y))
    for (j in seq_along(folds)) {
      idx <- data.train$fold == folds[j]
      val <- data.train[idx, ]
      set.seed(5026L + 100L * r + j)
      val[[v]] <- sample(val[[v]], replace = FALSE)
      pp[idx] <- predict_nn_model(full$best$models[[j]], val)
    }
    log_loss(y, pp) - log_loss(y, p)
  })
  data.frame(variable = v, importance = mean(delta), sd_importance = sd(delta))
}))
importance <- importance[order(-importance$importance), ]
write_nn(importance, "nn_permutation_importance.csv")
save_fig(ggplot(importance, aes(importance, reorder(variable, importance))) +
           geom_col(fill = PAL_MODELS["NN"]) +
           geom_errorbar(aes(xmin = importance - sd_importance, xmax = importance + sd_importance),
                         width = .2, orientation = "y") + geom_vline(xintercept = 0, linetype = 2) +
           labs(title = "NN held-out permutation importance", x = "Increase in OOF log loss", y = NULL,
                caption = "Bars: mean of five permutations; whiskers: +/- 1 SD, not confidence intervals."),
         "fig_nn_importance.png", width = 7, height = 4.5)

# ---- 8. CONDITIONAL AGE AND BMI PROFILES ----------------------------------

make_nn_profile <- function(g) {
  for (v in PREDICTORS) {
    x <- data.train[[v]]
    if (!v %in% names(g)) g[[v]] <- if (is.factor(x)) names(which.max(table(x))) else median(x)
    if (is.factor(x)) g[[v]] <- factor(g[[v]], levels = levels(x))
  }
  g$probability <- predict_nn_model(nn_final, g)
  g
}
age_grid <- make_nn_profile(expand.grid(age = 20:80, sex = levels(data.train$sex)))
bmi_range <- quantile(data.train$bmi, c(.05, .95))
bmi_grid <- make_nn_profile(expand.grid(bmi = sort(unique(c(seq(bmi_range[1], bmi_range[2], length.out = 100),
                     c(25, 40)[c(25, 40) >= bmi_range[1] & c(25, 40) <= bmi_range[2]]))),
                                       sex = levels(data.train$sex)))
write_nn(age_grid, "effects_nn_age_sex.csv")
write_nn(bmi_grid, "effects_nn_bmi_sex.csv")
profile_plot <- function(d, v, xlab) ggplot(d, aes(.data[[v]], probability, colour = sex)) +
  geom_line(linewidth = 1) + scale_colour_manual(values = PAL_SEX) +
  scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
  labs(title = paste("NN predicted diagnosis by", v), x = xlab, y = "Probability of reported diagnosis", colour = NULL,
       caption = "Other predictors held at training medians or modal categories.")
save_fig(profile_plot(age_grid, "age", "Age (years)"), "fig_nn_age_sex.png")
save_fig(profile_plot(bmi_grid, "bmi", "BMI (kg/m2)"), "fig_nn_bmi_sex.png")

# ---- 9. PRECOMPUTATIONS FOR FINAL MODEL COMPARISON -------------------------

read_aligned_oof <- function(path, prob_col) {
  d <- read.csv(path)
  stopifnot(!anyDuplicated(d$SEQN), nrow(d) == nrow(data.train),
            prob_col %in% names(d))
  idx <- match(data.train$SEQN, d$SEQN)
  stopifnot(!anyNA(idx), all(d$fold[idx] == data.train$fold),
            all(d$hypertension[idx] == y))
  score <- d[[prob_col]][idx]
  stopifnot(all(is.finite(score)), all(score >= 0 & score <= 1))
  score
}
scores <- list(
  GLM_base = read_aligned_oof("results/oof_lm_glm.csv", "glm_base_p"),
  GLM_extended = read_aligned_oof("results/oof_lm_glm.csv", "glm_ext_p"),
  GAM = read_aligned_oof("results/oof_gam.csv", "p"),
  SVM = read_aligned_oof("results/oof_svm.csv", "p"),
  NN = p)
comparison <- do.call(rbind, lapply(names(scores), function(m) {
  data.frame(model = m, class_metrics(y, scores[[m]], youden_threshold(y, scores[[m]])))
}))
comparison <- comparison[order(comparison$log_loss), ]
write_nn(comparison, "nn_model_comparison_oof.csv")
paired <- do.call(rbind, lapply(folds, function(k) {
  idx <- data.train$fold == k
  do.call(rbind, lapply(names(scores), function(m) {
    loss <- log_loss(y[idx], scores[[m]][idx])
    data.frame(fold = k, model = m, auc = auc_value(y[idx], scores[[m]][idx]),
               log_loss = loss, delta_nn_minus_model = log_loss(y[idx], p[idx]) - loss)
  }))
}))
write_nn(paired, "nn_paired_folds.csv")
# No reported diagnosis; SBP used only for exploratory screening evaluation.
# Elevated SBP at one visit is not a confirmed clinical hypertension diagnosis.
# Age ranking is a simple non-model benchmark, not a reduced NN.

scores$age_rule <- data.train$age
screening_at <- function(score, label, budget, cutoff) {
  idx <- which(y == 0)
  idx <- idx[order(-score[idx], data.train$SEQN[idx])]
  elevated <- data.train$sbp[idx] >= cutoff
  n <- length(idx)
  k <- max(1L, floor(budget * n))
  found <- sum(elevated[seq_len(k)])
  expected <- k * mean(elevated)
  data.frame(model = label, sbp_cutoff = cutoff, budget = budget, eligible = n,
             invitations = k, elevated_total = sum(elevated), found_targeted = found,
             expected_random = expected, yield_targeted = found/k, yield_random = mean(elevated),
             extra_found = found - expected, yield_gain_pp = 100 * (found/k - mean(elevated)),
             lift = if (expected > 0) found/expected else NA_real_,
             share_elevated_found = if (sum(elevated) > 0) found/sum(elevated) else NA_real_)
}
scenarios <- expand.grid(model = names(scores), budget = c(.1, .2, .3), sbp_cutoff = c(140, 130), stringsAsFactors = FALSE)
screening <- do.call(rbind, lapply(seq_len(nrow(scenarios)), function(i) {
  s <- scenarios[i, ]
  screening_at(scores[[s$model]], s$model, s$budget, s$sbp_cutoff)
}))
write_nn(screening, "nn_screening_yield.csv")

# ---- 10. SUMMARY ---------------------------------------------------------
print(best_nn, digits = 4)
print(width_results, digits = 4)
print(comparison, digits = 4)
print(threshold_results, digits = 4)
print(fold_results, digits = 4)
print(importance, digits = 4)
print(subset(screening, sbp_cutoff == 140 & budget == .2), digits = 4)

svm_screen <- read.csv("results/svm_screening_yield.csv")
svm_check <- subset(screening, model == "SVM")
idx <- match(paste(svm_check$budget, svm_check$sbp_cutoff),
             paste(svm_screen$budget, svm_screen$sbp_cutoff))
stopifnot(!anyNA(idx), all(svm_check$found_targeted == svm_screen$found_targeted[idx]),
          all(svm_check$invitations == svm_screen$invitations[idx]))
cat("\nSession information:\n")
writeLines(capture.output(sessionInfo()), "results/nn_session_info.txt")
writeLines("Complete: full one-hot NN ensemble; training OOF only.", "results/nn_complete.txt")
cat("\nNN analysis complete. Independent test set not evaluated.\n")

# ---- 11. COMPARATIVE PREDICTION PROFILES ----------------------------------
source("R/functions.R")
source("R/00_theme.R")
library(mgcv)
library(e1071)
library(splines)
stopifnot(file.exists("results/nn_complete.txt"))
train <- load_model_data()$train
best <- read.csv("results/nn_selected.csv")
models <- readRDS("results/models/lm_glm_models.rds")
gam_fit <- readRDS("results/models/gam.rds")$gam
svm_fit <- readRDS("results/models/svm.rds")
nn_fit <- readRDS("results/models/nn.rds")
stopifnot(nrow(best) == 1L, best$size == nn_fit$size,
          best$decay == nn_fit$decay, best$nonconverged == 0,
          all(vapply(nn_fit$nets, function(m) m$convergence == 0L, logical(1))))

# Use precisely the NN's existing typical profiles for all classifiers.
compare_profile <- function(path, variable, label) {
  d <- read.csv(path, stringsAsFactors = FALSE)
  g <- d[, PREDICTORS, drop = FALSE]
  for (v in PREDICTORS) if (is.factor(train[[v]]))
    g[[v]] <- factor(g[[v]], levels = levels(train[[v]]))
  stopifnot(!anyNA(g))
  svm_p <- attr(predict(svm_fit, newdata = g, probability = TRUE), "probabilities")
  stopifnot("Yes" %in% colnames(svm_p))
  scores <- list(GLM = predict(models$glm_ext, newdata = g, type = "response"),
                 GAM = predict(gam_fit, newdata = g, type = "response"),
                 SVM = svm_p[, "Yes"], NN = nn_fit$predict(nn_fit, g))
  stopifnot(isTRUE(all.equal(as.numeric(scores$NN), d$probability, tolerance = 1e-8)))
  do.call(rbind, lapply(names(scores), function(m) {
    p <- as.numeric(scores[[m]])
    stopifnot(length(p) == nrow(g), all(is.finite(p)), all(p >= 0 & p <= 1))
    data.frame(model = m, sex = g$sex, variable = label,
               value = g[[variable]], probability = p)
  }))
}

profiles <- rbind(
  compare_profile("results/effects_nn_age_sex.csv", "age", "Age (years)"),
  compare_profile("results/effects_nn_bmi_sex.csv", "bmi", "BMI (kg/m2)")
)
profiles$model <- factor(profiles$model, levels = c("GLM", "GAM", "SVM", "NN"))
write.csv(profiles, "results/nn_profile_comparison.csv", row.names = FALSE)

# Common probability scale and covariate profiles, to compare shapes fairly.
profile_comparison_plot <- ggplot(profiles, aes(value, probability, colour = model)) +
  geom_line(linewidth = .85) +
  facet_grid(sex ~ variable, scales = "free_x") +
  scale_colour_manual(values = PAL_MODELS) +
  scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
  labs(x = NULL, y = "Predicted diagnosis probability", colour = NULL)

save_fig(profile_comparison_plot,
         "fig_nn_profile_comparison.png",
         width = 8, height = 5.3)



# Descriptive paired OOF differences, not independent statistical tests.
paired <- subset(read.csv("results/nn_paired_folds.csv"), model != "NN")
fold_summary <- do.call(rbind, lapply(split(paired, paired$model), function(d) {
  stopifnot(nrow(d) == 5L, length(unique(d$fold)) == 5L)
  x <- d$delta_nn_minus_model
  data.frame(model = d$model[1], nn_better_folds = sum(x < 0),
             mean_delta = mean(x), min_delta = min(x), max_delta = max(x))
}))
write.csv(fold_summary, "results/nn_paired_summary.csv", row.names = FALSE)
print(fold_summary, digits = 5, row.names = FALSE)
print(subset(profiles, (variable == "Age (years)" & value %in% c(30, 50, 70)) |
                        (variable == "BMI (kg/m2)" & value %in% c(25, 40))),
      digits = 5, row.names = FALSE)
cat("\nNN interpretation complete. No models refitted; no test predictions made.\n")