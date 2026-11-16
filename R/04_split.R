# 04_split.R
# Adds a fixed train/test split and 5 cross-validation folds to the analysis data.
# Run after 03_clean.R:  source("R/04_split.R")
# Rule: tune and compare models on the training rows with the fold numbers;
# use the test rows once, at the end.

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))

set.seed(2026)   # do not change: everyone must get the same split

a <- readRDS("data/processed/analytic.rds")
a$set <- NULL    # remove old columns if this script is run twice
a$fold <- NULL

# 80/20 split, done separately within hypertension = 0 and = 1
a$set <- "train"
test_idx <- unlist(lapply(split(seq_len(nrow(a)), a$hypertension),
                          function(i) sample(i, round(0.2 * length(i)))))
a$set[test_idx] <- "test"
a$set <- factor(a$set, levels = c("train", "test"))

# 5 folds inside the training rows, again balanced on hypertension
a$fold <- NA_integer_
train_idx <- which(a$set == "train")
for (g in split(train_idx, a$hypertension[train_idx])) {
  a$fold[g] <- sample(rep(1:5, length.out = length(g)))
}

cat("Train/test by hypertension:\n")
print(table(a$set, a$hypertension))
cat("\nFolds by hypertension (training rows only):\n")
print(table(a$fold, a$hypertension))

saveRDS(a, "data/processed/analytic.rds")
write.csv(a, "data/processed/analytic.csv", row.names = FALSE)
message("Saved: analytic.rds now contains the columns 'set' and 'fold'.")