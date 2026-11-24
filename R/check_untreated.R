# R/check_untreated.R
# One-off check: can we restrict to adults NOT on blood-pressure medication?
# Run from the project root. It only reads data; it changes nothing.

library(dplyr)

if (!requireNamespace("haven", quietly = TRUE)) install.packages("haven")

# 1. Our analytic data (adults, 5,569 rows) ------------------------------------
an <- readRDS("data/processed/analytic.rds")
need <- c("SEQN", "sbp", "hypertension", "age", "sex", "race", "education",
          "income_ratio", "bmi", "cholesterol", "sleep", "vigorous_days",
          "smoking", "alcohol", "diabetes")
missing_cols <- setdiff(need, names(an))
if (length(missing_cols) > 0) {
  stop("analytic.rds lacks these columns: ", paste(missing_cols, collapse = ", "),
       "\nColumns present: ", paste(names(an), collapse = ", "))
}

# 2. The BPQ_J file (blood-pressure questionnaire) -----------------------------
bpq_path <- "data/raw/BPQ_J.xpt"
if (!file.exists(bpq_path)) stop("Not found: ", bpq_path)
cat("Using:", bpq_path, "\n\n")

bpq <- haven::read_xpt(bpq_path) |>
  select(SEQN, BPQ020, BPQ040A, BPQ050A)

# 3. Treatment status ----------------------------------------------------------
# BPQ040A / BPQ050A are asked in a chain, so blank does NOT mean "treated".
d <- an |>
  left_join(bpq, by = "SEQN") |>
  mutate(
    status = case_when(
      BPQ050A == 1 ~ "treated",
      BPQ020  == 2 ~ "untreated",  # never diagnosed
      BPQ040A == 2 ~ "untreated",  # diagnosed, no medicine advised
      BPQ050A == 2 ~ "untreated",  # advised, not taking now
      TRUE         ~ "unknown"
    ),
    complete = complete.cases(across(all_of(setdiff(need, "SEQN"))))
  )

cat("Status among all adults in analytic.rds:\n")
print(table(d$status, useNA = "ifany"))

cat("\nStatus among the complete cases:\n")
print(table(d$status[d$complete], useNA = "ifany"))

# 4. What the untreated group looks like --------------------------------------
u <- d |> filter(complete, status == "untreated")
cat("\nUntreated complete cases:", nrow(u), "\n")

res <- tibble(
  group  = c("all complete cases", "untreated complete cases"),
  n      = c(sum(d$complete), nrow(u)),
  mean_sbp = c(mean(d$sbp[d$complete]), mean(u$sbp)),
  share_sbp_ge_130 = c(mean(d$sbp[d$complete] >= 130), mean(u$sbp >= 130)),
  share_sbp_ge_140 = c(mean(d$sbp[d$complete] >= 140), mean(u$sbp >= 140)),
  share_diagnosed  = c(mean(d$hypertension[d$complete] == 1), mean(u$hypertension == 1)),
  mean_age = c(mean(d$age[d$complete]), mean(u$age))
)
print(as.data.frame(res), digits = 3)

cat("\nUntreated, by diagnosis (BPQ020) and SBP >= 130:\n")
print(table(diagnosed = u$hypertension, sbp_ge_130 = u$sbp >= 130))

dir.create("results", showWarnings = FALSE)
write.csv(res, "results/check_untreated.csv", row.names = FALSE)
cat("\nSaved results/check_untreated.csv\n")

# R/check_untreated.R
# One-off check: can we restrict to adults NOT on blood-pressure medication?
# Run from the project root. It only reads data; it changes nothing.

library(dplyr)

if (!requireNamespace("haven", quietly = TRUE)) install.packages("haven")

# 1. Our analytic data (adults, complete cases) --------------------------------
an <- readRDS("data/processed/analytic.rds")
need <- c("SEQN", "sbp", "hypertension", "age", "sex", "race", "education",
          "income_ratio", "bmi", "cholesterol", "sleep", "vigorous_days",
          "smoking", "alcohol", "diabetes")
missing_cols <- setdiff(need, names(an))
if (length(missing_cols) > 0) {
  stop("analytic.rds lacks these columns: ", paste(missing_cols, collapse = ", "),
       "\nColumns present: ", paste(names(an), collapse = ", "))
}

# 2. The BPQ_J file (blood-pressure questionnaire) -----------------------------
bpq_path <- "data/raw/BPQ_J.xpt"
if (!file.exists(bpq_path)) stop("Not found: ", bpq_path)
cat("Using:", bpq_path, "\n\n")

bpq <- haven::read_xpt(bpq_path) |>
  select(SEQN, BPQ020, BPQ040A, BPQ050A)

# 3. Treatment status ----------------------------------------------------------
# BPQ040A / BPQ050A are asked in a chain, so blank does NOT mean "treated".
d <- an |>
  left_join(bpq, by = "SEQN") |>
  mutate(
    status = case_when(
      BPQ050A == 1 ~ "treated",
      BPQ020  == 2 ~ "untreated",  # never diagnosed
      BPQ040A == 2 ~ "untreated",  # diagnosed, no medicine advised
      BPQ050A == 2 ~ "untreated",  # advised, not taking now
      TRUE         ~ "unknown"
    ),
    complete = complete.cases(across(all_of(setdiff(need, "SEQN"))))
  )

cat("Status among all adults in analytic.rds:\n")
print(table(d$status, useNA = "ifany"))

cat("\nStatus among the complete cases:\n")
print(table(d$status[d$complete], useNA = "ifany"))

# 4. What the untreated group looks like --------------------------------------
u <- d |> filter(complete, status == "untreated")
cat("\nUntreated complete cases:", nrow(u), "\n")

res <- tibble(
  group  = c("all complete cases", "untreated complete cases"),
  n      = c(sum(d$complete), nrow(u)),
  mean_sbp = c(mean(d$sbp[d$complete]), mean(u$sbp)),
  share_sbp_ge_130 = c(mean(d$sbp[d$complete] >= 130), mean(u$sbp >= 130)),
  share_sbp_ge_140 = c(mean(d$sbp[d$complete] >= 140), mean(u$sbp >= 140)),
  share_diagnosed  = c(mean(d$hypertension[d$complete] == 1), mean(u$hypertension == 1)),
  mean_age = c(mean(d$age[d$complete]), mean(u$age))
)
print(as.data.frame(res), digits = 3)

cat("\nUntreated, by diagnosis (BPQ020) and SBP >= 130:\n")
print(table(diagnosed = u$hypertension, sbp_ge_130 = u$sbp >= 130))

# 5. Level counts among the untreated (look for rare levels) -------------------
u$high130 <- as.integer(u$sbp >= 130)
for (v in c("diabetes", "sex", "race", "education", "smoking", "alcohol")) {
  cat("\n", v, " among the untreated (n, and share with SBP >= 130):\n", sep = "")
  tab <- u |>
    group_by(level = .data[[v]]) |>
    summarise(n = n(), share_high = round(mean(high130), 3), .groups = "drop")
  print(as.data.frame(tab))
}

cat("\nvigorous_days among the untreated:\n")
print(table(u$vigorous_days))

dir.create("results", showWarnings = FALSE)
write.csv(res, "results/check_untreated.csv", row.names = FALSE)
cat("\nSaved results/check_untreated.csv\n")