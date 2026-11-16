# 03_clean.R
# Merges the NHANES 2017-2018 files, defines the outcome and predictors, and saves
# the analysis data set. Run after 01_download.R:  source("R/03_clean.R")
# NOTE: this script writes analytic.rds WITHOUT the columns 'set' and 'fold'.
# Always run 04_split.R straight afterwards.

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
library(haven)
library(dplyr)

# ---- 1. Read the files (only the columns we need) ---------------------------
read_vars <- function(file, vars) {
  d <- read_xpt(file.path("data/raw", paste0(file, ".xpt")))
  d <- as.data.frame(d)[, vars, drop = FALSE]
  d[] <- lapply(d, as.numeric)   # drops the label attributes
  d
}

demo  <- read_vars("DEMO_J",  c("SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH3", "DMDEDUC2",
                               "INDFMPIR", "WTMEC2YR", "SDMVPSU", "SDMVSTRA"))
bpq   <- read_vars("BPQ_J",   c("SEQN", "BPQ020"))
bpxo  <- read_vars("BPXO_J",  c("SEQN", "BPXOSY1", "BPXOSY2", "BPXOSY3"))
bmx   <- read_vars("BMX_J",   c("SEQN", "BMXBMI", "BMXWAIST"))
tchol <- read_vars("TCHOL_J", c("SEQN", "LBXTC"))
slq   <- read_vars("SLQ_J",   c("SEQN", "SLD012"))
paq   <- read_vars("PAQ_J",   c("SEQN", "PAQ650", "PAQ655"))
smq   <- read_vars("SMQ_J",   c("SEQN", "SMQ020", "SMQ040"))
alq   <- read_vars("ALQ_J",   c("SEQN", "ALQ111", "ALQ121"))
diq   <- read_vars("DIQ_J",   c("SEQN", "DIQ010"))

raw <- Reduce(function(a, b) left_join(a, b, by = "SEQN"),
              list(demo, bpq, bpxo, bmx, tchol, slq, paq, smq, alq, diq))

# ---- 2. Keep a record of how many people remain at each step -----------------
n_flow <- data.frame(step = character(), n = integer())
log_n <- function(label, d) {
  n_flow <<- rbind(n_flow, data.frame(step = label, n = nrow(d)))
}
log_n("All NHANES 2017-2018 participants", raw)

# ---- 3. Adults, outcome, predictors ------------------------------------------
d <- raw |> filter(RIDAGEYR >= 20)
log_n("Adults aged 20 and over", d)

d <- d |>
  mutate(
    hypertension = case_when(BPQ020 == 1 ~ 1, BPQ020 == 2 ~ 0, TRUE ~ NA_real_),
    sbp = rowMeans(cbind(BPXOSY1, BPXOSY2, BPXOSY3), na.rm = TRUE),
    vigorous_days = case_when(PAQ650 == 2 ~ 0,
                              PAQ650 == 1 & PAQ655 %in% 1:7 ~ PAQ655,
                              TRUE ~ NA_real_),
    smoking = case_when(SMQ020 == 2 ~ "Never",
                        SMQ020 == 1 & SMQ040 == 3 ~ "Former",
                        SMQ020 == 1 & SMQ040 %in% c(1, 2) ~ "Current",
                        TRUE ~ NA_character_),
    alcohol = case_when(ALQ111 == 2 ~ "None",
                        ALQ121 == 0 ~ "None",
                        ALQ121 %in% 6:10 ~ "Light",
                        ALQ121 %in% 1:5 ~ "Regular",
                        TRUE ~ NA_character_),
    diabetes = case_when(DIQ010 == 1 ~ "Yes",
                         DIQ010 %in% c(2, 3) ~ "No",
                         TRUE ~ NA_character_)
  ) |>
  mutate(sbp = ifelse(is.nan(sbp), NA_real_, sbp))

analytic_all <- d |>
  transmute(
    SEQN, hypertension, sbp,
    age = RIDAGEYR,
    sex = factor(RIAGENDR, levels = 1:2, labels = c("Male", "Female")),
    race = factor(RIDRETH3, levels = c(1, 2, 3, 4, 6, 7),
                  labels = c("Mexican American", "Other Hispanic", "NH White",
                             "NH Black", "NH Asian", "Other/multiracial")),
    education = factor(DMDEDUC2, levels = 1:5,
                       labels = c("Below 9th grade", "9-11th grade", "High school/GED",
                                  "Some college/AA", "College graduate+")),
    income_ratio = INDFMPIR,
    bmi = BMXBMI,
    waist = BMXWAIST,
    cholesterol = LBXTC,
    sleep = SLD012,            # codes 2 and 14 mean "under 3" and "14 or more" hours
    vigorous_days,
    smoking = factor(smoking, levels = c("Never", "Former", "Current")),
    alcohol = factor(alcohol, levels = c("None", "Light", "Regular")),
    diabetes = factor(diabetes, levels = c("No", "Yes")),
    weight = WTMEC2YR, psu = SDMVPSU, strata = SDMVSTRA
  )

# Waist must be complete (so the sample stays at 3,624 people), but it is NOT used
# as a predictor in the models: r = 0.90 with BMI (decision 9 in the feasibility study).
predictors <- c("age", "sex", "race", "education", "income_ratio", "bmi", "waist",
                "cholesterol", "sleep", "vigorous_days", "smoking", "alcohol",
                "diabetes")

cat("\nMissing values per predictor among all adults:\n")
print(colSums(is.na(analytic_all[, predictors])))

# ---- 4. Complete cases --------------------------------------------------------
a <- analytic_all
a <- a[!is.na(a$hypertension), ]
log_n("with a yes/no answer on diagnosed hypertension", a)
a <- a[!is.na(a$sbp), ]
log_n("with a systolic blood pressure reading", a)
a <- a[complete.cases(a[, predictors]), ]
log_n("with all 13 predictors complete (final sample)", a)

cat("\nHow many people remain at each step:\n")
print(n_flow)
cat("\nHypertension in the final sample (0 = no, 1 = yes):\n")
print(table(a$hypertension))
print(round(prop.table(table(a$hypertension)), 3))
cat("\nSummary of the final sample:\n")
print(summary(a))

# ---- 5. Save -------------------------------------------------------------------
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
saveRDS(a, "data/processed/analytic.rds")
write.csv(a, "data/processed/analytic.csv", row.names = FALSE)
write.csv(n_flow, "data/processed/n_flow.csv", row.names = FALSE)
saveRDS(analytic_all, "data/processed/adults_all.rds")   # all adults, before the complete-case filter
message("Saved to data/processed/")
