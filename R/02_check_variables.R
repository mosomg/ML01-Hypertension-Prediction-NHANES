# 02_check_variables.R
# Checks that the variables we plan to use exist in the downloaded 2017-2018 files,
# and lists what the smoking, alcohol and diabetes files offer.
# Output is printed and saved to docs/variable_check.txt.
# Run after 01_download.R:  source("R/02_check_variables.R")

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))
library(haven)

# Variables we expect, per file (taken from the CDC 2017-March 2020 codebooks;
# this script confirms them for 2017-2018)
expected <- list(
  DEMO_J  = c("SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "RIDRETH3", "DMDEDUC2",
              "INDFMPIR", "WTMEC2YR", "SDMVPSU", "SDMVSTRA"),
  BPQ_J   = c("SEQN", "BPQ020"),
  BPXO_J  = c("SEQN", "BPXOSY1", "BPXOSY2", "BPXOSY3", "BPXODI1", "BPXODI2", "BPXODI3"),
  BMX_J   = c("SEQN", "BMXBMI", "BMXWAIST"),
  TCHOL_J = c("SEQN", "LBXTC"),
  SLQ_J   = c("SEQN", "SLD012", "SLD013"),
  PAQ_J   = c("SEQN", "PAQ650", "PAQ655")
)

# Files whose variables we have not chosen yet: list everything they contain
browse <- c("SMQ_J", "ALQ_J", "DIQ_J")

# Variables whose value codes we want to see
show_values <- c("RIAGENDR", "RIDRETH1", "RIDRETH3", "DMDEDUC2", "BPQ020",
                 "PAQ650", "PAQ655", "SLD012")

out <- character()
add <- function(...) out <<- c(out, paste0(...))

label_of <- function(x) {
  lab <- attr(x, "label")
  if (is.null(lab)) "" else as.character(lab)
}

for (f in names(expected)) {
  path <- file.path("data/raw", paste0(f, ".xpt"))
  if (!file.exists(path)) {
    add("== ", f, ": FILE MISSING"); add(""); next
  }
  d <- read_xpt(path)
  add("== ", f, ": ", nrow(d), " rows, ", ncol(d), " columns")
  missing_vars <- setdiff(expected[[f]], names(d))
  if (length(missing_vars) > 0) {
    add("   MISSING VARIABLES: ", paste(missing_vars, collapse = ", "))
  }
  for (v in intersect(expected[[f]], names(d))) {
    add(sprintf("   %-9s %-58s NA = %d", v, substr(label_of(d[[v]]), 1, 58),
                sum(is.na(d[[v]]))))
  }
  for (v in intersect(show_values, names(d))) {
    add("   values of ", v, ":")
    tab <- capture.output(print(table(d[[v]], useNA = "ifany")))
    out <- c(out, paste0("      ", tab))
  }
  add("")
}

for (f in browse) {
  path <- file.path("data/raw", paste0(f, ".xpt"))
  if (!file.exists(path)) {
    add("== ", f, ": FILE MISSING"); add(""); next
  }
  d <- read_xpt(path)
  add("== ", f, ": ", nrow(d), " rows. All variables:")
  for (v in names(d)) {
    add(sprintf("   %-9s %s", v, substr(label_of(d[[v]]), 1, 80)))
  }
  add("")
}

dir.create("docs", showWarnings = FALSE)
writeLines(out, "docs/variable_check.txt")
cat(out, sep = "\n")
message("Saved to docs/variable_check.txt")