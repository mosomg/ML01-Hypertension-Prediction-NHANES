# 01_download.R
# Downloads the NHANES 2017-2018 ("J") files from the CDC into data/raw/.
# Run from the project folder:  source("R/01_download.R")
# Already downloaded files are skipped, so the script is safe to run twice.

stopifnot("Run this from the project folder (the one containing packages.R)" =
            file.exists("packages.R"))

base_url <- "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/"

files <- c(
  "DEMO_J",   # demographics: age, sex, race, education, income ratio, survey weights
  "BPQ_J",    # blood pressure questionnaire: BPQ020 = ever told high blood pressure
  "BPXO_J",   # oscillometric blood pressure readings (response of the linear model)
  "BMX_J",    # body measures: BMI, waist circumference
  "TCHOL_J",  # total cholesterol
  "SLQ_J",    # sleep
  "PAQ_J",    # physical activity
  "SMQ_J",    # smoking
  "ALQ_J",    # alcohol
  "DIQ_J"     # diabetes
)

dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
options(timeout = 300,
        HTTPUserAgent = "Mozilla/5.0 (Windows NT 10.0; Win64; x64)")

download_one <- function(f) {
  dest <- file.path("data/raw", paste0(f, ".xpt"))
  if (file.exists(dest) && file.size(dest) > 0) return("already there")
  res <- tryCatch(
    suppressWarnings(download.file(paste0(base_url, f, ".xpt"), dest,
                                   mode = "wb", quiet = TRUE)),
    error = function(e) 1L
  )
  ok <- identical(as.integer(res), 0L) && file.exists(dest) && file.size(dest) > 0
  if (ok) {
    "downloaded"
  } else {
    if (file.exists(dest)) file.remove(dest)
    "FAILED"
  }
}

status <- vapply(files, download_one, character(1))
result <- data.frame(file = files, status = unname(status))
print(result)

if (any(result$status == "FAILED")) {
  stop("Some files could not be downloaded: ",
       paste(result$file[result$status == "FAILED"], collapse = ", "),
       ". Send the table above to the team before going on.")
}
message("All files are in data/raw/.")