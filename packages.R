# packages.R
# Installs every R package the project needs. Run once per computer:
#   source("packages.R")
# Run it from the project folder (the folder that contains this file).

options(repos = c(CRAN = "https://cloud.r-project.org"))

# Use a personal library, because the system library is not writable without admin rights
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib)) {
  dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(user_lib, .libPaths()))
}

needed <- c(
  "haven",      # read NHANES .xpt files
  "dplyr",      # data wrangling
  "tidyr",
  "ggplot2",    # graphics
  "mgcv",       # GAM
  "e1071",      # SVM
  "nnet",       # neural network
  "pROC",       # ROC curves and AUC
  "knitr",      # report
  "rmarkdown",
  "tinytex"     # LaTeX for the PDF report
)

missing_pkgs <- setdiff(needed, rownames(installed.packages()))
if (length(missing_pkgs) > 0) {
  message("Installing: ", paste(missing_pkgs, collapse = ", "))
  install.packages(missing_pkgs)
} else {
  message("All packages are already installed.")
}