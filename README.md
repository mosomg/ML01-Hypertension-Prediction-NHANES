# Predicting Diagnosed Hypertension from NHANES 2017 to 2018

Group work for Applied Machine Learning and Predictive Modelling 1 (MPM02), HS26, HSLU.
Authors: Michele Mogos, Esteban Pena.
The group has two members because a third member left the programme before the project work started; the lecturer was informed by email on 23.11.2026.

## Context
A county health department can invite only part of its adults for a free blood-pressure
screening. Using NHANES 2017 to 2018 (3,624 adults aged 20 and over, 12 predictors), we fit a
linear model for measured systolic blood pressure and four classifiers (binomial GLM, GAM, SVM,
neural network) for a self-reported hypertension diagnosis. We then test whether any model ranks
undiagnosed adults for invitation better than simply inviting the oldest first.

## Data source
National Health and Nutrition Examination Survey (NHANES) 2017 to 2018, US Centers for Disease
Control and Prevention, National Center for Health Statistics.
https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?BeginYear=2017

Raw files in data/raw/ (SAS transport format, as downloaded):
DEMO_J (demographics, education, income ratio), BPXO_J (oscillometric blood pressure),
BPQ_J (blood-pressure questionnaire, diagnosis and medication), BMX_J (body measures),
TCHOL_J (total cholesterol), DIQ_J (diabetes), SMQ_J (smoking), ALQ_J (alcohol),
PAQ_J (physical activity), SLQ_J (sleep).

## Folders
| Path | Content |
|---|---|
| Mogos_Pena_report.pdf | The report (29 pages) |
| report.Rmd | Source of the report; it only reads saved results and fits no model |
| packages.R | Installs the R packages used |
| R/ | Analysis scripts, run in numeric order (table below) |
| data/raw/ | NHANES raw files |
| data/processed/ | Cleaned data: all adults, analytic sample, model data with train/test split, sample-flow counts |
| docs/decision_log.md | The main analysis decisions and their reasons; scripts cite its row numbers |
| docs/variable_check.txt | Variable check against the NHANES codebooks |
| results/ | Saved tables, predictions, models and figures (below) |

## Scripts (R/)
| Script | What it does | Report section |
|---|---|---|
| 00_theme.R | Common figure style | all |
| functions.R | Shared helper functions (metrics, folds) | all |
| 01_download.R | Downloads the NHANES files into data/raw/ | 2 |
| 02_check_variables.R | Checks variables and codes against the codebooks | 2 |
| 03_clean.R | Merges, recodes and filters to the analytic sample | 2 |
| 04_split.R | 80/20 train/test split and five CV folds (seed 2026) | 2.3 |
| 05_eda.R | Exploratory figures and descriptive tables | 3 |
| 05b_report_figures.R | Final versions of the figures used in the report | 3 to 6 |
| 06_eda_extended.R | Further exploratory checks (interactions, outliers) | 3 |
| 07_model_data.R | Builds the model data set used by all models | 4 to 9 |
| 08_lm_glm.R | Linear model and binomial GLM, candidate models compared by CV | 4, 5 |
| 08b_lm_untreated.R | Linear model refitted on adults without medication | 3.1, 4 |
| 08c_effect_plots.R | Age-by-sex effect curves of the LM and GLM | 4, 5 |
| 08d_cv_spread.R | Fold-by-fold comparisons of the candidate models | 4 to 6 |
| 09_gam.R | GAM with smooth terms, CV against the GLM | 6 |
| 10_SVM.R | Linear and radial SVM, tuning by CV, profiles and importance | 7 |
| 11_NN.R | Neural network, tuning by CV, profiles, comparison of all classifiers | 8 |
| 12_model_comparison.R | Final comparison on the test rows (the only script that uses them) | 9 |
| 12b_screening_pooled.R | Screening check on pooled out-of-fold and test predictions | 9 |

## Results (results/)
| Files | Content |
|---|---|
| table1.csv, descriptive_*.csv, skewness.csv, correlations.csv, excluded_vs_included*.csv, train_vs_test.csv, treatment_among_diagnosed.csv | Descriptive results |
| cv_*.csv | Cross-validation results of all candidate models |
| oof_*.csv | Out-of-fold predictions on the training rows |
| coef_*.csv, gam_*_terms.csv, effects_*.csv, lm_*.csv | Coefficients, smooth terms, effect curves, residual and influence checks |
| svm_*.csv, nn_*.csv, nn_*.txt, scaling_values.csv | SVM and NN details (thresholds, importance, encoding, session info) |
| test_*.csv | Final results on the test rows |
| screening_pooled*.csv | Screening results with bootstrap intervals |
| session_info.txt | R and package versions used |
| models/ | Fitted final models (.rds) |
| figures/ | Exploratory figures; figures/report/ holds the figures used in the report |

## How to reproduce
1. Open the project folder in R and run packages.R. Rendering the PDF also needs LaTeX: if you have none, run tinytex::install_tinytex() once.
2. Run the scripts in R/ in numeric order (00_theme.R and functions.R are loaded by the others).
3. Render the report: rmarkdown::render("report.Rmd", output_format = "pdf_document")