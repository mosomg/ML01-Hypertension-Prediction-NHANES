# Decision log

Main analysis decisions, in the order they were taken.
All choices were made on the training rows; the test rows were used once, in R/12_model_comparison.R.

| # | Decision | Reason | Where |
|---|---|---|---|
| 1 | Use NHANES 2017 to 2018, adults aged 20 and over with complete model variables (3,624 of 5,569) | One cycle with one blood-pressure device; size fits the course rules | 03_clean.R, report 2.1 |
| 2 | Two tracks: the LM models measured SBP, the classifiers model the self-reported diagnosis; metrics are never compared across tracks | The two responses measure different things (46% of diagnosed adults measure below 130 mmHg) | report 1, 3.1 |
| 3 | SBP = mean of the available oscillometric readings | Averaging reduces within-visit noise | 03_clean.R |
| 4 | 12 predictors: age, sex, race, education, income ratio, BMI, cholesterol, sleep, vigorous days, smoking, alcohol, diabetes | Demographic, social, lifestyle and clinical factors linked to blood pressure; within the 10 to 20 the brief asks for | functions.R |
| 5 | Waist is required but not a predictor | Correlates 0.91 with BMI, which would make coefficients unstable | functions.R, report 2.2 |
| 6 | Coding: age top-coded at 80; borderline diabetes counts as no; alcohol None/Light/Regular; smoking Never/Former/Current | Follows the NHANES questionnaires | 03_clean.R |
| 7 | Blood-pressure medication is never a predictor; used only in a sensitivity check | Taking medicine implies a diagnosis (leakage) | 08b_lm_untreated.R |
| 8 | No survey weights | Results describe this sample, not national rates; stated as a limitation | report 2.1, 10 |
| 9 | Outliers are kept | Values are physiologically plausible; removing them would flatter the models | 08_lm_glm.R |
| 10 | One 80/20 train/test split stratified by outcome, five stratified CV folds, seed 2026, shared by all models | Fair comparison on the same rows | 04_split.R |
| 11 | LM response is log(SBP) | Residuals closer to normal (skewness 0.18 against 0.62) | 07_model_data.R |
| 12 | Reference levels: NH White for race, lowest level for the other categories | Effects compare with the largest group | 07_model_data.R |
| 13 | Natural splines for age and BMI (LM, GLM); GAM smooths for age, BMI, cholesterol and sleep; vigorous days linear | Curved effects seen in the exploration; vigorous days has only 8 values, three quarters zero | 08_lm_glm.R, 09_gam.R |
| 14 | Interactions age x sex, age x diabetes and BMI x age tested by CV, kept only if CV supports them | Suggested by the exploration, not assumed | 08_lm_glm.R, 09_gam.R |
| 15 | Selection rule: simplest candidate within 0.0005 RMSE (LM, log scale) or 0.001 log loss (GLM, GAM) of the best | Refined after the first run, because differences this small are noise | 08_lm_glm.R, 09_gam.R |
| 16 | Classifiers selected and compared by log loss, with AUC and Brier score; thresholds (Youden) chosen on out-of-fold predictions only | Screening ranks people by probability, so the probabilities themselves are judged | 08 to 12 |
| 17 | SVM and NN tuned on the same folds, scaling estimated within each fold; NN averages 3 restarts | No leakage; less dependence on one random start | 10_SVM.R, 11_NN.R |
| 18 | Screening check: remove adults with a known diagnosis, rank the rest, invite the top 10/20/30%, count measured SBP of 140 (and 130) mmHg or more; baselines random, oldest first, age and sex | The client's question; a county can remove known diagnoses from records or with one question; a model must beat simple rules to be worth using | 12_model_comparison.R |
| 19 | Pool out-of-fold training predictions with the test predictions for the screening check, with bootstrap intervals | The test rows alone hold only 53 undiagnosed adults with high pressure | 12b_screening_pooled.R |
| 20 | Questionnaire-only versions of the GLM and LM (without BMI and cholesterol) | A county has no examination data before inviting; tests whether a longer questionnaire adds anything to age | 12b_screening_pooled.R |
| 21 | County view: oldest first among all adults, and contacts needed to fill the slots after the diagnosis question | Shows what removing known diagnoses is worth (27.9 against 10.4 per 100) and what it costs (1,123 contacts for 450 slots) | 12b_screening_pooled.R, report 9.2 |