# BCC Residual Risk Calculator

## Project Overview

An interactive R Shiny application designed to estimate the probability of residual basal cell carcinoma (BCC) in skin excisions following diagnostic shave biopsy.

## Objectives

- Develop a prototype web-based clinical risk calculator.
- Compare conventional statistical and machine-learning prediction models.
- Provide interactive visualizations of model performance and predictor importance.
- Establish a software framework for future clinical research.

## Dataset

The synthetic dataset comprises 1,000 simulated cases from 10 hypothetical clinical centers, incorporating demographic, clinical, and histopathologic predictors.

No actual patient data were used.

## Repository Contents

- `app.R` — Interactive R Shiny application.
- `train_models.R` — Model development and performance evaluation.
- `synthetic_BCC_residual_dataset.csv` — Synthetic dataset.

## Statistical Methods

- Logistic regression
- Ridge regression
- LASSO regression
- Support vector machines
- Random forest
- Principal component regression
- ROC analysis and calibration
- Permutation-based predictor importance

## Application Features

- Individualized probability estimates
- Interactive predictor selection
- Comparative model performance metrics
- ROC and calibration curves
- Adjusted odds ratios with confidence intervals
- Predictor importance visualization

## Future Directions

A subsequent IRB-approved study will use patient-derived data to develop and validate a clinical prediction model.

## Disclaimer

This application is a research and educational demonstration developed using synthetic data. It has not been clinically validated and must not be used to guide patient care.

## Author

Garth Fraga, MD, MSCR, MSc
