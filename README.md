# Nutrigenomics of Mexican Diet and Metabolic Health 🥗🧬

An advanced Machine Learning pipeline for predicting metabolic and hepatic outcomes based on dietary patterns and Genetic Risk Scores (GRS) in the Mexican population.

## Project Overview
This project investigates the intersection between the **Mexican diet**, genetic predisposition, and metabolic health. It implements a sophisticated Machine Learning workflow to predict the risk of high Fatty Liver Index (FLI) using a combination of clinical variables and a 6-SNP Genetic Risk Score (GRS). The analysis includes longitudinal data over 24 weeks to assess the impact of dietary interventions.

## Key Features
- **Integrative Genetic Risk Scoring (GRS):** Calculation of a weighted GRS based on 6 key SNPs involved in hepatic and metabolic pathways (PNPLA3, FTO, LDLR, etc.).
- **Predictive Modeling:**
    - Implementation of **Ridge Logistic Regression** to handle multi-collinearity among genetic and clinical predictors.
    - **Repeated Stratified 5-fold Cross-Validation** (100 repetitions) for robust performance estimation.
- **Model Calibration & Validation:**
    - Performance metrics: AUC-ROC, Brier Score, and Platt scaling for probability recalibration.
    - Advanced calibration plots and BCa Bootstrap CI for AUC validation.
- **Longitudinal Assessment:** Analysis of changes (Δ) in hepatic markers (ALT, AST, GGT, APRI) over a 24-week intervention period.
- **High-Impact Visualizations:**
    - **Nature-style Multi-panel Figures:** Integrated ROC curves, Violin plots, and Coefficient maps.
    - **Forest Plots:** Visualization of Cohen's d effect sizes for metabolic markers.
    - **Table One Generation:** Automated creation of publication-quality baseline characteristics tables.

## Directory Structure
- `MexicanDiet_Nutrigenomics_ML.R`: Core pipeline for GRS calculation, Ridge modeling, and longitudinal analysis.
- `README.md`: Project documentation and methodology overview.

## Requirements
- **R** (Version 4.0+)
- Key Libraries: `glmnet`, `pROC`, `tidyverse`, `haven`, `openxlsx`, `vioplot`, `rms`, `boot`.

## Usage
1. Provide the master clinical and genomic dataset (SPSS/SAV format).
2. Configure the SNP mapping and outcome variables in the script header.
3. Run the ML pipeline to generate the GRS model, performance metrics, and publication-quality figures.

## Author
- **Leal-Mercado L.**
- *Bioinformatics and Nutritional Genomics Researcher*

---
*Note: This project demonstrates the application of state-of-the-art Machine Learning to personalized nutrition and genomic medicine.*
