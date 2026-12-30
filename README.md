# Impact of Missing Data Imputation on Super Learner Performance and Its Oracle Properties under Missingness, Data Contamination, and Deployment Shift.

This repository contains the R implementation of a Monte Carlo simulation study examining how seven imputation methods affect Super Learner predictions, clinical net benefit, ensemble weights and empirical oracle behaviour.

The study asks two related questions. How accurately does each method reconstruct missing predictor values? How well does the resulting ensemble predict diabetes when some predictors are also missing at deployment?

## Study design

The simulation uses the [Pima Indians Diabetes dataset](https://github.com/estepi/kaggle/blob/master/diabetes.csv) as its empirical source. Zeros in glucose, blood pressure, skin thickness, insulin and BMI were recoded as missing. This left 392 complete records from the original 768. Classification and regression trees in `synthpop` generated a new synthetic sample for each replication.

| Design element | Specification |
|---|---|
| Independent Monte Carlo replications | 100 |
| Synthetic observations per replication | 2,000 |
| Outcome-stratified split | 1,600 development and 400 deployment observations |
| Missingness mechanism | Missing at random (MAR), driven by observed age and number of pregnancies |
| Target missingness among eligible predictors | 5%, 15%, 30%, 45%, 50% and 60% |
| Contamination | O0, none · O1, 5% gross outliers · O2, 10% gross outliers · O3, 5% disguised zeros |
| Conditions per replication | 7 methods × 6 missingness levels × 4 contamination conditions = 168 |
| Total | 16,800 fitted ensembles and 50,400 deployment evaluations, excluding the clean benchmark |

The same synthetic sample supports all conditions within a replication. Comparisons are paired within replications. The 100 replications are the independent units for Monte Carlo uncertainty estimates.

## Imputation methods

| Method | Approach |
|---|---|
| Median | Replace missing values with the observed variable median |
| NNS | Nonlinear Nonparametric Statistics-based imputation |
| Hot-Deck | Replace missing values with observed donor values |
| missForest | Iterative random forest imputation |
| IRMI | Stabilised iterative robust model-based imputation with a non-robust fallback |
| EM-PCA | Regularised expectation-maximisation principal component analysis |
| NPCoImp | Nonparametric copula-based imputation |

The original robust IRMI implementation is retained for sensitivity analysis. At development missingness of 45%, 50% and 60%, every IRMI dataset required the fallback. Results at these levels therefore describe the fallback procedure. For EM-PCA, selecting zero components corresponds to mean-based reconstruction and is distinct from a convergence failure.

## Super Learner and deployment

The candidate library comprises `SL.mean`, `SL.glm`, `SL.glmnet`, `SL.earth`, `SL.ranger`, `SL.xgboost` and `SL.ksvm`. Stratified ten-fold cross-validation supplies predictions for estimating the ensemble weights using logarithmic loss.

| Setting | Predictors at deployment | Purpose |
|---|---|---|
| B1 | Complete, with clean development and deployment data | Reference for clean-data performance and ensemble weights |
| D0 | Complete, retaining each run's experimental conditions | Paired baseline for deployment deterioration and oracle transfer |
| D1 | Missingness matches the development proportion | Evaluate persistent missingness |
| D2 | Missingness fixed at 50% | Evaluate a common deployment burden across development conditions |

D1 and D2 coincide when development missingness is 50%. Their paired results at this level provide an internal consistency check.

## Outcomes

- **Predictive performance** — AUC, Brier score, scaled Brier score, logarithmic loss, calibration-in-the-large and calibration slope.
- **Deployment deterioration** — paired changes from D0 to D1 and D2. Positive AUC loss and Brier score increases indicate poorer performance.
- **Clinical utility** — decision curves, net benefit at 20% and 30% risk thresholds, and mean net benefit across seven thresholds from 10% to 40%.
- **Ensemble behaviour** — total variation distance from B1 weights, dominant learner retention, active learner count, empirical oracle gap and oracle transfer.
- **Reconstruction accuracy** — normalised root mean squared error (NRMSE) on artificially masked values and direction-adjusted Spearman correlations with prediction metrics under D1.

The **empirical oracle** is the individual candidate with the lowest logarithmic loss in a given evaluation setting. The gap equals the ensemble loss minus that candidate's loss. Negative gaps favour Super Learner. Oracle transfer records whether the same candidate achieved the lowest loss in development and deployment.

## Reproducing the analysis

### 1. Prepare the R environment

Run R from the project directory. The following command installs missing core packages used in the simulation and analysis. Check the package imports in the scripts for any additional dependencies.

```r
packages <- c(
  "synthpop", "NNS", "VIM", "missForest", "CoImp", "SuperLearner",
  "glmnet", "earth", "ranger", "xgboost", "kernlab", "lme4", "lmerTest",
  "emmeans", "dplyr", "tidyr", "ggplot2", "tibble", "scales"
)

needed <- setdiff(packages, rownames(installed.packages()))

if (length(needed)) install.packages(needed)
```

### 2. Choose a starting point

If you already have `analysis_ready_data_V2.rds`, go directly to step 3. To regenerate the results from source, follow the original simulation workflow below. The filenames identify intermediate outputs and do not imply that large result files are distributed with the repository.

1. Download the linked CSV and set the input, output and checkpoint paths for your machine. Check the parallel worker count against available memory.
2. Run the original six-method simulation (V1) using master seed `1206`. Combine the replication outputs into `MI6_Combined_Results.rds`.
3. Run the revised simulation (V2) for stabilised IRMI and EM-PCA using the corresponding replication seeds. Combine the outputs into `MI6_V2_Combined_Results.rds`.
4. Run `MERGE_V1_V2_RESULTS.R`. Check the replication IDs, shared condition seeds, realised missingness and contamination summaries before accepting the merge. The merge retains five original methods, replaces IRMI and adds EM-PCA. It preserves the original IRMI results separately.
5. Run `analysis_ready_data_Extraction_V2.R` on `MI6_Combined_Results_V2.rds` to prepare the analysis datasets.


### 3. Generate the thesis results

Run the Chapter 4 analysis in order, beginning with validation and the B1 benchmark. The subsequent analyses cover predictive performance, deployment deterioration, clinical utility, ensemble behaviour and reconstruction accuracy.

Record `sessionInfo()` alongside the outputs so package and R versions can be compared across runs.

```r
sessionInfo()
```

## Selected findings

Across the simulation conditions, mean AUC was **0.8730 under D0**, **0.8415 under D1** and **0.8185 under D2**. Median imputation had the smallest average deployment AUC loss. missForest had the lowest mean variable-level NRMSE and the highest mean net benefit in each deployment scenario.

Mean total variation distance from the clean benchmark increased from 0.1557 at 5% missingness to 0.4193 at 60%. Oracle transfer also declined under D0, which shows why a complete-predictor deployment baseline matters when interpreting changes under D1 and D2.

## Interpretation and scope

The findings depend on the complete-case subset, synthesis procedure and simulated missingness mechanisms. Some multivariate imputers used batches of deployment predictors, excluding deployment outcomes. Their results may differ when patients are processed individually.

Development performance uses the same out-of-fold predictions that informed the ensemble weights. This can favour the ensemble in development. The observed oracle gaps are finite-sample comparisons and do not establish a theoretical oracle guarantee.

This repository supports methodological research. The simulation does not validate a diabetes prediction tool for clinical use.
