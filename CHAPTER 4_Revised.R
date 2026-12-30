# ============================================================
# PROJECT MI6
# CHAPTER FOUR: STATISTICAL ANALYSIS
# VERSION 2 - REVISIONS
# ============================================================

rm(list = ls())
gc()
# ============================================================
# SECTION 0: INITIAL SETUP
# ============================================================

tictoc::tic()

# ------------------------------------------------------------
# 0.1 LOAD PACKAGES
# ------------------------------------------------------------

library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(scales)
library(stringr)
library(forcats)
library(patchwork)



# ------------------------------------------------------------
# 0.2 GENERAL SETTINGS
# ------------------------------------------------------------

# options(digits = 6, scipen = 999)

alpha <- 0.05

confidence_level <- 0.95


# ------------------------------------------------------------
# 0.3 IMPORT ANALYSIS-READY DATA
# ------------------------------------------------------------

analysis_ready_data_V2 <- readRDS("analysis_ready_data_V2.rds")


# ------------------------------------------------------------
# 0.4 EXPERIMENTAL DESIGN
# ------------------------------------------------------------

method_levels <- c("Median",
                   "NNS",
                   "HotDeck",
                   "missForest",
                   "IRMI",
                   "EMPCA",
                   "NPCoImp")

missing_levels <- c("M5", "M15", "M30", "M45", "M50", "M60")
contamination_levels <- c("O0", "O1", "O2", "O3")
scenario_levels <- c("Development", "D0", "D1", "D2")
n_replications <- 100L

n_conditions <- length(method_levels) *
  length(missing_levels) *
  length(contamination_levels)

total_conditions <- n_replications * n_conditions







# ============================================================
# SECTION 4.2: SIMULATION COMPLETION AND VALIDATION
# ============================================================

# ------------------------------------------------------------
# 4.2.1 Expected and observed experimental conditions
# ------------------------------------------------------------

expected_grid <- expand_grid(
  Rep = seq_len(n_replications), Method = method_levels,
  MissingLabel = missing_levels, Contamination = contamination_levels
)

design_keys <- c("Rep", "Method", "MissingLabel", "Contamination")

successful_conditions <- analysis_ready_data_V2$Objective1_D0 %>%
  transmute(Rep = as.integer(as.character(Rep)), Method = as.character(Method),
            MissingLabel = as.character(MissingLabel), Contamination = as.character(Contamination))

failed_conditions <- analysis_ready_data_V2$MethodFailures %>%
  transmute(Rep = as.integer(as.character(Rep)), Method = as.character(Method),
            MissingLabel = as.character(MissingLabel), Contamination = as.character(Contamination))

observed_grid <- bind_rows(successful_conditions, failed_conditions)


# ------------------------------------------------------------
# 4.2.2 Check completeness and uniqueness of experimental design
# ------------------------------------------------------------

unaccounted_conditions <- anti_join(expected_grid, observed_grid, by = design_keys)

unexpected_conditions <- anti_join(observed_grid, expected_grid, by = design_keys)

duplicate_conditions <- observed_grid %>%
  dplyr::count(Rep, Method, MissingLabel, Contamination) %>%
  filter(n > 1)


# ------------------------------------------------------------
# 4.2.3 Simulation completion by imputation method
# ------------------------------------------------------------

table_42_completion <- expected_grid %>%
  dplyr::count(Method, name = "Expected") %>%
  left_join(successful_conditions %>% dplyr::count(Method, name = "Successful"), by = "Method") %>%
  left_join(failed_conditions %>% dplyr::count(Method, name = "Failed"), by = "Method") %>%
  mutate(Successful = replace_na(Successful, 0L), Failed = replace_na(Failed, 0L),
         Completion_Rate = round(100 * Successful / Expected, 2),
         Failure_Rate = round(100 * Failed / Expected, 2),
         Method = factor(Method, levels = method_levels)) %>%
  arrange(Method) %>%
  mutate(Method = as.character(Method))

table_42_completion <- bind_rows(
  table_42_completion,
  table_42_completion %>%
    summarise(Method = "Total", Expected = sum(Expected), Successful = sum(Successful),
              Failed = sum(Failed), Completion_Rate = round(100 * Successful / Expected, 2),
              Failure_Rate = round(100 * Failed / Expected, 2))
)

cat("\n===== SIMULATION COMPLETION BY METHOD =====\n")

table_42_completion |> data.frame()


# ------------------------------------------------------------
# 4.2.4 Validate experimental conditions within replications
# ------------------------------------------------------------

replication_validation <- observed_grid %>%
  group_by(Rep) %>%
  summarise(Conditions = n(), Methods = n_distinct(Method),
            Missingness_Levels = n_distinct(MissingLabel),
            Contamination_Levels = n_distinct(Contamination), .groups = "drop")

replication_summary <- replication_validation %>%
  summarise(Total_Replications = n(),
            Minimum_Conditions = min(Conditions), Maximum_Conditions = max(Conditions),
            Minimum_Methods = min(Methods), Maximum_Methods = max(Methods),
            Minimum_Missingness_Levels = min(Missingness_Levels),
            Maximum_Missingness_Levels = max(Missingness_Levels),
            Minimum_Contamination_Levels = min(Contamination_Levels),
            Maximum_Contamination_Levels = max(Contamination_Levels))

cat("\n===== REPLICATION VALIDATION =====\n")

replication_summary |> data.frame()


# ------------------------------------------------------------
# 4.2.5 Validate Super Learner weights and library consistency
# ------------------------------------------------------------

weight_validation <- analysis_ready_data_V2$Objective4_Weights %>%
  group_by(Rep, ConditionKey) %>%
  summarise(Number_of_Weights = n(), Number_of_Learners = n_distinct(LearnerShort),
            Learner_Library = paste(sort(unique(as.character(LearnerShort))), collapse = ", "),
            Weight_Sum = sum(Weight), Minimum_Weight = min(Weight),
            Maximum_Weight = max(Weight), Nonfinite_Weights = sum(!is.finite(Weight)),
            .groups = "drop")

weight_summary <- weight_validation %>%
  summarise(Total_Weight_Vectors = n(),
            Distinct_Learner_Libraries = n_distinct(Learner_Library),
            Minimum_Learners = min(Number_of_Learners),
            Maximum_Learners = max(Number_of_Learners),
            Minimum_Weight = min(Minimum_Weight),
            Maximum_Weight = max(Maximum_Weight),
            Maximum_Weight_Sum_Deviation = max(abs(Weight_Sum - 1)),
            Invalid_Weight_Vectors = sum(Number_of_Weights != 7 | Number_of_Learners != 7 |
                                           Nonfinite_Weights > 0 | abs(Weight_Sum - 1) > 1e-8 |
                                           Minimum_Weight < -1e-8 | Maximum_Weight > 1 + 1e-8))

cat("\n===== SUPER LEARNER WEIGHT VALIDATION =====\n")

weight_summary |> data.frame()


# ------------------------------------------------------------
# 4.2.6 Validate D0 deployment completeness
# ------------------------------------------------------------

d0_validation <- analysis_ready_data_V2$Objective1_D0 %>%
  summarise(Total_Conditions = n(),
            Maximum_Eligible_Missingness = max(RealizedEligible_D0),
            Maximum_Overall_Missingness = max(RealizedOverall_D0),
            Conditions_With_Missingness = sum(RealizedEligible_D0 != 0 | RealizedOverall_D0 != 0))

cat("\n===== D0 COMPLETENESS VALIDATION =====\n")

d0_validation |> data.frame()


# ------------------------------------------------------------
# 4.2.7 Validate deployment scenario completeness
# ------------------------------------------------------------

deployment_validation <- analysis_ready_data_V2$Objective2_Raw %>%
  group_by(Rep, ConditionKey) %>%
  summarise(Number_of_Rows = n(), Number_of_Scenarios = n_distinct(Scenario),
            Complete_Scenarios = setequal(as.character(Scenario), c("D0", "D1", "D2")),
            .groups = "drop")

deployment_summary <- deployment_validation %>%
  summarise(Total_Conditions = n(),
            Complete_Conditions = sum(Complete_Scenarios & Number_of_Rows == 3),
            Incomplete_Conditions = sum(!Complete_Scenarios | Number_of_Rows != 3))

cat("\n===== DEPLOYMENT SCENARIO VALIDATION =====\n")

deployment_summary |> data.frame()


# ------------------------------------------------------------
# 4.2.8 Overall simulation validation
# ------------------------------------------------------------

table_42_validation <- tibble(
  
  Validation_Check = c(
    "Monte Carlo replications",
    "Imputation methods",
    "Missingness proportions",
    "Contamination conditions",
    "Total planned conditions",
    "Total accounted conditions",
    "Unaccounted conditions",
    "Unexpected conditions",
    "Duplicated conditions",
    "Replications with incorrect condition counts",
    "Failures outside EM-PCA",
    "Distinct Super Learner libraries",
    "Total ensemble weight vectors",
    "Invalid ensemble weight vectors",
    "D0 conditions with induced missingness",
    "Conditions with complete deployment scenarios",
    "Incomplete deployment scenario sets"
  ),
  
  Expected = c(
    n_replications, length(method_levels), length(missing_levels),
    length(contamination_levels), total_conditions, total_conditions,
    0, 0, 0, 0, 0, 1, nrow(successful_conditions), 0, 0,
    nrow(successful_conditions), 0
  ),
  
  Observed = c(
    n_distinct(observed_grid$Rep),
    n_distinct(observed_grid$Method),
    n_distinct(observed_grid$MissingLabel),
    n_distinct(observed_grid$Contamination),
    nrow(expected_grid),
    nrow(observed_grid),
    nrow(unaccounted_conditions),
    nrow(unexpected_conditions),
    nrow(duplicate_conditions),
    sum(replication_validation$Conditions != n_conditions),
    sum(failed_conditions$Method != "EMPCA"),
    weight_summary$Distinct_Learner_Libraries,
    weight_summary$Total_Weight_Vectors,
    weight_summary$Invalid_Weight_Vectors,
    d0_validation$Conditions_With_Missingness,
    deployment_summary$Complete_Conditions,
    deployment_summary$Incomplete_Conditions
  )
  
) %>%
  mutate(Status = if_else(!is.na(Observed) & Observed == Expected, "PASS", "FAIL"))

cat("\n===== OVERALL SIMULATION VALIDATION =====\n")

table_42_validation |> data.frame()


# ------------------------------------------------------------
# 4.2.9 Organise Section 4.2 results
# ------------------------------------------------------------

section_42_results <- list(
  Simulation_Completion = table_42_completion,
  Simulation_Validation = table_42_validation,
  Replication_Summary = replication_summary,
  Weight_Summary = weight_summary,
  D0_Validation = d0_validation,
  Deployment_Summary = deployment_summary,
  Unaccounted_Conditions = unaccounted_conditions,
  Unexpected_Conditions = unexpected_conditions,
  Duplicate_Conditions = duplicate_conditions
)


# ------------------------------------------------------------
# 4.2.10 Final validation status
# ------------------------------------------------------------

if (all(table_42_validation$Status == "PASS")) {
  message("ALL SECTION 4.2 VALIDATION CHECKS PASSED.")
} else {
  message("SOME VALIDATION CHECKS FAILED.")
  table_42_validation %>% filter(Status == "FAIL") %>% print()
}

# OUTPUT

table_42_completion |> data.frame()

table_42_validation |> data.frame()

weight_summary |> data.frame()







# ============================================================
# SECTION 4.3: CLEAN-DATA BENCHMARK PERFORMANCE
# ============================================================

# ------------------------------------------------------------
# 4.3.1 Extract Super Learner benchmark results
# ------------------------------------------------------------

b1_development <- analysis_ready_data_V2$B1_Development %>%
  filter(Model == "SuperLearner") %>%
  mutate(Scenario = "Development")

b1_deployment <- analysis_ready_data_V2$B1_Deployment %>%
  filter(Model == "SuperLearner") %>%
  mutate(Scenario = "Deployment")

b1_data <- bind_rows(b1_development, b1_deployment) %>%
  mutate(Scenario = factor(Scenario, levels = c("Development", "Deployment")))

# Verify benchmark replications

stopifnot(
  nrow(b1_development) == n_replications,
  nrow(b1_deployment) == n_replications,
  setequal(b1_development$Rep, seq_len(n_replications)),
  setequal(b1_deployment$Rep, seq_len(n_replications))
)


# ------------------------------------------------------------
# 4.3.2 Define performance measures
# ------------------------------------------------------------

metric_levels <- c("AUC", "Brier", "Scaled_Brier", "LogLoss",
                   "CITL", "Calibration_Slope")

metric_labels <- c(
  AUC = "AUC",
  Brier = "Brier score",
  Scaled_Brier = "Scaled Brier score",
  LogLoss = "Logarithmic loss",
  CITL = "Calibration-in-the-large",
  Calibration_Slope = "Calibration slope"
)


# ------------------------------------------------------------
# 4.3.3 Convert benchmark results to long format
# ------------------------------------------------------------

b1_long <- b1_data %>%
  dplyr::select(Rep, Scenario, all_of(metric_levels)) %>%
  pivot_longer(cols = all_of(metric_levels), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = metric_levels)) %>%
  arrange(Scenario, Metric, Rep)


# ------------------------------------------------------------
# 4.3.4 Check for missing and non-finite performance estimates
# ------------------------------------------------------------

b1_missing_check <- b1_long %>%
  group_by(Scenario, Metric) %>%
  summarise(Total = n(), Valid = sum(is.finite(Value)),
            Missing = sum(is.na(Value)), Infinite = sum(is.infinite(Value)),
            .groups = "drop")

cat("\n===== BENCHMARK DATA VALIDATION =====\n")

b1_missing_check |> data.frame()

stopifnot(all(b1_missing_check$Valid >= 2))


# ------------------------------------------------------------
# 4.3.5 Monte Carlo summary of benchmark performance
# ------------------------------------------------------------

b1_summary <- b1_long %>%
  filter(is.finite(Value)) %>%
  group_by(Scenario, Metric) %>%
  summarise(N = n(), Mean = mean(Value), SD = sd(Value),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Scenario, Metric)

cat("\n===== CLEAN-DATA BENCHMARK PERFORMANCE =====\n")

b1_summary |> data.frame()


# ------------------------------------------------------------
# TABLE 4.1
# Predictive performance of Super Learner under the
# clean-data benchmark
# ------------------------------------------------------------

table_41 <- b1_summary %>%
  mutate(Estimate = sprintf("%.4f (%.4f, %.4f)", Mean, CI_Lower, CI_Upper)) %>%
  dplyr::select(Metric, Scenario, Estimate) %>%
  pivot_wider(names_from = Scenario, values_from = Estimate) %>%
  arrange(Metric) %>%
  mutate(Metric = unname(metric_labels[as.character(Metric)])) %>%
  rename(Performance_Measure = Metric)

cat("\n===== TABLE 4.1: CLEAN-DATA BENCHMARK PERFORMANCE =====\n")

table_41 |> data.frame()


# ------------------------------------------------------------
# 4.3.6 Organise Section 4.3 results
# ------------------------------------------------------------

section_43_results <- list(
  B1_Development = b1_development,
  B1_Deployment = b1_deployment,
  B1_Long = b1_long,
  Benchmark_Validation = b1_missing_check,
  Benchmark_Summary = b1_summary,
  Table_4_1 = table_41
)

cat("\n===== SECTION 4.3 COMPLETE =====\n")


# OUTPUT

b1_missing_check |> data.frame()

b1_summary |> data.frame()

table_41 |> data.frame()







# ============================================================
# SECTION 4.4: OBJECTIVE ONE
# PREDICTIVE PERFORMANCE OF SUPER LEARNER
# ============================================================


# ============================================================
# 4.4.1 DISCRIMINATION AND CALIBRATION ACROSS METHODS
# ============================================================

# ------------------------------------------------------------
# 1. Extract Objective 1 datasets
# ------------------------------------------------------------

o1_d0 <- analysis_ready_data_V2$Objective1_D0 %>%
  mutate(Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         MissingPct = round(MissingRate * 100),
         Abs_CITL = abs(CITL),
         Slope_Deviation = abs(Calibration_Slope - 1))

o1_development <- analysis_ready_data_V2$Objective1_Development %>%
  mutate(Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         MissingPct = round(MissingRate * 100),
         Abs_CITL = abs(CITL),
         Slope_Deviation = abs(Calibration_Slope - 1))


# ------------------------------------------------------------
# 2. Define performance measures
# ------------------------------------------------------------

o1_metrics <- c("AUC", "Brier", "Scaled_Brier", "LogLoss", "CITL",
                "Calibration_Slope", "Abs_CITL", "Slope_Deviation")

o1_metric_labels <- c(
  AUC = "AUC",
  Brier = "Brier score",
  Scaled_Brier = "Scaled Brier score",
  LogLoss = "Logarithmic loss",
  CITL = "Calibration-in-the-large",
  Calibration_Slope = "Calibration slope",
  Abs_CITL = "Absolute CITL",
  Slope_Deviation = "Calibration slope deviation"
)


# ------------------------------------------------------------
# 3. Convert performance measures to long format
# ------------------------------------------------------------

o1_long <- o1_d0 %>%
  dplyr::select(Rep, ConditionKey, Method, MissingLabel, MissingPct,
                Contamination, all_of(o1_metrics)) %>%
  pivot_longer(cols = all_of(o1_metrics), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = o1_metrics)) %>%
  arrange(Method, MissingPct, Contamination, Rep, Metric)


# ------------------------------------------------------------
# 4. Validate performance estimates
# ------------------------------------------------------------

o1_metric_check <- o1_long %>%
  group_by(Metric) %>%
  summarise(Total = n(), Valid = sum(is.finite(Value)),
            Missing = sum(is.na(Value)), Infinite = sum(is.infinite(Value)),
            .groups = "drop")

cat("\n===== OBJECTIVE 1: PERFORMANCE METRIC VALIDATION =====\n")

o1_metric_check |> data.frame()

stopifnot(all(o1_metric_check$Valid == total_conditions))


# ------------------------------------------------------------
# 5. Compute replication-level means across experimental conditions
# ------------------------------------------------------------

o1_rep_means <- o1_long %>%
  group_by(Rep, Method, Metric) %>%
  summarise(N_Conditions = n(), Rep_Mean = mean(Value), .groups = "drop") %>%
  arrange(Method, Metric, Rep)

stopifnot(all(o1_rep_means$N_Conditions == 24))


# ------------------------------------------------------------
# 6. Overall Monte Carlo performance summary
# ------------------------------------------------------------

o1_overall_summary <- o1_rep_means %>%
  group_by(Method, Metric) %>%
  summarise(N = n(), Mean = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Method, Metric)

stopifnot(all(o1_overall_summary$N == n_replications))

cat("\n===== OVERALL MONTE CARLO PERFORMANCE SUMMARY =====\n")

o1_overall_summary |> data.frame()


# ------------------------------------------------------------
# 7. Overall predictive performance by imputation method
# ------------------------------------------------------------

o1_performance_means <- o1_overall_summary %>%
  dplyr::select(Method, Metric, Mean) %>%
  pivot_wider(names_from = Metric, values_from = Mean) %>%
  arrange(Method)

cat("\n===== OVERALL PREDICTIVE PERFORMANCE =====\n")

o1_performance_means |> data.frame()


# ------------------------------------------------------------
# TABLE 4.2
# Overall predictive performance of Super Learner
# by imputation method under D0
# ------------------------------------------------------------

table_42 <- o1_overall_summary %>%
  filter(Metric %in% c("AUC", "Brier", "Scaled_Brier", "LogLoss",
                       "CITL", "Calibration_Slope")) %>%
  mutate(Estimate = sprintf("%.4f", Mean)) %>%
  dplyr::select(Method, Metric, Estimate) %>%
  pivot_wider(names_from = Metric, values_from = Estimate) %>%
  dplyr::select(Method, AUC, Brier, Scaled_Brier, LogLoss, CITL, Calibration_Slope) %>%
  arrange(Method)

cat("\n===== TABLE 4.2: OVERALL PREDICTIVE PERFORMANCE BY METHOD =====\n")

table_42 |> data.frame()


# ------------------------------------------------------------
# 8. Calibration deviation summary
# ------------------------------------------------------------

o1_calibration_summary <- o1_overall_summary %>%
  filter(Metric %in% c("Abs_CITL", "Slope_Deviation")) %>%
  mutate(Estimate = sprintf("%.4f (%.4f, %.4f)", Mean, CI_Lower, CI_Upper)) %>%
  dplyr::select(Method, Metric, Estimate) %>%
  pivot_wider(names_from = Metric, values_from = Estimate) %>%
  arrange(Method)

cat("\n===== CALIBRATION DEVIATION SUMMARY =====\n")

o1_calibration_summary |> data.frame()


# ------------------------------------------------------------
# 9. Supplementary performance table with 95% confidence intervals
# ------------------------------------------------------------

table_42_ci <- o1_overall_summary %>%
  mutate(Estimate = sprintf("%.4f (%.4f, %.4f)", Mean, CI_Lower, CI_Upper)) %>%
  dplyr::select(Method, Metric, Estimate) %>%
  pivot_wider(names_from = Metric, values_from = Estimate) %>%
  arrange(Method)

cat("\n===== SUPPLEMENTARY PERFORMANCE TABLE WITH 95% CI =====\n")

table_42_ci |> data.frame()


# ------------------------------------------------------------
# 10. Organise Section 4.4.1 results
# ------------------------------------------------------------

section_441_results <- list(
  Metric_Validation = o1_metric_check,
  Replication_Means = o1_rep_means,
  Overall_Summary = o1_overall_summary,
  Performance_Means = o1_performance_means,
  Calibration_Summary = o1_calibration_summary,
  Table_4_2 = table_42,
  Table_4_2_CI = table_42_ci
)

cat("\n===== SECTION 4.4.1 COMPLETE =====\n")

# OUTPUT

o1_metric_check |> data.frame()

o1_performance_means |> data.frame()

table_42 |> data.frame()

o1_calibration_summary |> data.frame()








# ============================================================
# SECTION 4.4.2: EFFECT OF MISSINGNESS SEVERITY
# OBJECTIVE ONE AND HYPOTHESIS ONE
# ============================================================

library(lme4)
library(lmerTest)
library(emmeans)


# ------------------------------------------------------------
# 1. Define primary performance measures for H1
# ------------------------------------------------------------

h1_metrics <- c("AUC", "Brier", "Abs_CITL", "Slope_Deviation")

h1_metric_labels <- c(
  AUC = "A. Area under the ROC curve",
  Brier = "B. Brier score",
  Abs_CITL = "C. Absolute calibration-in-the-large",
  Slope_Deviation = "D. Calibration slope deviation"
)

h1_data <- o1_long %>%
  filter(Metric %in% h1_metrics) %>%
  mutate(Rep = factor(Rep),
         Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         Metric = factor(Metric, levels = h1_metrics))


# ------------------------------------------------------------
# 2. Validate the experimental design
# ------------------------------------------------------------

h1_design_check <- h1_data %>%
  group_by(Metric, Method, MissingLabel) %>%
  summarise(Observations = n(), Replications = n_distinct(Rep),
            Contamination_Levels = n_distinct(Contamination),
            Nonfinite = sum(!is.finite(Value)), .groups = "drop")

stopifnot(
  nrow(h1_design_check) == 4 * 7 * 6,
  all(h1_design_check$Observations == 400),
  all(h1_design_check$Replications == 100),
  all(h1_design_check$Contamination_Levels == 4),
  all(h1_design_check$Nonfinite == 0),
  !anyDuplicated(h1_data[c("Rep", "Method", "MissingLabel", "Contamination", "Metric")])
)


# ------------------------------------------------------------
# 3. Replication-level performance across contamination levels
# ------------------------------------------------------------

h1_rep_means <- h1_data %>%
  group_by(Rep, Method, MissingLabel, MissingPct, Metric) %>%
  summarise(Rep_Mean = mean(Value), N_Conditions = n(), .groups = "drop") %>%
  arrange(Metric, Method, MissingPct, Rep)

stopifnot(all(h1_rep_means$N_Conditions == 4))


# ------------------------------------------------------------
# 4. Monte Carlo summary by method and missingness
# ------------------------------------------------------------

h1_missingness_summary <- h1_rep_means %>%
  group_by(Method, MissingLabel, MissingPct, Metric) %>%
  summarise(N = n(), Mean = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Metric, Method, MissingPct)

stopifnot(all(h1_missingness_summary$N == n_replications))


# ------------------------------------------------------------
# 5. Supporting performance summary
# ------------------------------------------------------------

h1_performance_table <- h1_missingness_summary %>%
  dplyr::select(Method, MissingLabel, MissingPct, Metric, Mean) %>%
  pivot_wider(names_from = Metric, values_from = Mean) %>%
  arrange(Method, MissingPct) %>%
  mutate(across(all_of(h1_metrics), ~ round(.x, 5)))

cat("\n===== PERFORMANCE BY METHOD AND MISSINGNESS =====\n")

h1_performance_table |> data.frame()




# ============================================================
# FIGURE 4.1
# Predictive performance across missingness proportions
# by imputation method
# ============================================================

method_colours <- c(
  Median = "#000000",
  NNS = "#0072B2",
  HotDeck = "#E69F00",
  missForest = "#009E73",
  IRMI = "#D55E00",
  EMPCA = "#CC79A7",
  NPCoImp = "#6A3D9A"
)

method_shapes <- c(
  Median = 16, NNS = 17, HotDeck = 15, missForest = 18,
  IRMI = 8, EMPCA = 7, NPCoImp = 4
)

method_lines <- c(
  Median = "solid", NNS = "dashed", HotDeck = "dotted",
  missForest = "solid", IRMI = "dotdash",
  EMPCA = "longdash", NPCoImp = "twodash"
)

method_labels <- c(
  Median = "Median", NNS = "NNS", HotDeck = "Hot-Deck",
  missForest = "missForest", IRMI = "IRMI",
  EMPCA = "EM-PCA", NPCoImp = "NPCoImp"
)


figure_41 <- ggplot(h1_missingness_summary,
                    aes(x = MissingPct, y = Mean, colour = Method,
                        shape = Method, linetype = Method, group = Method)) +
  
  geom_line(linewidth = 0.8) +
  
  geom_point(size = 2.5, stroke = 0.9) +
  
  facet_wrap(~ Metric, scales = "free_y", ncol = 2,
             labeller = as_labeller(h1_metric_labels)) +
  
  scale_x_continuous(breaks = c(5, 15, 30, 45, 50, 60),
                     labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0.04, 0.04))) +
  
  scale_y_continuous(labels = scales::label_number(accuracy = 0.001),
                     expand = expansion(mult = c(0.08, 0.08))) +
  
  scale_colour_manual(values = method_colours, labels = method_labels) +
  
  scale_shape_manual(values = method_shapes, labels = method_labels) +
  
  scale_linetype_manual(values = method_lines, labels = method_labels) +
  
  labs(x = "Missingness proportion", y = "Mean performance",
       colour = "Imputation method", shape = "Imputation method",
       linetype = "Imputation method") +
  
  guides(colour = guide_legend(nrow = 2, byrow = TRUE),
         shape = guide_legend(nrow = 2, byrow = TRUE),
         linetype = guide_legend(nrow = 2, byrow = TRUE)) +
  
  theme_bw(base_size = 12) +
  
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 10),
    legend.key.width = grid::unit(1.3, "cm"),
    strip.background = element_rect(fill = "grey95", colour = "black"),
    strip.text = element_text(face = "bold", size = 10.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
    panel.spacing = grid::unit(1, "lines"),
    plot.margin = margin(10, 12, 10, 10)
  )

print(figure_41)




# ============================================================
# STATISTICAL TESTS FOR OBJECTIVE ONE
# ============================================================

# ------------------------------------------------------------
# 6. Fit factorial linear mixed-effects models
# ------------------------------------------------------------

h1_model_data <- h1_data

contrasts(h1_model_data$Method) <- contr.sum(length(method_levels))
contrasts(h1_model_data$MissingLabel) <- contr.sum(length(missing_levels))
contrasts(h1_model_data$Contamination) <- contr.sum(length(contamination_levels))

h1_models <- setNames(vector("list", length(h1_metrics)), h1_metrics)

for (metric in h1_metrics) {
  
  cat("\nFitting model for:", metric, "\n")
  
  current_data <- h1_model_data %>% filter(Metric == metric)
  
  h1_models[[metric]] <- lmerTest::lmer(
    Value ~ Method * MissingLabel * Contamination + (1 | Rep),
    data = current_data, REML = TRUE,
    control = lme4::lmerControl(optimizer = "bobyqa",
                                optCtrl = list(maxfun = 200000))
  )
}


# ------------------------------------------------------------
# 7. Model diagnostics
# ------------------------------------------------------------

h1_model_diagnostics <- purrr::imap_dfr(h1_models, function(model, metric) {
  
  convergence_message <- model@optinfo$conv$lme4$messages
  
  tibble(
    Metric = metric,
    Observations = nobs(model),
    Singular = lme4::isSingular(model, tol = 1e-4),
    Convergence_Code = model@optinfo$conv$opt,
    Convergence_Message = if (is.null(convergence_message)) {
      "None"
    } else {
      paste(convergence_message, collapse = "; ")
    },
    Residual_SD = sigma(model),
    Replication_SD = sqrt(as.numeric(VarCorr(model)$Rep[1, 1]))
  )
})

cat("\n===== MIXED-EFFECTS MODEL DIAGNOSTICS =====\n")

h1_model_diagnostics |> data.frame()


# ------------------------------------------------------------
# 8. Type III omnibus tests
# ------------------------------------------------------------

h1_omnibus_results <- purrr::imap_dfr(h1_models, function(model, metric) {
  
  result <- anova(model, type = 3, ddf = "Satterthwaite") %>%
    as.data.frame() %>%
    tibble::rownames_to_column("Effect")
  
  result %>%
    transmute(Metric = metric, Effect,
              Sum_Squares = `Sum Sq`, Mean_Squares = `Mean Sq`,
              NumDF, DenDF, F_Value = `F value`, P_Value = `Pr(>F)`)
})

cat("\n===== TYPE III OMNIBUS TESTS =====\n")

h1_omnibus_results |> data.frame()


# ------------------------------------------------------------
# 9. Extract interaction tests relevant to H1
# ------------------------------------------------------------

h1_interaction_tests <- h1_omnibus_results %>%
  filter(Effect %in% c("Method:MissingLabel",
                       "Method:MissingLabel:Contamination")) %>%
  group_by(Effect) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm")) %>%
  ungroup() %>%
  dplyr::select(Metric, Effect, NumDF, DenDF, F_Value, P_Value, Adjusted_P)

cat("\n===== H1: METHOD-BY-MISSINGNESS INTERACTION TESTS =====\n")

h1_interaction_tests |> data.frame()





# ============================================================
# ESTIMATED MARGINAL MEANS AND PAIRWISE CONTRASTS
# ============================================================

# ------------------------------------------------------------
# 10. Estimated marginal means
# ------------------------------------------------------------

h1_emm_models <- lapply(h1_models, function(model) {
  
  emmeans::emmeans(model, ~ Method | MissingLabel,
                   weights = "equal", lmer.df = "asymptotic")
})

h1_emm_results <- purrr::imap_dfr(h1_emm_models, function(emm, metric) {
  
  as.data.frame(summary(emm, infer = c(TRUE, FALSE), level = confidence_level)) %>%
    transmute(Metric = metric, Method, MissingLabel,
              Estimated_Mean = emmean, SE,
              CI_Lower = asymp.LCL, CI_Upper = asymp.UCL)
})


# ------------------------------------------------------------
# 11. Pairwise method comparisons using Holm adjustment
# ------------------------------------------------------------

h1_pairwise <- purrr::imap_dfr(h1_emm_models, function(emm, metric) {
  
  comparisons <- emmeans::contrast(emm, method = "pairwise", adjust = "none")
  
  as.data.frame(summary(comparisons, infer = c(TRUE, TRUE), level = confidence_level)) %>%
    transmute(Metric = metric, MissingLabel, Comparison = contrast,
              Estimate = estimate, SE, CI_Lower = asymp.LCL,
              CI_Upper = asymp.UCL, Z_Value = z.ratio, P_Value = p.value)
}) %>%
  group_by(Metric, MissingLabel) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm"),
         Significant = Adjusted_P < alpha) %>%
  ungroup()


# ------------------------------------------------------------
# 12. Summary of significant pairwise differences
# ------------------------------------------------------------

h1_pairwise_summary <- h1_pairwise %>%
  group_by(Metric, MissingLabel) %>%
  summarise(Total_Comparisons = n(),
            Significant_Comparisons = sum(Significant),
            Proportion_Significant = 100 * mean(Significant),
            Maximum_Absolute_Difference = max(abs(Estimate)),
            .groups = "drop") %>%
  mutate(MissingPct = as.numeric(sub("M", "", as.character(MissingLabel)))) %>%
  arrange(Metric, MissingPct)

cat("\n===== SUMMARY OF PAIRWISE COMPARISONS =====\n")

h1_pairwise_summary |> data.frame()





# ============================================================
# H1: BETWEEN-METHOD PERFORMANCE SPREAD
# ============================================================

# ------------------------------------------------------------
# 13. Calculate performance spread within matched conditions
# ------------------------------------------------------------

h1_condition_spread <- h1_data %>%
  group_by(Rep, MissingLabel, MissingPct, Contamination, Metric) %>%
  summarise(N_Methods = n_distinct(Method),
            Minimum = min(Value), Maximum = max(Value),
            Spread = Maximum - Minimum,
            .groups = "drop")

stopifnot(all(h1_condition_spread$N_Methods == 7))


# ------------------------------------------------------------
# 14. Average performance spread within replications
# ------------------------------------------------------------

h1_rep_spread <- h1_condition_spread %>%
  group_by(Rep, MissingLabel, MissingPct, Metric) %>%
  summarise(Spread = mean(Spread), .groups = "drop") %>%
  arrange(Metric, Rep, MissingPct)


# ------------------------------------------------------------
# 15. Monte Carlo summary of between-method spread
# ------------------------------------------------------------

h1_spread <- h1_rep_spread %>%
  group_by(Metric, MissingLabel, MissingPct) %>%
  summarise(N = n(), Mean_Spread = mean(Spread),
            Median_Spread = median(Spread), SD = sd(Spread),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean_Spread - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean_Spread + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Metric, MissingPct)

cat("\n===== BETWEEN-METHOD PERFORMANCE SPREAD =====\n")

h1_spread |> data.frame()


# ------------------------------------------------------------
# 16. Supporting table for H1
# ------------------------------------------------------------

h1_spread_table <- h1_spread %>%
  dplyr::select(MissingLabel, MissingPct, Metric, Mean_Spread) %>%
  pivot_wider(names_from = Metric, values_from = Mean_Spread) %>%
  arrange(MissingPct) %>%
  mutate(across(all_of(h1_metrics), ~ round(.x, 5)))

cat("\n===== MEAN PERFORMANCE SPREAD BY MISSINGNESS =====\n")

h1_spread_table |> data.frame()





# ============================================================
# H1: PLANNED CONTRASTS FOR INCREASING PERFORMANCE SPREAD
# ============================================================

# ------------------------------------------------------------
# 17. Restructure replication-level spread
# ------------------------------------------------------------

h1_spread_wide <- h1_rep_spread %>%
  dplyr::select(Rep, Metric, MissingLabel, Spread) %>%
  pivot_wider(names_from = MissingLabel, values_from = Spread) %>%
  mutate(High_Missingness = (M45 + M50 + M60) / 3)

stopifnot(!anyNA(h1_spread_wide))


# ------------------------------------------------------------
# 18. Construct paired differences
# ------------------------------------------------------------

h1_contrast_data <- h1_spread_wide %>%
  transmute(Rep, Metric,
            High_vs_M30 = High_Missingness - M30,
            M45_vs_M30 = M45 - M30,
            M50_vs_M30 = M50 - M30,
            M60_vs_M30 = M60 - M30,
            M60_vs_M5 = M60 - M5) %>%
  pivot_longer(cols = -c(Rep, Metric),
               names_to = "Comparison", values_to = "Difference")


# ------------------------------------------------------------
# 19. Paired replication-level statistical tests
# ------------------------------------------------------------

h1_planned_tests <- h1_contrast_data %>%
  group_by(Metric, Comparison) %>%
  summarise(N = n(), Mean_Difference = mean(Difference),
            SD = sd(Difference), MCSE = SD / sqrt(N),
            CI_Lower = Mean_Difference - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean_Difference + qt(1 - alpha / 2, df = N - 1) * MCSE,
            T_Value = Mean_Difference / MCSE,
            DF = N - 1,
            P_Value = 2 * pt(-abs(T_Value), df = DF),
            .groups = "drop") %>%
  mutate(Test_Type = if_else(Comparison == "High_vs_M30",
                             "Primary", "Supplementary")) %>%
  group_by(Test_Type) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm")) %>%
  ungroup() %>%
  arrange(Test_Type, Metric, Comparison)


# ------------------------------------------------------------
# 20. Primary H1 contrast
# ------------------------------------------------------------

h1_primary_tests <- h1_planned_tests %>%
  filter(Test_Type == "Primary") %>%
  dplyr::select(Metric, Comparison, N, Mean_Difference, MCSE,
                CI_Lower, CI_Upper, T_Value, DF, P_Value, Adjusted_P)

cat("\n===== H1: AVERAGE SPREAD ABOVE 30% VERSUS 30% =====\n")

h1_primary_tests |> data.frame()


# ------------------------------------------------------------
# 21. Supplementary H1 contrasts
# ------------------------------------------------------------

h1_supplementary_tests <- h1_planned_tests %>%
  filter(Test_Type == "Supplementary") %>%
  dplyr::select(Metric, Comparison, Mean_Difference,
                CI_Lower, CI_Upper, P_Value, Adjusted_P)

cat("\n===== H1: SUPPLEMENTARY SPREAD CONTRASTS =====\n")

h1_supplementary_tests |> data.frame()





# ============================================================
# H1: LOW-MISSINGNESS PRACTICAL DIFFERENCES
# ============================================================

# ------------------------------------------------------------
# 22. Extract replication-level performance at 5% missingness
# ------------------------------------------------------------

h1_low_missingness <- h1_rep_means %>%
  filter(MissingPct == 5) %>%
  dplyr::select(Rep, Metric, Method, Rep_Mean) %>%
  pivot_wider(names_from = Method, values_from = Rep_Mean)

stopifnot(!anyNA(h1_low_missingness))


# ------------------------------------------------------------
# 23. Generate all 21 imputation method pairs
# ------------------------------------------------------------

h1_method_pairs <- combn(method_levels, 2, simplify = FALSE)


# ------------------------------------------------------------
# 24. Paired differences at 5% missingness
# ------------------------------------------------------------

h1_low_pairwise <- purrr::map_dfr(h1_method_pairs, function(pair) {
  
  h1_low_missingness %>%
    mutate(Difference = .data[[pair[1]]] - .data[[pair[2]]]) %>%
    group_by(Metric) %>%
    summarise(Method_1 = pair[1], Method_2 = pair[2],
              N = n(), Mean_Difference = mean(Difference),
              SD = sd(Difference), MCSE = SD / sqrt(N),
              CI90_Lower = Mean_Difference - qt(1 - alpha, df = N - 1) * MCSE,
              CI90_Upper = Mean_Difference + qt(1 - alpha, df = N - 1) * MCSE,
              CI95_Lower = Mean_Difference - qt(1 - alpha / 2, df = N - 1) * MCSE,
              CI95_Upper = Mean_Difference + qt(1 - alpha / 2, df = N - 1) * MCSE,
              .groups = "drop")
  
}) %>%
  mutate(Absolute_Difference = abs(Mean_Difference),
         Required_Equivalence_Margin = pmax(abs(CI90_Lower), abs(CI90_Upper))) %>%
  arrange(Metric, desc(Absolute_Difference))


# ------------------------------------------------------------
# 25. Summary of practical differences at 5% missingness
# ------------------------------------------------------------

h1_low_summary <- h1_low_pairwise %>%
  group_by(Metric) %>%
  summarise(N_Comparisons = n(),
            Mean_Absolute_Difference = mean(Absolute_Difference),
            Median_Absolute_Difference = median(Absolute_Difference),
            Maximum_Absolute_Difference = max(Absolute_Difference),
            Maximum_CI90_Bound = max(Required_Equivalence_Margin),
            .groups = "drop")

cat("\n===== H1: PERFORMANCE DIFFERENCES AT 5% MISSINGNESS =====\n")

h1_low_summary |> data.frame()


# ------------------------------------------------------------
# 26. Identify the largest absolute difference for each metric
# ------------------------------------------------------------

h1_low_maximum <- h1_low_pairwise %>%
  group_by(Metric) %>%
  slice_max(Absolute_Difference, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(Metric, Method_1, Method_2, Mean_Difference,
                Absolute_Difference, CI90_Lower, CI90_Upper,
                CI95_Lower, CI95_Upper)

cat("\n===== LARGEST METHOD DIFFERENCES AT 5% MISSINGNESS =====\n")

h1_low_maximum |> data.frame()




# ============================================================
# ORGANISE SECTION 4.4.2 RESULTS
# ============================================================

section_442_results <- list(
  
  Design_Check = h1_design_check,
  Replication_Means = h1_rep_means,
  Missingness_Summary = h1_missingness_summary,
  Performance_Table = h1_performance_table,
  
  Models = h1_models,
  Model_Diagnostics = h1_model_diagnostics,
  Omnibus_Tests = h1_omnibus_results,
  Interaction_Tests = h1_interaction_tests,
  
  Estimated_Marginal_Means = h1_emm_results,
  Pairwise_Comparisons = h1_pairwise,
  Pairwise_Summary = h1_pairwise_summary,
  
  Condition_Spread = h1_condition_spread,
  Replication_Spread = h1_rep_spread,
  Spread_Summary = h1_spread,
  Spread_Table = h1_spread_table,
  
  H1_Primary_Tests = h1_primary_tests,
  H1_Supplementary_Tests = h1_supplementary_tests,
  H1_Low_Pairwise = h1_low_pairwise,
  H1_Low_Summary = h1_low_summary,
  H1_Low_Maximum = h1_low_maximum,
  
  Figure_4_1 = figure_41
)

cat("\n===== SECTION 4.4.2 COMPLETE =====\n")

names(section_442_results)





# OUTPUTS


h1_model_diagnostics |> data.frame()

h1_interaction_tests |> data.frame()

h1_pairwise_summary |> data.frame()

h1_spread_table |> data.frame()

h1_primary_tests |> data.frame()

h1_low_summary |> data.frame()

h1_low_maximum |> data.frame()

print(figure_41)






# ============================================================
# SECTION 4.4.3: SENSITIVITY TO OUTLIER CONTAMINATION
# OBJECTIVE ONE AND HYPOTHESIS THREE
# ============================================================


# ------------------------------------------------------------
# 1. Define predictive deterioration measures
# ------------------------------------------------------------

h3_metrics <- c("AUC_Loss", "Brier_Increase", "Scaled_Brier_Loss",
                "LogLoss_Increase", "CITL_Abs_Change", "Slope_Deviation_Change")

h3_metric_labels <- c(
  AUC_Loss = "AUC loss",
  Brier_Increase = "Brier score increase",
  Scaled_Brier_Loss = "Scaled Brier score loss",
  LogLoss_Increase = "Logarithmic loss increase",
  CITL_Abs_Change = "Absolute CITL change",
  Slope_Deviation_Change = "Calibration slope deviation change"
)

h3_methods <- c("IRMI", "missForest", "HotDeck", "NPCoImp")

h3_contamination_levels <- c("O1", "O2", "O3")


# ------------------------------------------------------------
# 2. Extract uncontaminated reference conditions
# ------------------------------------------------------------

h3_reference <- o1_d0 %>%
  filter(Contamination == "O0") %>%
  dplyr::select(Rep, Method, MissingLabel, AUC, Brier, Scaled_Brier,
                LogLoss, Abs_CITL, Slope_Deviation) %>%
  rename(AUC_O0 = AUC, Brier_O0 = Brier, Scaled_Brier_O0 = Scaled_Brier,
         LogLoss_O0 = LogLoss, Abs_CITL_O0 = Abs_CITL,
         Slope_Deviation_O0 = Slope_Deviation)

stopifnot(
  nrow(h3_reference) == n_replications * length(method_levels) * length(missing_levels),
  !anyDuplicated(h3_reference[c("Rep", "Method", "MissingLabel")])
)


# ------------------------------------------------------------
# 3. Extract contaminated conditions
# ------------------------------------------------------------

h3_contaminated <- o1_d0 %>%
  filter(Contamination %in% h3_contamination_levels) %>%
  dplyr::select(Rep, Method, MissingLabel, MissingPct, Contamination,
                AUC, Brier, Scaled_Brier, LogLoss, Abs_CITL, Slope_Deviation) %>%
  mutate(Contamination = factor(Contamination, levels = h3_contamination_levels))


# ------------------------------------------------------------
# 4. Calculate paired predictive deterioration relative to O0
# ------------------------------------------------------------

h3_deterioration <- h3_contaminated %>%
  left_join(h3_reference, by = c("Rep", "Method", "MissingLabel")) %>%
  transmute(Rep, Method, MissingLabel, MissingPct, Contamination,
            AUC_Loss = AUC_O0 - AUC,
            Brier_Increase = Brier - Brier_O0,
            Scaled_Brier_Loss = Scaled_Brier_O0 - Scaled_Brier,
            LogLoss_Increase = LogLoss - LogLoss_O0,
            CITL_Abs_Change = Abs_CITL - Abs_CITL_O0,
            Slope_Deviation_Change = Slope_Deviation - Slope_Deviation_O0) %>%
  arrange(Rep, Method, MissingPct, Contamination)


# ------------------------------------------------------------
# 5. Validate matched contamination comparisons
# ------------------------------------------------------------

h3_validation <- h3_deterioration %>%
  summarise(Replications = n_distinct(Rep), Methods = n_distinct(Method),
            Missingness_Levels = n_distinct(MissingLabel),
            Contamination_Levels = n_distinct(Contamination),
            Matched_Comparisons = n())

cat("\n===== CONTAMINATION COMPARISON VALIDATION =====\n")

h3_validation |> data.frame()

stopifnot(
  nrow(h3_deterioration) == 12600,
  !anyDuplicated(h3_deterioration[c("Rep", "Method", "MissingLabel", "Contamination")]),
  all(is.finite(as.matrix(h3_deterioration[h3_metrics])))
)


# ------------------------------------------------------------
# 6. Convert deterioration measures to long format
# ------------------------------------------------------------

h3_long <- h3_deterioration %>%
  pivot_longer(cols = all_of(h3_metrics), names_to = "Metric", values_to = "Deterioration") %>%
  mutate(Rep = factor(Rep), Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Metric = factor(Metric, levels = h3_metrics)) %>%
  arrange(Metric, Method, MissingPct, Contamination, Rep)



# ============================================================
# TABLE 4.3: MEAN PREDICTIVE DETERIORATION RELATIVE TO O0
# ============================================================


# ------------------------------------------------------------
# 7. Replication-level mean deterioration
# ------------------------------------------------------------

h3_rep_means <- h3_long %>%
  group_by(Rep, Method, Metric) %>%
  summarise(Rep_Mean = mean(Deterioration), N_Conditions = n(), .groups = "drop") %>%
  arrange(Metric, Method, Rep)

stopifnot(all(h3_rep_means$N_Conditions == 18))


# ------------------------------------------------------------
# 8. Overall Monte Carlo deterioration summary
# ------------------------------------------------------------

h3_overall_summary <- h3_rep_means %>%
  group_by(Method, Metric) %>%
  summarise(N = n(), Mean = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Method, Metric)

stopifnot(all(h3_overall_summary$N == n_replications))

cat("\n===== OVERALL CONTAMINATION-INDUCED DETERIORATION =====\n")

h3_overall_summary |> data.frame()


# ------------------------------------------------------------
# 9. Table 4.3: Mean predictive deterioration
# ------------------------------------------------------------

table_43 <- h3_overall_summary %>%
  dplyr::select(Method, Metric, Mean) %>%
  pivot_wider(names_from = Metric, values_from = Mean) %>%
  dplyr::select(Method, AUC_Loss, Brier_Increase, Scaled_Brier_Loss,
                LogLoss_Increase, CITL_Abs_Change, Slope_Deviation_Change) %>%
  arrange(Method) %>%
  mutate(across(all_of(h3_metrics), ~ round(.x, 5)))

cat("\n===== TABLE 4.3: MEAN PREDICTIVE DETERIORATION RELATIVE TO O0 =====\n")

table_43 |> data.frame()


# ------------------------------------------------------------
# 10. Supplementary table with 95% confidence intervals
# ------------------------------------------------------------

table_43_ci <- h3_overall_summary %>%
  mutate(Estimate = sprintf("%.5f (%.5f, %.5f)", Mean, CI_Lower, CI_Upper)) %>%
  dplyr::select(Method, Metric, Estimate) %>%
  pivot_wider(names_from = Metric, values_from = Estimate) %>%
  arrange(Method)

cat("\n===== CONTAMINATION DETERIORATION WITH 95% CI =====\n")

table_43_ci |> data.frame()



# ============================================================
# DETERIORATION BY CONTAMINATION CONDITION
# ============================================================


# ------------------------------------------------------------
# 11. Replication-level deterioration by contamination
# ------------------------------------------------------------

h3_rep_contamination <- h3_long %>%
  group_by(Rep, Method, Contamination, Metric) %>%
  summarise(Rep_Mean = mean(Deterioration), N_Conditions = n(), .groups = "drop") %>%
  arrange(Metric, Method, Contamination, Rep)

stopifnot(all(h3_rep_contamination$N_Conditions == 6))


# ------------------------------------------------------------
# 12. Monte Carlo summaries by contamination condition
# ------------------------------------------------------------

h3_contamination_summary <- h3_rep_contamination %>%
  group_by(Method, Contamination, Metric) %>%
  summarise(N = n(), Mean = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Metric, Contamination, Method)


# ------------------------------------------------------------
# 13. Supporting table by contamination condition
# ------------------------------------------------------------

h3_contamination_table <- h3_contamination_summary %>%
  dplyr::select(Method, Contamination, Metric, Mean) %>%
  pivot_wider(names_from = Metric, values_from = Mean) %>%
  arrange(Contamination, Method) %>%
  mutate(across(all_of(h3_metrics), ~ round(.x, 5)))

cat("\n===== PREDICTIVE DETERIORATION BY CONTAMINATION CONDITION =====\n")

h3_contamination_table |> data.frame()



# ============================================================
# FIGURE 4.2
# Predictive deterioration across contamination conditions
# ============================================================


# ------------------------------------------------------------
# 14. Prepare plotting dataset
# ------------------------------------------------------------

h3_figure_data <- h3_contamination_summary %>%
  filter(Metric %in% c("AUC_Loss", "Brier_Increase")) %>%
  mutate(Metric = factor(Metric, levels = c("AUC_Loss", "Brier_Increase")),
         Method = factor(Method, levels = method_levels),
         Contamination = factor(Contamination, levels = h3_contamination_levels))

h3_figure_labels <- c(
  AUC_Loss = "A. AUC loss",
  Brier_Increase = "B. Brier score increase"
)

h3_dodge <- position_dodge(width = 0.78)


# ------------------------------------------------------------
# 15. Construct Figure 4.2
# ------------------------------------------------------------

figure_42 <- ggplot(h3_figure_data,
                    aes(x = Contamination, y = Mean, colour = Method,
                        shape = Method, group = Method)) +
  
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "grey35", linewidth = 0.6) +
  
  geom_errorbar(aes(ymin = CI_Lower, ymax = CI_Upper),
                position = h3_dodge, width = 0.10, linewidth = 0.65) +
  
  geom_point(position = h3_dodge, size = 3, stroke = 1) +
  
  facet_wrap(~ Metric, scales = "free_y", ncol = 2,
             labeller = as_labeller(h3_figure_labels)) +
  
  scale_colour_manual(values = method_colours, labels = method_labels) +
  
  scale_shape_manual(values = method_shapes, labels = method_labels) +
  
  scale_y_continuous(labels = scales::label_number(accuracy = 0.001),
                     expand = expansion(mult = c(0.10, 0.10))) +
  
  labs(x = "Outlier contamination condition",
       y = "Mean deterioration relative to O0",
       colour = "Imputation method", shape = "Imputation method") +
  
  guides(colour = guide_legend(nrow = 2, byrow = TRUE),
         shape = guide_legend(nrow = 2, byrow = TRUE)) +
  
  theme_bw(base_size = 12) +
  
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 10),
    legend.key.width = grid::unit(1.1, "cm"),
    strip.background = element_rect(fill = "grey95", colour = "black"),
    strip.text = element_text(face = "bold", size = 11),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3),
    panel.spacing = grid::unit(1.2, "lines"),
    plot.margin = margin(10, 12, 10, 10)
  )

print(figure_42)


# ============================================================
# STATISTICAL TESTS FOR CONTAMINATION SENSITIVITY
# ============================================================


# ------------------------------------------------------------
# 16. Extract contamination interaction tests
# ------------------------------------------------------------

h3_interaction_tests <- h1_omnibus_results %>%
  filter(Effect %in% c("Method:Contamination",
                       "Method:MissingLabel:Contamination")) %>%
  group_by(Effect) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm")) %>%
  ungroup() %>%
  dplyr::select(Metric, Effect, NumDF, DenDF, F_Value, P_Value, Adjusted_P) %>%
  arrange(Effect, Metric)

cat("\n===== H3: METHOD-BY-CONTAMINATION INTERACTION TESTS =====\n")

h3_interaction_tests |> data.frame()


# ------------------------------------------------------------
# 17. Extract main effects of contamination
# ------------------------------------------------------------

h3_contamination_main_effect <- h1_omnibus_results %>%
  filter(Effect == "Contamination") %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm")) %>%
  dplyr::select(Metric, Effect, NumDF, DenDF, F_Value, P_Value, Adjusted_P)

cat("\n===== MAIN EFFECT OF CONTAMINATION =====\n")

h3_contamination_main_effect |> data.frame()



# ============================================================
# HYPOTHESIS THREE
# DIRECT COMPARISONS AGAINST EM-PCA
# ============================================================


# ------------------------------------------------------------
# 18. Extract EM-PCA reference deterioration
# ------------------------------------------------------------

h3_empca_reference <- h3_rep_means %>%
  filter(Method == "EMPCA") %>%
  dplyr::select(Rep, Metric, EMPCA_Deterioration = Rep_Mean)


# ------------------------------------------------------------
# 19. Construct paired differences against EM-PCA
# ------------------------------------------------------------

h3_paired_data <- h3_rep_means %>%
  filter(Method %in% h3_methods) %>%
  left_join(h3_empca_reference, by = c("Rep", "Metric")) %>%
  mutate(Difference = Rep_Mean - EMPCA_Deterioration,
         Comparison = paste(as.character(Method), "vs EMPCA"))

stopifnot(
  nrow(h3_paired_data) == n_replications * length(h3_methods) * length(h3_metrics),
  all(is.finite(h3_paired_data$Difference))
)


# ------------------------------------------------------------
# 20. Paired statistical tests against EM-PCA
# ------------------------------------------------------------

h3_planned_tests <- h3_paired_data %>%
  group_by(Method, Comparison, Metric) %>%
  summarise(N = n(),
            Method_Mean = mean(Rep_Mean),
            EMPCA_Mean = mean(EMPCA_Deterioration),
            Mean_Difference = mean(Difference),
            SD_Difference = sd(Difference),
            MCSE = SD_Difference / sqrt(N),
            CI_Lower = Mean_Difference - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean_Difference + qt(1 - alpha / 2, df = N - 1) * MCSE,
            T_Value = if_else(MCSE > 0, Mean_Difference / MCSE, NA_real_),
            DF = N - 1,
            P_One_Sided = pt(T_Value, df = DF),
            P_Two_Sided = 2 * pt(-abs(T_Value), df = DF),
            .groups = "drop") %>%
  mutate(Test_Type = if_else(Metric %in% c("AUC_Loss", "Brier_Increase"),
                             "Primary", "Supplementary")) %>%
  group_by(Test_Type) %>%
  mutate(Adjusted_P_One_Sided = p.adjust(P_One_Sided, method = "holm"),
         Adjusted_P_Two_Sided = p.adjust(P_Two_Sided, method = "holm")) %>%
  ungroup() %>%
  arrange(Test_Type, Metric, Method)


# ------------------------------------------------------------
# 21. Primary H3 statistical tests
# ------------------------------------------------------------

h3_primary_tests <- h3_planned_tests %>%
  filter(Test_Type == "Primary") %>%
  dplyr::select(Metric, Comparison, N, Method_Mean, EMPCA_Mean,
                Mean_Difference, MCSE, CI_Lower, CI_Upper, T_Value, DF,
                P_One_Sided, Adjusted_P_One_Sided,
                P_Two_Sided, Adjusted_P_Two_Sided)

cat("\n===== H3: PRIMARY COMPARISONS AGAINST EM-PCA =====\n")

h3_primary_tests |> data.frame()


# ------------------------------------------------------------
# 22. Supplementary H3 statistical tests
# ------------------------------------------------------------

h3_supplementary_tests <- h3_planned_tests %>%
  filter(Test_Type == "Supplementary") %>%
  dplyr::select(Metric, Comparison, Method_Mean, EMPCA_Mean,
                Mean_Difference, CI_Lower, CI_Upper,
                Adjusted_P_One_Sided, Adjusted_P_Two_Sided)

cat("\n===== H3: SUPPLEMENTARY COMPARISONS AGAINST EM-PCA =====\n")

h3_supplementary_tests |> data.frame()



# ============================================================
# H3: CONTAMINATION-SPECIFIC SENSITIVITY ANALYSIS
# ============================================================


# ------------------------------------------------------------
# 23. Extract EM-PCA deterioration by contamination condition
# ------------------------------------------------------------

h3_empca_by_condition <- h3_rep_contamination %>%
  filter(Method == "EMPCA") %>%
  dplyr::select(Rep, Contamination, Metric, EMPCA_Deterioration = Rep_Mean)


# ------------------------------------------------------------
# 24. Construct contamination-specific paired differences
# ------------------------------------------------------------

h3_condition_paired <- h3_rep_contamination %>%
  filter(Method %in% h3_methods) %>%
  left_join(h3_empca_by_condition, by = c("Rep", "Contamination", "Metric")) %>%
  mutate(Difference = Rep_Mean - EMPCA_Deterioration,
         Comparison = paste(as.character(Method), "vs EMPCA"))

stopifnot(all(is.finite(h3_condition_paired$Difference)))


# ------------------------------------------------------------
# 25. Contamination-specific statistical tests
# ------------------------------------------------------------

h3_condition_tests <- h3_condition_paired %>%
  group_by(Method, Comparison, Contamination, Metric) %>%
  summarise(N = n(), Method_Mean = mean(Rep_Mean),
            EMPCA_Mean = mean(EMPCA_Deterioration),
            Mean_Difference = mean(Difference),
            SD_Difference = sd(Difference),
            MCSE = SD_Difference / sqrt(N),
            CI_Lower = Mean_Difference - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean_Difference + qt(1 - alpha / 2, df = N - 1) * MCSE,
            T_Value = if_else(MCSE > 0, Mean_Difference / MCSE, NA_real_),
            DF = N - 1,
            P_Value = 2 * pt(-abs(T_Value), df = DF),
            .groups = "drop") %>%
  group_by(Metric) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm")) %>%
  ungroup() %>%
  arrange(Metric, Contamination, Method)


# ------------------------------------------------------------
# 26. Extract AUC and Brier comparisons
# ------------------------------------------------------------

h3_condition_primary <- h3_condition_tests %>%
  filter(Metric %in% c("AUC_Loss", "Brier_Increase")) %>%
  dplyr::select(Metric, Contamination, Comparison,
                Mean_Difference, CI_Lower, CI_Upper, Adjusted_P)

cat("\n===== H3: CONTAMINATION-SPECIFIC COMPARISONS =====\n")

h3_condition_primary |> data.frame()



# ============================================================
# RQ3: RANKING OF CONTAMINATION SENSITIVITY
# ============================================================


# ------------------------------------------------------------
# 27. Rank methods by overall predictive deterioration
# ------------------------------------------------------------

h3_ranking <- h3_overall_summary %>%
  group_by(Metric) %>%
  mutate(Rank = min_rank(Mean)) %>%
  ungroup() %>%
  dplyr::select(Metric, Method, Mean, MCSE, CI_Lower, CI_Upper, Rank) %>%
  arrange(Metric, Rank)


# ------------------------------------------------------------
# 28. Present rankings in wide format
# ------------------------------------------------------------

h3_rank_table <- h3_ranking %>%
  dplyr::select(Method, Metric, Rank) %>%
  pivot_wider(names_from = Metric, values_from = Rank) %>%
  arrange(AUC_Loss, Brier_Increase)

cat("\n===== CONTAMINATION SENSITIVITY RANKINGS =====\n")

h3_rank_table |> data.frame()


# ------------------------------------------------------------
# 29. Identify least and most affected methods
# ------------------------------------------------------------

h3_extreme_methods <- h3_overall_summary %>%
  group_by(Metric) %>%
  summarise(Least_Affected = paste(as.character(Method[Mean == min(Mean)]),
                                   collapse = ", "),
            Minimum_Deterioration = min(Mean),
            Most_Affected = paste(as.character(Method[Mean == max(Mean)]),
                                  collapse = ", "),
            Maximum_Deterioration = max(Mean),
            Deterioration_Range = max(Mean) - min(Mean),
            .groups = "drop")

cat("\n===== MOST AND LEAST AFFECTED METHODS =====\n")

h3_extreme_methods |> data.frame()




# ============================================================
# ORGANISE SECTION 4.4.3 RESULTS
# ============================================================

section_443_results <- list(
  
  Validation = h3_validation,
  Predictive_Deterioration = h3_deterioration,
  Replication_Means = h3_rep_means,
  
  Overall_Summary = h3_overall_summary,
  Contamination_Summary = h3_contamination_summary,
  Contamination_Table = h3_contamination_table,
  
  Contamination_Main_Effect = h3_contamination_main_effect,
  Interaction_Tests = h3_interaction_tests,
  
  H3_Planned_Tests = h3_planned_tests,
  H3_Primary_Tests = h3_primary_tests,
  H3_Supplementary_Tests = h3_supplementary_tests,
  H3_Condition_Tests = h3_condition_tests,
  H3_Condition_Primary = h3_condition_primary,
  
  Sensitivity_Ranking = h3_ranking,
  Rank_Table = h3_rank_table,
  Extreme_Methods = h3_extreme_methods,
  
  Table_4_3 = table_43,
  Table_4_3_CI = table_43_ci,
  Figure_4_2 = figure_42
)

cat("\n===== SECTION 4.4.3 COMPLETE =====\n")

names(section_443_results)


# ============================================================
# OBJECTIVE ONE: CONSOLIDATED RESULTS
# ============================================================

objective1_results <- list(
  
  Overall_Performance = section_441_results,
  Missingness_Analysis = section_442_results,
  Contamination_Analysis = section_443_results,
  
  Table_4_2 = table_42,
  Table_4_3 = table_43,
  
  Figure_4_1 = figure_41,
  Figure_4_2 = figure_42,
  
  H1_Interaction_Tests = h1_interaction_tests,
  H1_Primary_Tests = h1_primary_tests,
  H1_Low_Summary = h1_low_summary,
  
  H3_Interaction_Tests = h3_interaction_tests,
  H3_Primary_Tests = h3_primary_tests,
  H3_Condition_Tests = h3_condition_primary
)

cat("\n===== OBJECTIVE ONE ANALYSIS COMPLETE =====\n")

names(objective1_results)


# OUTPUTS

h3_validation |> data.frame()

table_43 |> data.frame()

h3_contamination_table |> data.frame()

h3_interaction_tests |> data.frame()

h3_primary_tests |> data.frame()

h3_condition_primary |> data.frame()

h3_extreme_methods |> data.frame()

print(figure_42)


################################################################################



















################################################################################



# ============================================================
# SECTION 4.5: OBJECTIVE TWO
# PREDICTIVE DETERIORATION UNDER DEPLOYMENT MISSINGNESS
# ============================================================


# ------------------------------------------------------------
# 1. Extract raw deployment performance
# ------------------------------------------------------------

o2_raw <- analysis_ready_data_V2$Objective2_Raw %>%
  mutate(Rep = factor(Rep),
         Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         Scenario = factor(Scenario, levels = c("D0", "D1", "D2")),
         MissingPct = round(MissingRate * 100),
         Abs_CITL = abs(CITL),
         Slope_Deviation = abs(Calibration_Slope - 1))


# ------------------------------------------------------------
# 2. Extract deployment deterioration
# ------------------------------------------------------------

o2_loss <- analysis_ready_data_V2$Objective2_DeploymentLoss %>%
  mutate(Rep = factor(Rep),
         Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         Scenario = factor(Scenario, levels = c("D1", "D2")),
         MissingPct = round(MissingRate * 100))


# ------------------------------------------------------------
# 3. Define performance and deterioration measures
# ------------------------------------------------------------

o2_metrics <- c("AUC", "Brier", "Scaled_Brier", "LogLoss",
                "CITL", "Calibration_Slope")

o2_loss_metrics <- c("AUC_Loss", "Brier_Increase", "Scaled_Brier_Loss",
                     "LogLoss_Increase", "CITL_Abs_Change",
                     "Slope_Deviation_Change")

o2_primary_metrics <- c("AUC_Loss", "Brier_Increase")

o2_loss_labels <- c(
  AUC_Loss = "AUC loss",
  Brier_Increase = "Brier score increase",
  Scaled_Brier_Loss = "Scaled Brier score loss",
  LogLoss_Increase = "Logarithmic loss increase",
  CITL_Abs_Change = "Absolute CITL change",
  Slope_Deviation_Change = "Calibration slope deviation change"
)


# ------------------------------------------------------------
# 4. Validate available deployment scenarios
# ------------------------------------------------------------

o2_scenario_check <- o2_raw %>%
  group_by(Scenario) %>%
  summarise(Observations = n(), Replications = n_distinct(Rep),
            Methods = n_distinct(Method), Missingness_Levels = n_distinct(MissingLabel),
            Contamination_Levels = n_distinct(Contamination), .groups = "drop")

o2_loss_check <- o2_loss %>%
  group_by(Scenario) %>%
  summarise(Observations = n(), Replications = n_distinct(Rep),
            Methods = n_distinct(Method), Missingness_Levels = n_distinct(MissingLabel),
            Contamination_Levels = n_distinct(Contamination), .groups = "drop")

cat("\n===== RAW DEPLOYMENT PERFORMANCE VALIDATION =====\n")

o2_scenario_check |> data.frame()

cat("\n===== DEPLOYMENT DETERIORATION VALIDATION =====\n")

o2_loss_check |> data.frame()

stopifnot(
  nrow(o2_raw) == total_conditions * 3,
  nrow(o2_loss) == total_conditions * 2,
  !anyNA(o2_raw$Scenario),
  !anyNA(o2_loss$Scenario),
  !anyDuplicated(o2_raw[c("Rep", "ConditionKey", "Scenario")]),
  !anyDuplicated(o2_loss[c("Rep", "ConditionKey", "Scenario")]),
  all(is.finite(as.matrix(o2_raw[o2_metrics]))),
  all(is.finite(as.matrix(o2_loss[o2_loss_metrics])))
)







# ============================================================
# SECTION 4.5.1: PERFORMANCE ACROSS DEPLOYMENT SCENARIOS
# ============================================================


# ------------------------------------------------------------
# 5. Convert raw performance to long format
# ------------------------------------------------------------

o2_raw_long <- o2_raw %>%
  dplyr::select(Rep, ConditionKey, Method, MissingLabel, MissingPct,
                Contamination, Scenario, all_of(o2_metrics)) %>%
  pivot_longer(cols = all_of(o2_metrics), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = o2_metrics)) %>%
  arrange(Metric, Scenario, Rep)


# ------------------------------------------------------------
# 6. Replication-level performance by deployment scenario
# ------------------------------------------------------------

o2_rep_scenario <- o2_raw_long %>%
  group_by(Rep, Scenario, Metric) %>%
  summarise(Rep_Mean = mean(Value), N_Conditions = n(), .groups = "drop")

stopifnot(all(o2_rep_scenario$N_Conditions == n_conditions))


# ------------------------------------------------------------
# 7. Monte Carlo summary across deployment scenarios
# ------------------------------------------------------------

o2_scenario_summary <- o2_rep_scenario %>%
  group_by(Scenario, Metric) %>%
  summarise(N = n(), Mean = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Scenario, Metric)

stopifnot(all(o2_scenario_summary$N == n_replications))

cat("\n===== MONTE CARLO PERFORMANCE BY DEPLOYMENT SCENARIO =====\n")

o2_scenario_summary |> data.frame()


# ------------------------------------------------------------
# TABLE 4.4
# Mean predictive performance across deployment scenarios
# ------------------------------------------------------------

table_44 <- o2_scenario_summary %>%
  dplyr::select(Scenario, Metric, Mean) %>%
  pivot_wider(names_from = Metric, values_from = Mean) %>%
  dplyr::select(Scenario, AUC, Brier, Scaled_Brier, LogLoss, CITL, Calibration_Slope) %>%
  mutate(across(all_of(o2_metrics), ~ round(.x, 4))) %>%
  arrange(Scenario)

cat("\n===== TABLE 4.4: PERFORMANCE ACROSS DEPLOYMENT SCENARIOS =====\n")

table_44 |> data.frame()


# ------------------------------------------------------------
# 8. Supplementary table with 95% confidence intervals
# ------------------------------------------------------------

table_44_ci <- o2_scenario_summary %>%
  mutate(Estimate = sprintf("%.4f (%.4f, %.4f)", Mean, CI_Lower, CI_Upper)) %>%
  dplyr::select(Scenario, Metric, Estimate) %>%
  pivot_wider(names_from = Metric, values_from = Estimate) %>%
  arrange(Scenario)

cat("\n===== DEPLOYMENT PERFORMANCE WITH 95% CI =====\n")

table_44_ci |> data.frame()



# ============================================================
# SECTION 4.5.2: DEPLOYMENT DETERIORATION BY METHOD
# ============================================================


# ------------------------------------------------------------
# 9. Convert deployment deterioration to long format
# ------------------------------------------------------------

o2_loss_long <- o2_loss %>%
  dplyr::select(Rep, ConditionKey, Method, MissingLabel, MissingPct,
                Contamination, Scenario, all_of(o2_loss_metrics)) %>%
  pivot_longer(cols = all_of(o2_loss_metrics),
               names_to = "Metric", values_to = "Deterioration") %>%
  mutate(Metric = factor(Metric, levels = o2_loss_metrics)) %>%
  arrange(Metric, Method, Scenario, MissingPct, Rep)


# ------------------------------------------------------------
# 10. Replication-level deterioration by method and scenario
# ------------------------------------------------------------

o2_rep_method <- o2_loss_long %>%
  group_by(Rep, Method, Scenario, Metric) %>%
  summarise(Rep_Mean = mean(Deterioration), N_Conditions = n(), .groups = "drop") %>%
  arrange(Metric, Method, Scenario, Rep)

stopifnot(all(o2_rep_method$N_Conditions == 24))


# ------------------------------------------------------------
# 11. Monte Carlo deterioration summary by method
# ------------------------------------------------------------

o2_method_summary <- o2_rep_method %>%
  group_by(Method, Scenario, Metric) %>%
  summarise(N = n(), Mean = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Metric, Method, Scenario)

stopifnot(all(o2_method_summary$N == n_replications))

cat("\n===== DEPLOYMENT DETERIORATION BY METHOD =====\n")

o2_method_summary |> data.frame()






# ============================================================
# TABLE 4.5: DEPLOYMENT-RELATED PREDICTIVE DETERIORATION
# ============================================================


# ------------------------------------------------------------
# 12. Principal deterioration measures
# ------------------------------------------------------------

table_45 <- o2_method_summary %>%
  filter(Metric %in% o2_primary_metrics) %>%
  dplyr::select(Method, Scenario, Metric, Mean) %>%
  pivot_wider(names_from = c(Scenario, Metric), values_from = Mean,
              names_glue = "{Scenario}_{Metric}") %>%
  dplyr::select(Method, D1_AUC_Loss, D2_AUC_Loss,
                D1_Brier_Increase, D2_Brier_Increase) %>%
  mutate(across(where(is.numeric), ~ round(.x, 5))) %>%
  arrange(Method)

cat("\n===== TABLE 4.5: DEPLOYMENT DETERIORATION BY METHOD =====\n")

table_45 |> data.frame()


# ------------------------------------------------------------
# 13. Table 4.5 with 95% confidence intervals
# ------------------------------------------------------------

table_45_ci <- o2_method_summary %>%
  filter(Metric %in% o2_primary_metrics) %>%
  mutate(Estimate = sprintf("%.5f (%.5f, %.5f)", Mean, CI_Lower, CI_Upper)) %>%
  dplyr::select(Method, Scenario, Metric, Estimate) %>%
  pivot_wider(names_from = c(Scenario, Metric), values_from = Estimate,
              names_glue = "{Scenario}_{Metric}") %>%
  dplyr::select(Method, D1_AUC_Loss, D2_AUC_Loss,
                D1_Brier_Increase, D2_Brier_Increase) %>%
  arrange(Method)

cat("\n===== METHOD-SPECIFIC DETERIORATION WITH 95% CI =====\n")

table_45_ci |> data.frame()


# ------------------------------------------------------------
# 14. Supplementary table for all deterioration measures
# ------------------------------------------------------------

o2_complete_deterioration <- o2_method_summary %>%
  dplyr::select(Method, Scenario, Metric, Mean) %>%
  pivot_wider(names_from = Metric, values_from = Mean) %>%
  dplyr::select(Method, Scenario, all_of(o2_loss_metrics)) %>%
  mutate(across(all_of(o2_loss_metrics), ~ round(.x, 5))) %>%
  arrange(Method, Scenario)

cat("\n===== COMPLETE DEPLOYMENT DETERIORATION SUMMARY =====\n")

o2_complete_deterioration |> data.frame()





# ============================================================
# SECTION 4.5.3: DEVELOPMENT-DEPLOYMENT MISSINGNESS MISMATCH
# ============================================================


# ------------------------------------------------------------
# 15. Replication-level deterioration by missingness
# ------------------------------------------------------------

o2_rep_missingness <- o2_loss_long %>%
  group_by(Rep, Method, Scenario, MissingLabel, MissingPct, Metric) %>%
  summarise(Rep_Mean = mean(Deterioration), N_Conditions = n(), .groups = "drop") %>%
  arrange(Metric, Method, Scenario, MissingPct, Rep)

stopifnot(all(o2_rep_missingness$N_Conditions == 4))


# ------------------------------------------------------------
# 16. Monte Carlo summaries by missingness and scenario
# ------------------------------------------------------------

o2_missingness_summary <- o2_rep_missingness %>%
  group_by(Method, Scenario, MissingLabel, MissingPct, Metric) %>%
  summarise(N = n(), Mean = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Metric, Method, Scenario, MissingPct)


# ------------------------------------------------------------
# 17. Overall deterioration by missingness and scenario
# ------------------------------------------------------------

o2_missingness_overall <- o2_rep_missingness %>%
  group_by(Rep, Scenario, MissingLabel, MissingPct, Metric) %>%
  summarise(Rep_Mean = mean(Rep_Mean), .groups = "drop") %>%
  group_by(Scenario, MissingLabel, MissingPct, Metric) %>%
  summarise(N = n(), Mean = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Metric, Scenario, MissingPct)


# ------------------------------------------------------------
# 18. Supporting table by missingness proportion
# ------------------------------------------------------------

o2_missingness_table <- o2_missingness_overall %>%
  filter(Metric %in% o2_primary_metrics) %>%
  dplyr::select(MissingLabel, MissingPct, Scenario, Metric, Mean) %>%
  pivot_wider(names_from = c(Scenario, Metric), values_from = Mean,
              names_glue = "{Scenario}_{Metric}") %>%
  dplyr::select(MissingLabel, MissingPct, D1_AUC_Loss, D2_AUC_Loss,
                D1_Brier_Increase, D2_Brier_Increase) %>%
  arrange(MissingPct) %>%
  mutate(across(where(is.numeric), ~ round(.x, 5)))

cat("\n===== DEPLOYMENT DETERIORATION BY MISSINGNESS =====\n")

o2_missingness_table |> data.frame()




# ============================================================
# D1 VERSUS D2 COMPARISONS
# ============================================================


# ------------------------------------------------------------
# 19. Construct matched D1 and D2 deterioration
# ------------------------------------------------------------

o2_d1d2_paired <- o2_loss_long %>%
  dplyr::select(Rep, ConditionKey, Method, MissingLabel, MissingPct,
                Contamination, Metric, Scenario, Deterioration) %>%
  pivot_wider(names_from = Scenario, values_from = Deterioration) %>%
  mutate(D2_minus_D1 = D2 - D1) %>%
  arrange(Metric, Method, MissingPct, Contamination, Rep)

stopifnot(
  nrow(o2_d1d2_paired) == total_conditions * length(o2_loss_metrics),
  all(is.finite(o2_d1d2_paired$D1)),
  all(is.finite(o2_d1d2_paired$D2))
)


# ------------------------------------------------------------
# 20. Verify that D1 and D2 coincide at M50
# ------------------------------------------------------------

o2_m50_validation <- o2_d1d2_paired %>%
  filter(MissingPct == 50) %>%
  group_by(Metric) %>%
  summarise(N_Comparisons = n(),
            Mean_Difference = mean(D2_minus_D1),
            Maximum_Absolute_Difference = max(abs(D2_minus_D1)),
            Identical_Within_Tolerance = all(abs(D2_minus_D1) < 1e-12),
            .groups = "drop")

cat("\n===== M50 IDENTITY VALIDATION =====\n")

o2_m50_validation |> data.frame()

stopifnot(
  nrow(o2_m50_validation) == length(o2_loss_metrics),
  all(o2_m50_validation$N_Comparisons == n_replications * 7 * 4),
  all(o2_m50_validation$Identical_Within_Tolerance)
)


# ------------------------------------------------------------
# 21. Replication-level D2 minus D1 differences
# ------------------------------------------------------------

o2_d1d2_rep <- o2_d1d2_paired %>%
  group_by(Rep, Method, MissingLabel, MissingPct, Metric) %>%
  summarise(Mean_Difference = mean(D2_minus_D1), .groups = "drop")


# ------------------------------------------------------------
# 22. Overall D2 minus D1 summary
# ------------------------------------------------------------

o2_d1d2_summary <- o2_d1d2_rep %>%
  group_by(Rep, MissingLabel, MissingPct, Metric) %>%
  summarise(Rep_Difference = mean(Mean_Difference), .groups = "drop") %>%
  group_by(MissingLabel, MissingPct, Metric) %>%
  summarise(N = n(), Mean_D2minusD1 = mean(Rep_Difference),
            SD = sd(Rep_Difference), MCSE = SD / sqrt(N),
            CI_Lower = Mean_D2minusD1 - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean_D2minusD1 + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Metric, MissingPct)


# ------------------------------------------------------------
# 23. Complete D2 minus D1 table including M50
# ------------------------------------------------------------

o2_d1d2_table <- o2_d1d2_summary %>%
  dplyr::select(MissingLabel, MissingPct, Metric, Mean_D2minusD1) %>%
  pivot_wider(names_from = Metric, values_from = Mean_D2minusD1) %>%
  arrange(MissingPct) %>%
  mutate(across(all_of(o2_loss_metrics), ~ round(.x, 5)))

cat("\n===== MEAN D2 MINUS D1 DETERIORATION =====\n")

o2_d1d2_table |> data.frame()




# ============================================================
# FIGURE 4.3
# Predictive deterioration across deployment scenarios
# ============================================================


# ------------------------------------------------------------
# 24. Prepare plotting dataset
# ------------------------------------------------------------

o2_figure_data <- o2_missingness_summary %>%
  filter(Metric %in% o2_primary_metrics) %>%
  mutate(Metric = factor(Metric, levels = o2_primary_metrics),
         Scenario = factor(Scenario, levels = c("D1", "D2")),
         Method = factor(Method, levels = method_levels))

o2_figure_metric_labels <- c(
  AUC_Loss = "AUC loss",
  Brier_Increase = "Brier score increase"
)

o2_figure_scenario_labels <- c(
  D1 = "D1: Matched missingness",
  D2 = "D2: Fixed 50% missingness"
)


# ------------------------------------------------------------
# 25. Construct Figure 4.3
# ------------------------------------------------------------

figure_43 <- ggplot(o2_figure_data,
                    aes(x = MissingPct, y = Mean, colour = Method,
                        shape = Method, linetype = Method, group = Method)) +
  
  geom_hline(yintercept = 0, colour = "grey55",
             linetype = "dotted", linewidth = 0.5) +
  
  geom_vline(xintercept = 50, colour = "grey45",
             linetype = "dashed", linewidth = 0.6) +
  
  geom_line(linewidth = 0.8) +
  
  geom_point(size = 2.5, stroke = 0.9) +
  
  facet_grid(Metric ~ Scenario, scales = "free_y",
             labeller = labeller(Metric = o2_figure_metric_labels,
                                 Scenario = o2_figure_scenario_labels)) +
  
  scale_x_continuous(breaks = c(5, 15, 30, 45, 50, 60),
                     labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0.04, 0.04))) +
  
  scale_y_continuous(labels = scales::label_number(accuracy = 0.001),
                     expand = expansion(mult = c(0.08, 0.08))) +
  
  scale_colour_manual(values = method_colours, labels = method_labels) +
  
  scale_shape_manual(values = method_shapes, labels = method_labels) +
  
  scale_linetype_manual(values = method_lines, labels = method_labels) +
  
  labs(x = "Development missingness proportion",
       y = "Mean predictive deterioration relative to D0",
       colour = "Imputation method", shape = "Imputation method",
       linetype = "Imputation method") +
  
  guides(colour = guide_legend(nrow = 2, byrow = TRUE),
         shape = guide_legend(nrow = 2, byrow = TRUE),
         linetype = guide_legend(nrow = 2, byrow = TRUE)) +
  
  theme_bw(base_size = 12) +
  
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 10),
    legend.key.width = grid::unit(1.3, "cm"),
    strip.background = element_rect(fill = "grey95", colour = "black"),
    strip.text = element_text(face = "bold", size = 10.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
    panel.spacing = grid::unit(1, "lines"),
    plot.margin = margin(10, 12, 10, 10)
  )

print(figure_43)



# ============================================================
# SUPPLEMENTARY FIGURE: D2 MINUS D1
# ============================================================

o2_d1d2_method <- o2_d1d2_rep %>%
  group_by(Method, MissingLabel, MissingPct, Metric) %>%
  summarise(N = n(), Mean_D2minusD1 = mean(Mean_Difference),
            SD = sd(Mean_Difference), MCSE = SD / sqrt(N),
            CI_Lower = Mean_D2minusD1 - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean_D2minusD1 + qt(1 - alpha / 2, df = N - 1) * MCSE,
            .groups = "drop")

figure_43_supplementary <- o2_d1d2_method %>%
  filter(Metric %in% o2_primary_metrics) %>%
  ggplot(aes(x = MissingPct, y = Mean_D2minusD1, colour = Method,
             shape = Method, linetype = Method, group = Method)) +
  
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "black", linewidth = 0.6) +
  
  geom_vline(xintercept = 50, linetype = "dotted",
             colour = "grey40", linewidth = 0.6) +
  
  geom_line(linewidth = 0.8) +
  
  geom_point(size = 2.6, stroke = 0.9) +
  
  facet_wrap(~ Metric, scales = "free_y", ncol = 2,
             labeller = as_labeller(o2_figure_metric_labels)) +
  
  scale_x_continuous(breaks = c(5, 15, 30, 45, 50, 60),
                     labels = function(x) paste0(x, "%")) +
  
  scale_y_continuous(labels = scales::label_number(accuracy = 0.001)) +
  
  scale_colour_manual(values = method_colours, labels = method_labels) +
  scale_shape_manual(values = method_shapes, labels = method_labels) +
  scale_linetype_manual(values = method_lines, labels = method_labels) +
  
  labs(x = "Development missingness proportion",
       y = "Difference in deterioration (D2 − D1)",
       colour = "Imputation method", shape = "Imputation method",
       linetype = "Imputation method") +
  
  guides(colour = guide_legend(nrow = 2, byrow = TRUE),
         shape = guide_legend(nrow = 2, byrow = TRUE),
         linetype = guide_legend(nrow = 2, byrow = TRUE)) +
  
  theme_bw(base_size = 12) +
  
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 10),
    legend.key.width = grid::unit(1.3, "cm"),
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    panel.grid.minor = element_blank()
  )

print(figure_43_supplementary)



# ============================================================
# SECTION 4.5.4: STATISTICAL ASSESSMENT OF H2
# ============================================================


# ------------------------------------------------------------
# 26. Overall replication-level deployment deterioration
# ------------------------------------------------------------

h2_rep_means <- o2_loss_long %>%
  group_by(Rep, Scenario, Metric) %>%
  summarise(Rep_Loss = mean(Deterioration), N_Conditions = n(), .groups = "drop") %>%
  arrange(Metric, Scenario, Rep)

stopifnot(all(h2_rep_means$N_Conditions == n_conditions))


# ------------------------------------------------------------
# 27. Paired replication-level hypothesis tests
# ------------------------------------------------------------

h2_tests <- h2_rep_means %>%
  group_by(Scenario, Metric) %>%
  summarise(N = n(), Mean_Loss = mean(Rep_Loss),
            Median_Loss = median(Rep_Loss), SD = sd(Rep_Loss),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean_Loss - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean_Loss + qt(1 - alpha / 2, df = N - 1) * MCSE,
            T_Value = if_else(MCSE > 0, Mean_Loss / MCSE, NA_real_),
            DF = N - 1,
            P_One_Sided = pt(T_Value, df = DF, lower.tail = FALSE),
            P_Two_Sided = 2 * pt(-abs(T_Value), df = DF),
            N_Worse = sum(Rep_Loss > 0),
            Percent_Worse = 100 * mean(Rep_Loss > 0),
            .groups = "drop") %>%
  mutate(Comparison = paste(Scenario, "vs D0"),
         Test_Type = if_else(Metric %in% o2_primary_metrics,
                             "Primary", "Supplementary")) %>%
  group_by(Test_Type) %>%
  mutate(Adjusted_P_One_Sided = p.adjust(P_One_Sided, method = "holm"),
         Adjusted_P_Two_Sided = p.adjust(P_Two_Sided, method = "holm")) %>%
  ungroup() %>%
  arrange(Test_Type, Metric, Scenario)

stopifnot(all(h2_tests$N == n_replications))


# ------------------------------------------------------------
# 28. Primary H2 tests
# ------------------------------------------------------------

h2_primary_tests <- h2_tests %>%
  filter(Test_Type == "Primary") %>%
  dplyr::select(Metric, Comparison, N, Mean_Loss, MCSE, CI_Lower, CI_Upper,
                T_Value, DF, P_One_Sided, Adjusted_P_One_Sided,
                P_Two_Sided, Adjusted_P_Two_Sided, Percent_Worse)

cat("\n===== H2: PRIMARY STATISTICAL TESTS =====\n")

h2_primary_tests |> data.frame()


# ------------------------------------------------------------
# 29. Supplementary H2 tests
# ------------------------------------------------------------

h2_supplementary_tests <- h2_tests %>%
  filter(Test_Type == "Supplementary") %>%
  dplyr::select(Metric, Comparison, Mean_Loss, MCSE, CI_Lower, CI_Upper,
                Adjusted_P_One_Sided, Adjusted_P_Two_Sided, Percent_Worse)

cat("\n===== H2: SUPPLEMENTARY STATISTICAL TESTS =====\n")

h2_supplementary_tests |> data.frame()



# ============================================================
# METHOD-SPECIFIC H2 TESTS
# ============================================================


# ------------------------------------------------------------
# 30. Test deterioration separately for each method
# ------------------------------------------------------------

h2_method_tests <- o2_rep_method %>%
  group_by(Method, Scenario, Metric) %>%
  summarise(N = n(), Mean_Loss = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean_Loss - qt(1 - alpha / 2, df = N - 1) * MCSE,
            CI_Upper = Mean_Loss + qt(1 - alpha / 2, df = N - 1) * MCSE,
            T_Value = if_else(MCSE > 0, Mean_Loss / MCSE, NA_real_),
            DF = N - 1,
            P_One_Sided = pt(T_Value, df = DF, lower.tail = FALSE),
            P_Two_Sided = 2 * pt(-abs(T_Value), df = DF),
            Percent_Worse = 100 * mean(Rep_Mean > 0),
            .groups = "drop") %>%
  group_by(Metric) %>%
  mutate(Adjusted_P_One_Sided = p.adjust(P_One_Sided, method = "holm"),
         Adjusted_P_Two_Sided = p.adjust(P_Two_Sided, method = "holm")) %>%
  ungroup() %>%
  arrange(Metric, Scenario, Method)


# ------------------------------------------------------------
# 31. Extract primary method-specific tests
# ------------------------------------------------------------

h2_method_primary <- h2_method_tests %>%
  filter(Metric %in% o2_primary_metrics) %>%
  dplyr::select(Method, Scenario, Metric, Mean_Loss, CI_Lower, CI_Upper,
                Adjusted_P_One_Sided, Adjusted_P_Two_Sided, Percent_Worse)

cat("\n===== H2: METHOD-SPECIFIC DETERIORATION TESTS =====\n")

h2_method_primary |> data.frame()



# ============================================================
# EFFECT OF IMPUTATION METHOD ON DEPLOYMENT DETERIORATION
# ============================================================


# ------------------------------------------------------------
# 32. Check required package
# ------------------------------------------------------------

# Run once if the package is not installed:
# install.packages("afex")

if (!requireNamespace("afex", quietly = TRUE)) {
  stop("Install the afex package before running the repeated-measures analysis.")
}


# ------------------------------------------------------------
# 33. Prepare replication-level repeated-measures data
# ------------------------------------------------------------

h2_model_data <- o2_rep_method %>%
  filter(Metric %in% o2_primary_metrics) %>%
  mutate(Rep = factor(Rep), Method = factor(Method, levels = method_levels),
         Scenario = factor(Scenario, levels = c("D1", "D2")))

stopifnot(
  !anyDuplicated(h2_model_data[c("Rep", "Method", "Scenario", "Metric")]),
  nrow(h2_model_data) == n_replications * 7 * 2 * 2
)


# ------------------------------------------------------------
# 34. Fit repeated-measures models
# ------------------------------------------------------------

h2_models <- setNames(vector("list", length(o2_primary_metrics)), o2_primary_metrics)

for (metric in o2_primary_metrics) {
  
  cat("\nFitting repeated-measures model for:", metric, "\n")
  
  current_data <- h2_model_data %>% filter(Metric == metric)
  
  h2_models[[metric]] <- afex::aov_ez(
    id = "Rep", dv = "Rep_Mean", data = as.data.frame(current_data),
    within = c("Method", "Scenario"),
    type = 3, anova_table = list(correction = "GG", es = "pes")
  )
}


# ------------------------------------------------------------
# 35. Extract omnibus statistical tests
# ------------------------------------------------------------

h2_omnibus_results <- purrr::imap_dfr(h2_models, function(model, metric) {
  
  result <- as.data.frame(model$anova_table) %>%
    tibble::rownames_to_column("Effect")
  
  result %>%
    transmute(Metric = metric, Effect, NumDF = `num Df`, DenDF = `den Df`,
              F_Value = F, Partial_Eta_Squared = pes, P_Value = `Pr(>F)`)
}) %>%
  group_by(Effect) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm")) %>%
  ungroup()

cat("\n===== H2: REPEATED-MEASURES OMNIBUS TESTS =====\n")

h2_omnibus_results |> data.frame()



# ============================================================
# PAIRWISE COMPARISONS OF DEPLOYMENT DETERIORATION
# ============================================================


# ------------------------------------------------------------
# 36. Restructure method-specific deterioration
# ------------------------------------------------------------

h2_method_wide <- o2_rep_method %>%
  filter(Metric %in% o2_primary_metrics) %>%
  dplyr::select(Rep, Scenario, Metric, Method, Rep_Mean) %>%
  pivot_wider(names_from = Method, values_from = Rep_Mean)

stopifnot(!anyNA(h2_method_wide))

h2_method_pairs <- combn(method_levels, 2, simplify = FALSE)


# ------------------------------------------------------------
# 37. Paired comparisons between imputation methods
# ------------------------------------------------------------

h2_pairwise <- purrr::map_dfr(h2_method_pairs, function(pair) {
  
  h2_method_wide %>%
    mutate(Difference = .data[[pair[1]]] - .data[[pair[2]]]) %>%
    group_by(Scenario, Metric) %>%
    summarise(Method_1 = pair[1], Method_2 = pair[2],
              N = n(), Mean_Difference = mean(Difference),
              SD = sd(Difference), MCSE = SD / sqrt(N),
              CI_Lower = Mean_Difference - qt(1 - alpha / 2, df = N - 1) * MCSE,
              CI_Upper = Mean_Difference + qt(1 - alpha / 2, df = N - 1) * MCSE,
              T_Value = if_else(MCSE > 0, Mean_Difference / MCSE, NA_real_),
              DF = N - 1,
              P_Value = 2 * pt(-abs(T_Value), df = DF),
              .groups = "drop")
  
}) %>%
  group_by(Scenario, Metric) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm"),
         Significant = Adjusted_P < alpha) %>%
  ungroup() %>%
  arrange(Metric, Scenario, Adjusted_P)


# ------------------------------------------------------------
# 38. Summary of pairwise comparisons
# ------------------------------------------------------------

h2_pairwise_summary <- h2_pairwise %>%
  group_by(Metric, Scenario) %>%
  summarise(Total_Comparisons = n(),
            Significant_Comparisons = sum(Significant, na.rm = TRUE),
            Nonestimable_Comparisons = sum(is.na(Adjusted_P)),
            Maximum_Absolute_Difference = max(abs(Mean_Difference)),
            .groups = "drop")

cat("\n===== H2: SUMMARY OF PAIRWISE COMPARISONS =====\n")

h2_pairwise_summary |> data.frame()


# ------------------------------------------------------------
# 39. Identify significant method comparisons
# ------------------------------------------------------------

h2_significant_pairs <- h2_pairwise %>%
  filter(Significant) %>%
  dplyr::select(Metric, Scenario, Method_1, Method_2,
                Mean_Difference, CI_Lower, CI_Upper, Adjusted_P)

cat("\n===== SIGNIFICANT METHOD COMPARISONS =====\n")

h2_significant_pairs |> data.frame()



# ============================================================
# STATISTICAL COMPARISON OF D1 AND D2
# ============================================================


# ------------------------------------------------------------
# 40. Test D2 minus D1 at each missingness proportion
# ------------------------------------------------------------

h2_d1d2_tests <- o2_d1d2_summary %>%
  filter(Metric %in% o2_primary_metrics) %>%
  mutate(DF = N - 1,
         T_Value = if_else(MissingPct != 50 & MCSE > 0,
                           Mean_D2minusD1 / MCSE, NA_real_),
         P_Value = 2 * pt(-abs(T_Value), df = DF)) %>%
  group_by(Metric) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm",
                               n = sum(!is.na(P_Value)))) %>%
  ungroup() %>%
  mutate(Comparison_Status = case_when(
    MissingPct == 50 ~ "Identical by design",
    is.na(Adjusted_P) ~ "Not estimable",
    Adjusted_P < alpha & Mean_D2minusD1 > 0 ~ "D2 greater deterioration",
    Adjusted_P < alpha & Mean_D2minusD1 < 0 ~ "D1 greater deterioration",
    TRUE ~ "No significant difference"
  )) %>%
  dplyr::select(Metric, MissingLabel, MissingPct, Mean_D2minusD1,
                MCSE, CI_Lower, CI_Upper, Adjusted_P, Comparison_Status) %>%
  arrange(Metric, MissingPct)

cat("\n===== D1 VERSUS D2 STATISTICAL COMPARISONS =====\n")

h2_d1d2_tests |> data.frame()



# ============================================================
# OBJECTIVE TWO: CONSOLIDATED RESULTS
# ============================================================

objective2_results <- list(
  
  Scenario_Validation = o2_scenario_check,
  Loss_Validation = o2_loss_check,
  M50_Validation = o2_m50_validation,
  
  Scenario_Performance = o2_scenario_summary,
  Deployment_Loss_Summary = o2_method_summary,
  Complete_Deterioration = o2_complete_deterioration,
  
  Missingness_Summary = o2_missingness_summary,
  Missingness_Overall = o2_missingness_overall,
  Missingness_Table = o2_missingness_table,
  
  D1_D2_Summary = o2_d1d2_summary,
  D1_D2_By_Method = o2_d1d2_method,
  D1_D2_Table = o2_d1d2_table,
  D1_D2_Tests = h2_d1d2_tests,
  
  H2_Tests = h2_tests,
  H2_Primary_Tests = h2_primary_tests,
  H2_Supplementary_Tests = h2_supplementary_tests,
  H2_Method_Tests = h2_method_tests,
  H2_Method_Primary = h2_method_primary,
  
  Models = h2_models,
  Omnibus_Tests = h2_omnibus_results,
  Pairwise_Contrasts = h2_pairwise,
  Pairwise_Summary = h2_pairwise_summary,
  Significant_Pairs = h2_significant_pairs,
  
  Table_4_4 = table_44,
  Table_4_4_CI = table_44_ci,
  Table_4_5 = table_45,
  Table_4_5_CI = table_45_ci,
  
  Figure_4_3 = figure_43,
  Figure_4_3_Supplementary = figure_43_supplementary
  
)

cat("\n===== OBJECTIVE TWO ANALYSIS COMPLETE =====\n")

names(objective2_results)



# OUTPUT

table_44 |> data.frame()

table_45 |> data.frame()

o2_missingness_table |> data.frame()

o2_m50_validation |> data.frame()

o2_d1d2_table |> data.frame()

h2_primary_tests |> data.frame()

h2_omnibus_results |> data.frame()

h2_pairwise_summary |> data.frame()

h2_d1d2_tests |> data.frame()

print(figure_43)

print(figure_43_supplementary)





################################################################################



















################################################################################






# ============================================================
# SECTION 4.6: OBJECTIVE THREE
# CLINICAL UTILITY ACROSS IMPUTATION METHODS
# ============================================================


# ------------------------------------------------------------
# 1. Extract clinical utility results
# ------------------------------------------------------------

o3_clinical <- analysis_ready_data_V2$Objective3_Clinical %>%
  mutate(Rep = factor(Rep),
         Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         Scenario = factor(Scenario, levels = c("D0", "D1", "D2")),
         MissingPct = round(MissingRate * 100))


# ------------------------------------------------------------
# 2. Extract decision curve results
# ------------------------------------------------------------

o3_curves <- analysis_ready_data_V2$Objective3_Curves %>%
  mutate(Rep = factor(Rep),
         Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         Scenario = factor(Scenario, levels = c("D0", "D1", "D2")),
         MissingPct = round(MissingRate * 100),
         Threshold = round(Threshold, 2))


# ------------------------------------------------------------
# 3. Extract corresponding AUC results
# ------------------------------------------------------------

o3_auc <- analysis_ready_data_V2$Objective2_Raw %>%
  mutate(Rep = factor(Rep),
         Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         Scenario = factor(Scenario, levels = c("D0", "D1", "D2")),
         MissingPct = round(MissingRate * 100)) %>%
  dplyr::select(Rep, ConditionKey, Method, MissingLabel, MissingPct,
                Contamination, Scenario, AUC)


# ------------------------------------------------------------
# 4. Define clinical performance measures
# ------------------------------------------------------------

o3_metrics <- c("NB_20", "NB_30", "MeanNB_10_40")

o3_metric_labels <- c(
  NB_20 = "Net benefit at 20%",
  NB_30 = "Net benefit at 30%",
  MeanNB_10_40 = "Mean net benefit (10-40%)"
)

o3_thresholds <- round(seq(0.10, 0.50, by = 0.05), 2)

o3_alpha <- 0.05


# ------------------------------------------------------------
# 5. Validate clinical utility datasets
# ------------------------------------------------------------

o3_validation <- o3_clinical %>%
  group_by(Scenario) %>%
  summarise(Observations = n(), Replications = n_distinct(Rep),
            Methods = n_distinct(Method), Missingness_Levels = n_distinct(MissingLabel),
            Contamination_Levels = n_distinct(Contamination),
            Missing_NB20 = sum(!is.finite(NB_20)),
            Missing_NB30 = sum(!is.finite(NB_30)),
            Missing_MeanNB = sum(!is.finite(MeanNB_10_40)),
            .groups = "drop")

o3_curve_validation <- o3_curves %>%
  group_by(Scenario) %>%
  summarise(Observations = n(), Thresholds = n_distinct(Threshold),
            Minimum_Threshold = min(Threshold), Maximum_Threshold = max(Threshold),
            Missing_NetBenefit = sum(!is.finite(NetBenefit)),
            .groups = "drop")

cat("\n===== CLINICAL UTILITY VALIDATION =====\n")

o3_validation |> data.frame()

cat("\n===== DECISION CURVE VALIDATION =====\n")

o3_curve_validation |> data.frame()

stopifnot(
  nrow(o3_clinical) == total_conditions * 3,
  nrow(o3_curves) == total_conditions * 3 * length(o3_thresholds),
  nrow(o3_auc) == total_conditions * 3,
  setequal(unique(o3_curves$Threshold), o3_thresholds),
  !anyDuplicated(o3_clinical[c("Rep", "ConditionKey", "Scenario")]),
  !anyDuplicated(o3_auc[c("Rep", "ConditionKey", "Scenario")]),
  !anyDuplicated(o3_curves[c("Rep", "ConditionKey", "Scenario", "Threshold")]),
  all(is.finite(as.matrix(o3_clinical[o3_metrics]))),
  all(is.finite(o3_curves$NetBenefit)),
  all(is.finite(o3_curves$TreatAll)),
  all(o3_curves$TreatNone == 0),
  all(is.finite(o3_auc$AUC))
)






# ============================================================
# SECTION 4.6.1: CLINICAL UTILITY BY IMPUTATION METHOD
# ============================================================


# ------------------------------------------------------------
# 6. Convert clinical performance measures to long format
# ------------------------------------------------------------

o3_clinical_long <- o3_clinical %>%
  dplyr::select(Rep, ConditionKey, Method, MissingLabel, MissingPct,
                Contamination, Scenario, all_of(o3_metrics)) %>%
  pivot_longer(cols = all_of(o3_metrics), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = o3_metrics)) %>%
  arrange(Metric, Method, Scenario, Rep)


# ------------------------------------------------------------
# 7. Replication-level clinical utility
# ------------------------------------------------------------

o3_rep_means <- o3_clinical_long %>%
  group_by(Rep, Method, Scenario, Metric) %>%
  summarise(Rep_Mean = mean(Value), N_Conditions = n(), .groups = "drop") %>%
  arrange(Metric, Method, Scenario, Rep)

stopifnot(all(o3_rep_means$N_Conditions == 24))


# ------------------------------------------------------------
# 8. Monte Carlo summary of clinical utility
# ------------------------------------------------------------

o3_clinical_summary <- o3_rep_means %>%
  group_by(Method, Scenario, Metric) %>%
  summarise(N = n(), Mean = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Metric, Method, Scenario)

stopifnot(all(o3_clinical_summary$N == n_replications))

cat("\n===== MONTE CARLO SUMMARY OF CLINICAL UTILITY =====\n")

o3_clinical_summary |> data.frame()


# ------------------------------------------------------------
# TABLE 4.6
# Mean net benefit across thresholds from 10% to 40%
# ------------------------------------------------------------

table_46 <- o3_clinical_summary %>%
  filter(Metric == "MeanNB_10_40") %>%
  mutate(Estimate = sprintf("%.4f (%.4f, %.4f)", Mean, CI_Lower, CI_Upper)) %>%
  dplyr::select(Method, Scenario, Estimate) %>%
  pivot_wider(names_from = Scenario, values_from = Estimate) %>%
  dplyr::select(Method, D0, D1, D2) %>%
  arrange(Method)

cat("\n===== TABLE 4.6: MEAN NET BENEFIT AND 95% CI =====\n")

table_46 |> data.frame()


# ------------------------------------------------------------
# 9. Numeric version of Table 4.6
# ------------------------------------------------------------

table_46_numeric <- o3_clinical_summary %>%
  filter(Metric == "MeanNB_10_40") %>%
  dplyr::select(Method, Scenario, Mean) %>%
  pivot_wider(names_from = Scenario, values_from = Mean) %>%
  dplyr::select(Method, D0, D1, D2) %>%
  mutate(across(c(D0, D1, D2), ~ round(.x, 5))) %>%
  arrange(Method)

cat("\n===== NUMERIC MEAN NET BENEFIT =====\n")

table_46_numeric |> data.frame()


# ------------------------------------------------------------
# 10. Supplementary threshold-specific clinical utility
# ------------------------------------------------------------

o3_threshold_table <- o3_clinical_summary %>%
  dplyr::select(Method, Scenario, Metric, Mean) %>%
  pivot_wider(names_from = Metric, values_from = Mean) %>%
  mutate(across(all_of(o3_metrics), ~ round(.x, 5))) %>%
  arrange(Method, Scenario)

cat("\n===== NET BENEFIT AT SPECIFIC RISK THRESHOLDS =====\n")

o3_threshold_table |> data.frame()






# ============================================================
# CLINICAL UTILITY ACROSS MISSINGNESS PROPORTIONS
# ============================================================


# ------------------------------------------------------------
# 11. Replication-level net benefit by missingness
# ------------------------------------------------------------

o3_rep_missingness <- o3_clinical_long %>%
  group_by(Rep, Method, Scenario, MissingLabel, MissingPct, Metric) %>%
  summarise(Rep_Mean = mean(Value), N_Conditions = n(), .groups = "drop")

stopifnot(all(o3_rep_missingness$N_Conditions == 4))


# ------------------------------------------------------------
# 12. Monte Carlo summaries by missingness
# ------------------------------------------------------------

o3_missingness_summary <- o3_rep_missingness %>%
  group_by(Method, Scenario, MissingLabel, MissingPct, Metric) %>%
  summarise(N = n(), Mean = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Metric, Scenario, Method, MissingPct)


# ------------------------------------------------------------
# 13. Supporting table by missingness proportion
# ------------------------------------------------------------

o3_missingness_table <- o3_missingness_summary %>%
  filter(Metric == "MeanNB_10_40") %>%
  dplyr::select(Method, Scenario, MissingLabel, Mean) %>%
  pivot_wider(names_from = MissingLabel, values_from = Mean) %>%
  dplyr::select(Method, Scenario, all_of(missing_levels)) %>%
  mutate(across(all_of(missing_levels), ~ round(.x, 5))) %>%
  arrange(Scenario, Method)

cat("\n===== NET BENEFIT ACROSS MISSINGNESS PROPORTIONS =====\n")

o3_missingness_table |> data.frame()


# ------------------------------------------------------------
# 14. Overall clinical utility across missingness proportions
# ------------------------------------------------------------

o3_missingness_overall <- o3_rep_missingness %>%
  filter(Metric == "MeanNB_10_40") %>%
  group_by(Rep, Scenario, MissingLabel, MissingPct) %>%
  summarise(Rep_NB = mean(Rep_Mean), .groups = "drop") %>%
  group_by(Scenario, MissingLabel, MissingPct) %>%
  summarise(N = n(), Mean_NB = mean(Rep_NB), SD = sd(Rep_NB),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean_NB - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_NB + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Scenario, MissingPct)

cat("\n===== OVERALL NET BENEFIT BY MISSINGNESS =====\n")

o3_missingness_overall |> data.frame()






# ============================================================
# CLINICAL UTILITY UNDER OUTLIER CONTAMINATION
# ============================================================


# ------------------------------------------------------------
# 15. Replication-level clinical utility by contamination
# ------------------------------------------------------------

o3_rep_contamination <- o3_clinical_long %>%
  group_by(Rep, Method, Scenario, Contamination, Metric) %>%
  summarise(Rep_Mean = mean(Value), N_Conditions = n(), .groups = "drop")

stopifnot(all(o3_rep_contamination$N_Conditions == 6))


# ------------------------------------------------------------
# 16. Monte Carlo summary by contamination
# ------------------------------------------------------------

o3_contamination_summary <- o3_rep_contamination %>%
  group_by(Method, Scenario, Contamination, Metric) %>%
  summarise(N = n(), Mean = mean(Rep_Mean), SD = sd(Rep_Mean),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Metric, Scenario, Method, Contamination)


# ------------------------------------------------------------
# 17. Supporting clinical utility table by contamination
# ------------------------------------------------------------

o3_contamination_table <- o3_contamination_summary %>%
  filter(Metric == "MeanNB_10_40") %>%
  dplyr::select(Method, Scenario, Contamination, Mean) %>%
  pivot_wider(names_from = Contamination, values_from = Mean) %>%
  dplyr::select(Method, Scenario, all_of(contamination_levels)) %>%
  mutate(across(all_of(contamination_levels), ~ round(.x, 5))) %>%
  arrange(Scenario, Method)

cat("\n===== NET BENEFIT ACROSS CONTAMINATION CONDITIONS =====\n")

o3_contamination_table |> data.frame()


# ------------------------------------------------------------
# 18. Calculate net benefit loss relative to O0
# ------------------------------------------------------------

o3_nb_reference <- o3_rep_contamination %>%
  filter(Contamination == "O0") %>%
  dplyr::select(Rep, Method, Scenario, Metric, NB_O0 = Rep_Mean)

o3_nb_loss <- o3_rep_contamination %>%
  filter(Contamination != "O0") %>%
  left_join(o3_nb_reference, by = c("Rep", "Method", "Scenario", "Metric")) %>%
  mutate(NB_Loss = NB_O0 - Rep_Mean)

stopifnot(all(is.finite(o3_nb_loss$NB_Loss)))


# ------------------------------------------------------------
# 19. Net benefit loss by contamination condition
# ------------------------------------------------------------

o3_nb_loss_summary <- o3_nb_loss %>%
  group_by(Method, Scenario, Contamination, Metric) %>%
  summarise(N = n(), Mean_Loss = mean(NB_Loss), SD = sd(NB_Loss),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean_Loss - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_Loss + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Metric, Scenario, Method, Contamination)


# ------------------------------------------------------------
# 20. Overall net benefit loss relative to O0
# ------------------------------------------------------------

o3_nb_loss_overall <- o3_nb_loss %>%
  group_by(Rep, Method, Scenario, Metric) %>%
  summarise(Rep_Loss = mean(NB_Loss), .groups = "drop") %>%
  group_by(Method, Scenario, Metric) %>%
  summarise(N = n(), Mean_Loss = mean(Rep_Loss), SD = sd(Rep_Loss),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean_Loss - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_Loss + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop")

o3_nb_loss_table <- o3_nb_loss_overall %>%
  filter(Metric == "MeanNB_10_40") %>%
  dplyr::select(Method, Scenario, Mean_Loss) %>%
  pivot_wider(names_from = Scenario, values_from = Mean_Loss) %>%
  mutate(across(c(D0, D1, D2), ~ round(.x, 5))) %>%
  arrange(Method)

cat("\n===== MEAN NET BENEFIT LOSS RELATIVE TO O0 =====\n")

o3_nb_loss_table |> data.frame()




# ============================================================
# SECTION 4.6.2: DECISION CURVE ANALYSIS
# ============================================================


# ------------------------------------------------------------
# 21. Replication-level decision curves
# ------------------------------------------------------------

o3_curve_rep <- o3_curves %>%
  group_by(Rep, Method, Scenario, Threshold) %>%
  summarise(Rep_NB = mean(NetBenefit), Rep_TreatAll = mean(TreatAll),
            Rep_TreatNone = mean(TreatNone), N_Conditions = n(),
            .groups = "drop")

stopifnot(all(o3_curve_rep$N_Conditions == 24))


# ------------------------------------------------------------
# 22. Monte Carlo decision curve summary
# ------------------------------------------------------------

o3_curve_summary <- o3_curve_rep %>%
  group_by(Method, Scenario, Threshold) %>%
  summarise(N = n(), Mean_NB = mean(Rep_NB), SD = sd(Rep_NB),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean_NB - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_NB + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Scenario, Method, Threshold)


# ------------------------------------------------------------
# 23. Construct treat-all and treat-none reference curves
# ------------------------------------------------------------

o3_reference_curves <- o3_curve_rep %>%
  group_by(Rep, Scenario, Threshold) %>%
  summarise(TreatAll = mean(Rep_TreatAll),
            TreatNone = mean(Rep_TreatNone), .groups = "drop") %>%
  group_by(Scenario, Threshold) %>%
  summarise(TreatAll = mean(TreatAll), TreatNone = mean(TreatNone),
            .groups = "drop") %>%
  pivot_longer(cols = c(TreatAll, TreatNone),
               names_to = "Strategy", values_to = "Mean_NB") %>%
  mutate(Strategy = recode(Strategy, TreatAll = "Treat all", TreatNone = "Treat none"))


# ------------------------------------------------------------
# 24. Combine Super Learner and reference decision curves
# ------------------------------------------------------------

o3_figure_data <- bind_rows(
  
  o3_curve_summary %>%
    transmute(Scenario, Threshold, Strategy = as.character(Method), Mean_NB),
  
  o3_reference_curves
  
) %>%
  mutate(Strategy = factor(Strategy, levels = c(method_levels, "Treat all", "Treat none")),
         Scenario = factor(Scenario, levels = c("D0", "D1", "D2")))


# ------------------------------------------------------------
# 25. Decision curve plotting specifications
# ------------------------------------------------------------

o3_colours <- c(method_colours, "Treat all" = "#666666", "Treat none" = "#333333")

o3_lines <- c(method_lines, "Treat all" = "longdash", "Treat none" = "dotted")

o3_labels <- c(method_labels, "Treat all" = "Treat all", "Treat none" = "Treat none")

o3_scenario_labels <- c(
  D0 = "A. D0: Complete deployment",
  D1 = "B. D1: Matched missingness",
  D2 = "C. D2: Fixed 50% missingness"
)





# ============================================================
# FIGURE 4.4
# Decision curves of Super Learner by imputation method
# ============================================================

figure_44 <- ggplot(o3_figure_data,
                    aes(x = Threshold, y = Mean_NB, colour = Strategy,
                        linetype = Strategy, group = Strategy)) +
  
  geom_line(linewidth = 0.85) +
  
  geom_point(data = o3_figure_data %>% filter(Strategy %in% method_levels),
             aes(shape = Strategy), size = 2, stroke = 0.8,
             show.legend = FALSE) +
  
  facet_wrap(~ Scenario, nrow = 1,
             labeller = as_labeller(o3_scenario_labels)) +
  
  scale_colour_manual(values = o3_colours, labels = o3_labels) +
  
  scale_linetype_manual(values = o3_lines, labels = o3_labels) +
  
  scale_shape_manual(values = method_shapes, guide = "none") +
  
  scale_x_continuous(breaks = seq(0.10, 0.50, by = 0.10),
                     labels = scales::label_percent(accuracy = 1),
                     expand = expansion(mult = c(0.03, 0.03))) +
  
  scale_y_continuous(labels = scales::label_number(accuracy = 0.01),
                     expand = expansion(mult = c(0.05, 0.08))) +
  
  labs(x = "Risk threshold probability", y = "Mean net benefit",
       colour = "Strategy", linetype = "Strategy") +
  
  guides(colour = guide_legend(nrow = 2, byrow = TRUE),
         linetype = guide_legend(nrow = 2, byrow = TRUE)) +
  
  theme_bw(base_size = 12) +
  
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9.5),
    legend.key.width = grid::unit(1.3, "cm"),
    strip.background = element_rect(fill = "grey95", colour = "black"),
    strip.text = element_text(face = "bold", size = 10),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
    panel.spacing = grid::unit(0.8, "lines"),
    plot.margin = margin(10, 12, 10, 10)
  )

print(figure_44)




# ============================================================
# INFERENTIAL ANALYSIS OF CLINICAL UTILITY
# ============================================================


# ------------------------------------------------------------
# 26. Prepare repeated-measures data
# ------------------------------------------------------------

o3_model_data <- o3_rep_means %>%
  mutate(Rep = factor(Rep), Method = factor(Method, levels = method_levels),
         Scenario = factor(Scenario, levels = c("D0", "D1", "D2")))

stopifnot(
  nrow(o3_model_data) == n_replications * 7 * 3 * 3,
  !anyDuplicated(o3_model_data[c("Rep", "Method", "Scenario", "Metric")])
)


# ------------------------------------------------------------
# 27. Fit repeated-measures models
# ------------------------------------------------------------

o3_models <- setNames(vector("list", length(o3_metrics)), o3_metrics)

for (metric in o3_metrics) {
  
  cat("\nFitting clinical utility model for:", metric, "\n")
  
  current_data <- o3_model_data %>% filter(Metric == metric)
  
  o3_models[[metric]] <- afex::aov_ez(
    id = "Rep", dv = "Rep_Mean", data = as.data.frame(current_data),
    within = c("Method", "Scenario"), type = 3,
    anova_table = list(correction = "GG", es = "pes")
  )
}


# ------------------------------------------------------------
# 28. Extract omnibus statistical tests
# ------------------------------------------------------------

o3_omnibus_results <- purrr::imap_dfr(o3_models, function(model, metric) {
  
  result <- as.data.frame(model$anova_table) %>%
    tibble::rownames_to_column("Effect")
  
  result %>%
    transmute(Metric = metric, Effect, NumDF = `num Df`, DenDF = `den Df`,
              F_Value = F, Partial_Eta_Squared = pes, P_Value = `Pr(>F)`)
}) %>%
  group_by(Effect) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm")) %>%
  ungroup() %>%
  arrange(Effect, Metric)

cat("\n===== CLINICAL UTILITY OMNIBUS TESTS =====\n")

o3_omnibus_results |> data.frame()






# ============================================================
# EFFECTS OF MISSINGNESS AND CONTAMINATION ON NET BENEFIT
# ============================================================


# ------------------------------------------------------------
# 29. Prepare factorial clinical utility data
# ------------------------------------------------------------

o3_factorial_data <- o3_clinical %>%
  dplyr::select(Rep, Method, Scenario, MissingLabel,
                Contamination, MeanNB_10_40)

o3_scenarios <- c("D0", "D1", "D2")

o3_factorial_models <- setNames(vector("list", length(o3_scenarios)), o3_scenarios)


# ------------------------------------------------------------
# 30. Fit factorial repeated-measures models
# ------------------------------------------------------------

for (scenario in o3_scenarios) {
  
  cat("\nFitting factorial clinical model for:", scenario, "\n")
  
  current_data <- o3_factorial_data %>% filter(Scenario == scenario)
  
  o3_factorial_models[[scenario]] <- afex::aov_ez(
    id = "Rep", dv = "MeanNB_10_40", data = as.data.frame(current_data),
    within = c("Method", "MissingLabel", "Contamination"),
    type = 3, anova_table = list(correction = "GG", es = "pes")
  )
}


# ------------------------------------------------------------
# 31. Extract factorial omnibus results
# ------------------------------------------------------------

o3_factorial_tests <- purrr::imap_dfr(o3_factorial_models, function(model, scenario) {
  
  result <- as.data.frame(model$anova_table) %>%
    tibble::rownames_to_column("Effect")
  
  result %>%
    transmute(Scenario = scenario, Effect, NumDF = `num Df`, DenDF = `den Df`,
              F_Value = F, Partial_Eta_Squared = pes, P_Value = `Pr(>F)`)
}) %>%
  group_by(Effect) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm")) %>%
  ungroup() %>%
  arrange(Scenario, Effect)

cat("\n===== EFFECTS OF MISSINGNESS AND CONTAMINATION ON NET BENEFIT =====\n")

o3_factorial_tests |> data.frame()


# ------------------------------------------------------------
# 32. Extract interaction effects involving imputation method
# ------------------------------------------------------------

o3_interaction_tests <- o3_factorial_tests %>%
  filter(grepl("Method", Effect) & grepl(":", Effect)) %>%
  arrange(Effect, Scenario)

cat("\n===== CLINICAL UTILITY INTERACTION TESTS =====\n")

o3_interaction_tests |> data.frame()






# ============================================================
# SECTION 4.6.3: SIMILAR AUC AND DIFFERENT NET BENEFIT
# ============================================================


# ------------------------------------------------------------
# 33. Define exploratory AUC similarity margins
# ------------------------------------------------------------

auc_margin <- 0.010

auc_margin_strict <- 0.005


# ------------------------------------------------------------
# 34. Merge corresponding AUC and clinical utility results
# ------------------------------------------------------------

o3_join_keys <- c("Rep", "ConditionKey", "Method", "MissingLabel",
                  "MissingPct", "Contamination", "Scenario")

o3_auc_clinical <- o3_auc %>%
  left_join(o3_clinical %>%
              dplyr::select(all_of(o3_join_keys), NB_20, NB_30, MeanNB_10_40),
            by = o3_join_keys)

stopifnot(
  nrow(o3_auc_clinical) == nrow(o3_auc),
  all(is.finite(as.matrix(o3_auc_clinical[c("AUC", o3_metrics)])))
)


# ------------------------------------------------------------
# 35. Replication-level AUC and clinical utility
# ------------------------------------------------------------

o3_auc_clinical_rep <- o3_auc_clinical %>%
  group_by(Rep, Method, Scenario) %>%
  summarise(AUC = mean(AUC), NB_20 = mean(NB_20),
            NB_30 = mean(NB_30), MeanNB_10_40 = mean(MeanNB_10_40),
            N_Conditions = n(), .groups = "drop")

stopifnot(all(o3_auc_clinical_rep$N_Conditions == 24))


# ------------------------------------------------------------
# 36. Restructure method-specific results
# ------------------------------------------------------------

o3_auc_clinical_wide <- o3_auc_clinical_rep %>%
  dplyr::select(-N_Conditions) %>%
  pivot_wider(names_from = Method,
              values_from = c(AUC, NB_20, NB_30, MeanNB_10_40),
              names_glue = "{.value}_{Method}")

stopifnot(!anyNA(o3_auc_clinical_wide))

o3_method_pairs <- combn(method_levels, 2, simplify = FALSE)




# ============================================================
# PAIRED METHOD COMPARISONS
# ============================================================


# ------------------------------------------------------------
# 37. Calculate paired AUC and net benefit differences
# ------------------------------------------------------------

o3_paired_differences <- purrr::map_dfr(o3_method_pairs, function(pair) {
  
  m1 <- pair[1]
  m2 <- pair[2]
  
  o3_auc_clinical_wide %>%
    transmute(Rep, Scenario, Method_1 = m1, Method_2 = m2,
              Comparison = paste(m1, "vs", m2),
              
              AUC_Difference = .data[[paste0("AUC_", m1)]] -
                .data[[paste0("AUC_", m2)]],
              
              NB_20_Difference = .data[[paste0("NB_20_", m1)]] -
                .data[[paste0("NB_20_", m2)]],
              
              NB_30_Difference = .data[[paste0("NB_30_", m1)]] -
                .data[[paste0("NB_30_", m2)]],
              
              MeanNB_Difference = .data[[paste0("MeanNB_10_40_", m1)]] -
                .data[[paste0("MeanNB_10_40_", m2)]])
})

stopifnot(nrow(o3_paired_differences) == n_replications * 21 * 3)


# ------------------------------------------------------------
# 38. Paired AUC comparisons
# ------------------------------------------------------------

o3_auc_contrasts <- o3_paired_differences %>%
  group_by(Scenario, Method_1, Method_2, Comparison) %>%
  summarise(N = n(), Mean_AUC_Difference = mean(AUC_Difference),
            SD_AUC = sd(AUC_Difference), MCSE_AUC = SD_AUC / sqrt(N),
            AUC_CI90_Lower = Mean_AUC_Difference - qt(0.95, df = N - 1) * MCSE_AUC,
            AUC_CI90_Upper = Mean_AUC_Difference + qt(0.95, df = N - 1) * MCSE_AUC,
            AUC_CI95_Lower = Mean_AUC_Difference - qt(0.975, df = N - 1) * MCSE_AUC,
            AUC_CI95_Upper = Mean_AUC_Difference + qt(0.975, df = N - 1) * MCSE_AUC,
            .groups = "drop") %>%
  mutate(Absolute_AUC_Difference = abs(Mean_AUC_Difference),
         Similar_AUC = Absolute_AUC_Difference <= auc_margin,
         Similar_AUC_Strict = Absolute_AUC_Difference <= auc_margin_strict,
         Equivalent_AUC = AUC_CI90_Lower > -auc_margin &
           AUC_CI90_Upper < auc_margin,
         Equivalent_AUC_Strict = AUC_CI90_Lower > -auc_margin_strict &
           AUC_CI90_Upper < auc_margin_strict)

cat("\n===== PAIRED AUC COMPARISONS =====\n")

o3_auc_contrasts |> data.frame()






# ============================================================
# NET BENEFIT COMPARISONS BETWEEN IMPUTATION METHODS
# ============================================================


# ------------------------------------------------------------
# 39. Convert paired net benefit differences to long format
# ------------------------------------------------------------

o3_nb_pair_long <- o3_paired_differences %>%
  dplyr::select(Rep, Scenario, Method_1, Method_2, Comparison,
                NB_20_Difference, NB_30_Difference, MeanNB_Difference) %>%
  pivot_longer(cols = c(NB_20_Difference, NB_30_Difference, MeanNB_Difference),
               names_to = "Metric", values_to = "NB_Difference") %>%
  mutate(Metric = recode(Metric, NB_20_Difference = "NB_20",
                         NB_30_Difference = "NB_30",
                         MeanNB_Difference = "MeanNB_10_40"))


# ------------------------------------------------------------
# 40. Paired statistical tests for net benefit differences
# ------------------------------------------------------------

o3_nb_contrasts <- o3_nb_pair_long %>%
  group_by(Scenario, Method_1, Method_2, Comparison, Metric) %>%
  summarise(N = n(), Mean_NB_Difference = mean(NB_Difference),
            SD_NB = sd(NB_Difference), MCSE_NB = SD_NB / sqrt(N),
            NB_CI_Lower = Mean_NB_Difference - qt(0.975, df = N - 1) * MCSE_NB,
            NB_CI_Upper = Mean_NB_Difference + qt(0.975, df = N - 1) * MCSE_NB,
            T_Value = if_else(MCSE_NB > 0, Mean_NB_Difference / MCSE_NB, NA_real_),
            DF = N - 1,
            P_Value = 2 * pt(-abs(T_Value), df = DF),
            .groups = "drop") %>%
  mutate(Test_Family = if_else(Metric %in% c("NB_20", "NB_30"),
                               "Threshold-specific", "Mean net benefit")) %>%
  group_by(Test_Family) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm")) %>%
  ungroup() %>%
  mutate(Significant_NB = Adjusted_P < o3_alpha,
         Absolute_NB_Difference = abs(Mean_NB_Difference),
         NB_Per_1000 = 1000 * Mean_NB_Difference,
         NB_Per_1000_Lower = 1000 * NB_CI_Lower,
         NB_Per_1000_Upper = 1000 * NB_CI_Upper,
         Favoured_Method = case_when(
           Mean_NB_Difference > 0 ~ Method_1,
           Mean_NB_Difference < 0 ~ Method_2,
           TRUE ~ "Equal"
         )) %>%
  arrange(Scenario, Metric, Adjusted_P)


# ------------------------------------------------------------
# 41. Summary of clinical utility comparisons
# ------------------------------------------------------------

o3_nb_pairwise_summary <- o3_nb_contrasts %>%
  group_by(Scenario, Metric) %>%
  summarise(Total_Comparisons = n(),
            Significant_Comparisons = sum(Significant_NB, na.rm = TRUE),
            Nonestimable_Comparisons = sum(is.na(Adjusted_P)),
            Maximum_Absolute_Difference = max(Absolute_NB_Difference),
            Maximum_Per_1000 = 1000 * max(Absolute_NB_Difference),
            .groups = "drop")

cat("\n===== NET BENEFIT PAIRWISE COMPARISON SUMMARY =====\n")

o3_nb_pairwise_summary |> data.frame()




# ============================================================
# RESEARCH QUESTION FOUR
# SIMILAR DISCRIMINATION AND DIFFERENT CLINICAL UTILITY
# ============================================================


# ------------------------------------------------------------
# 42. Combine AUC and net benefit contrasts
# ------------------------------------------------------------

o3_auc_vs_clinical <- o3_nb_contrasts %>%
  left_join(o3_auc_contrasts %>% dplyr::select(-N),
            by = c("Scenario", "Method_1", "Method_2", "Comparison")) %>%
  mutate(Threshold = case_when(
    Metric == "NB_20" ~ "20%",
    Metric == "NB_30" ~ "30%",
    Metric == "MeanNB_10_40" ~ "Mean 10-40%"
  )) %>%
  arrange(Scenario, Metric, desc(Absolute_NB_Difference))

stopifnot(
  nrow(o3_auc_vs_clinical) == 21 * 3 * 3,
  !anyNA(o3_auc_vs_clinical$Mean_AUC_Difference)
)


# ------------------------------------------------------------
# 43. Similar AUC using the 0.010 margin
# ------------------------------------------------------------

o3_similar_auc <- o3_auc_vs_clinical %>%
  filter(Similar_AUC, Metric %in% c("NB_20", "NB_30")) %>%
  arrange(Scenario, desc(Absolute_NB_Difference))


# ------------------------------------------------------------
# 44. Similar AUC using the stricter 0.005 margin
# ------------------------------------------------------------

o3_similar_auc_strict <- o3_auc_vs_clinical %>%
  filter(Similar_AUC_Strict, Metric %in% c("NB_20", "NB_30")) %>%
  arrange(Scenario, desc(Absolute_NB_Difference))


# ------------------------------------------------------------
# 45. Similar AUC with statistically significant NB differences
# ------------------------------------------------------------

o3_similar_auc_significant <- o3_similar_auc %>%
  filter(Significant_NB) %>%
  arrange(Scenario, desc(Absolute_NB_Difference))


# ------------------------------------------------------------
# 46. AUC equivalence criterion and significant NB differences
# ------------------------------------------------------------

o3_equivalent_auc_significant <- o3_auc_vs_clinical %>%
  filter(Equivalent_AUC, Significant_NB, Metric %in% c("NB_20", "NB_30")) %>%
  arrange(Scenario, desc(Absolute_NB_Difference))


# ------------------------------------------------------------
# 47. Summary of similar AUC and clinical utility comparisons
# ------------------------------------------------------------

o3_similarity_summary <- o3_auc_vs_clinical %>%
  filter(Metric %in% c("NB_20", "NB_30")) %>%
  group_by(Scenario, Threshold) %>%
  summarise(Total_Pairs = n(),
            Similar_AUC_Pairs = sum(Similar_AUC),
            Strict_Similar_AUC_Pairs = sum(Similar_AUC_Strict),
            Equivalent_AUC_Pairs = sum(Equivalent_AUC),
            Strict_Equivalent_AUC_Pairs = sum(Equivalent_AUC_Strict),
            Similar_AUC_Different_NB = sum(Similar_AUC & Significant_NB, na.rm = TRUE),
            Strict_Similar_AUC_Different_NB =
              sum(Similar_AUC_Strict & Significant_NB, na.rm = TRUE),
            Equivalent_AUC_Different_NB =
              sum(Equivalent_AUC & Significant_NB, na.rm = TRUE),
            .groups = "drop")

cat("\n===== SIMILAR AUC AND DIFFERENT NET BENEFIT =====\n")

o3_similarity_summary |> data.frame()


# ------------------------------------------------------------
# 48. Maximum observed NB differences among similar AUC pairs
# ------------------------------------------------------------

o3_maximum_nb_difference <- o3_similar_auc %>%
  group_by(Scenario, Threshold) %>%
  slice_max(Absolute_NB_Difference, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(Scenario, Threshold, Comparison, Mean_AUC_Difference,
                Mean_NB_Difference, NB_CI_Lower, NB_CI_Upper,
                NB_Per_1000, Adjusted_P, Favoured_Method)

cat("\n===== LARGEST NB DIFFERENCES AMONG SIMILAR AUC PAIRS =====\n")

o3_maximum_nb_difference |> data.frame()



# ============================================================
# TABLE 4.7
# NET BENEFIT DIFFERENCES BETWEEN METHODS WITH SIMILAR AUC
# ============================================================


# ------------------------------------------------------------
# 49. Complete table of eligible comparisons
# ------------------------------------------------------------

table_47_full <- o3_similar_auc %>%
  transmute(Scenario, Comparison, Threshold,
            AUC_Difference = round(Mean_AUC_Difference, 5),
            NB_Difference = round(Mean_NB_Difference, 5),
            CI_Lower = round(NB_CI_Lower, 5),
            CI_Upper = round(NB_CI_Upper, 5),
            Net_Benefit_Per_1000 = round(NB_Per_1000, 2),
            Adjusted_P, Favoured_Method,
            Equivalent_AUC, Significant_NB)

cat("\n===== ALL SIMILAR AUC COMPARISONS =====\n")

table_47_full |> data.frame()


# ------------------------------------------------------------
# 50. Table 4.7: Largest NB differences by scenario and threshold
# ------------------------------------------------------------

table_47 <- o3_similar_auc %>%
  group_by(Scenario, Threshold) %>%
  slice_max(Absolute_NB_Difference, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(Scenario, Comparison, Threshold,
            AUC_Difference = round(Mean_AUC_Difference, 5),
            NB_Difference = round(Mean_NB_Difference, 5),
            CI_95 = sprintf("(%.5f, %.5f)", NB_CI_Lower, NB_CI_Upper),
            NB_Per_1000 = round(NB_Per_1000, 2),
            Adjusted_P = if_else(Adjusted_P < 0.001, "<0.001",
                                 sprintf("%.3f", Adjusted_P))) %>%
  arrange(Scenario, Threshold)

cat("\n===== TABLE 4.7: SIMILAR AUC AND NET BENEFIT DIFFERENCES =====\n")

table_47 |> data.frame()


# ------------------------------------------------------------
# 51. Sensitivity analysis using stricter AUC similarity margin
# ------------------------------------------------------------

table_47_strict <- o3_similar_auc_strict %>%
  group_by(Scenario, Threshold) %>%
  slice_max(Absolute_NB_Difference, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(Scenario, Comparison, Threshold,
            AUC_Difference = round(Mean_AUC_Difference, 5),
            NB_Difference = round(Mean_NB_Difference, 5),
            CI_95 = sprintf("(%.5f, %.5f)", NB_CI_Lower, NB_CI_Upper),
            NB_Per_1000 = round(NB_Per_1000, 2),
            Adjusted_P = if_else(Adjusted_P < 0.001, "<0.001",
                                 sprintf("%.3f", Adjusted_P))) %>%
  arrange(Scenario, Threshold)

cat("\n===== STRICT AUC SIMILARITY SENSITIVITY ANALYSIS =====\n")

table_47_strict |> data.frame()




# ============================================================
# OBJECTIVE THREE: CONSOLIDATED RESULTS
# ============================================================

objective3_results <- list(
  
  Clinical_Validation = o3_validation,
  Curve_Validation = o3_curve_validation,
  
  Clinical_Summary = o3_clinical_summary,
  Threshold_Summary = o3_threshold_table,
  
  Missingness_Summary = o3_missingness_summary,
  Missingness_Overall = o3_missingness_overall,
  Missingness_Table = o3_missingness_table,
  
  Contamination_Summary = o3_contamination_summary,
  Contamination_Table = o3_contamination_table,
  
  Clinical_NB_Loss = o3_nb_loss,
  Clinical_NB_Loss_Summary = o3_nb_loss_summary,
  Clinical_NB_Loss_Overall = o3_nb_loss_overall,
  Clinical_NB_Loss_Table = o3_nb_loss_table,
  
  Decision_Curve_Summary = o3_curve_summary,
  Reference_Curves = o3_reference_curves,
  
  Clinical_Models = o3_models,
  Clinical_Omnibus = o3_omnibus_results,
  
  Factorial_Models = o3_factorial_models,
  Factorial_Tests = o3_factorial_tests,
  Interaction_Tests = o3_interaction_tests,
  
  AUC_Method_Contrasts = o3_auc_contrasts,
  Clinical_Method_Contrasts = o3_nb_contrasts,
  Clinical_Pairwise_Summary = o3_nb_pairwise_summary,
  
  AUC_vs_Clinical = o3_auc_vs_clinical,
  Similar_AUC_Clinical = o3_similar_auc,
  Similar_AUC_Clinical_Strict = o3_similar_auc_strict,
  Similar_AUC_Significant = o3_similar_auc_significant,
  Equivalent_AUC_Significant = o3_equivalent_auc_significant,
  Similar_AUC_Summary = o3_similarity_summary,
  Maximum_NB_Difference = o3_maximum_nb_difference,
  
  Table_4_6 = table_46,
  Table_4_6_Numeric = table_46_numeric,
  Table_4_7 = table_47,
  Table_4_7_Full = table_47_full,
  Table_4_7_Strict = table_47_strict,
  
  Figure_4_4 = figure_44
)

cat("\n===== OBJECTIVE THREE ANALYSIS COMPLETE =====\n")

names(objective3_results)




# OUTPUT

o3_validation |> data.frame()

o3_curve_validation |> data.frame()

table_46 |> data.frame()

o3_missingness_table |> data.frame()

o3_contamination_table |> data.frame()

o3_nb_loss_table |> data.frame()

o3_omnibus_results |> data.frame()

o3_interaction_tests |> data.frame()

o3_similarity_summary |> data.frame()

table_47 |> data.frame()

table_47_strict |> data.frame()

print(figure_44)










################################################################################



















################################################################################


# ============================================================
# SECTION 4.7: OBJECTIVE FOUR
# ENSEMBLE WEIGHT STABILITY AND EMPIRICAL ORACLE BEHAVIOUR
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(emmeans)
library(scales)
library(purrr)


# ------------------------------------------------------------
# 1. Extract candidate learner weights
# ------------------------------------------------------------

o4_weights <- analysis_ready_data_V2$Objective4_Weights %>%
  mutate(Rep = factor(Rep),
         Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         MissingPct = round(MissingRate * 100),
         LearnerShort = as.character(LearnerShort))


# ------------------------------------------------------------
# 2. Extract weight stability results
# ------------------------------------------------------------

o4_stability <- analysis_ready_data_V2$Objective4_WeightStability %>%
  mutate(Rep = factor(Rep),
         Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         MissingPct = round(MissingRate * 100),
         DominantLearnerShort = as.character(DominantLearnerShort))


# ------------------------------------------------------------
# 3. Extract empirical oracle results
# ------------------------------------------------------------

o4_oracle <- analysis_ready_data_V2$Objective4_Oracle %>%
  mutate(Rep = factor(Rep),
         Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         Scenario = factor(Scenario, levels = c("Development", "D0", "D1", "D2")),
         MissingPct = round(MissingRate * 100),
         Abs_Oracle_Gap = abs(Oracle_Gap),
         Negative_Gap = as.integer(Oracle_Gap < 0))


# ------------------------------------------------------------
# 4. Extract clean-data benchmark results
# ------------------------------------------------------------

o4_b1_weights <- analysis_ready_data_V2$B1_Weights %>%
  mutate(Rep = factor(Rep), LearnerShort = as.character(LearnerShort))

o4_b1_oracle <- analysis_ready_data_V2$B1_Oracle %>%
  mutate(Rep = factor(Rep))

o4_alpha <- 0.05


# ------------------------------------------------------------
# 5. Validate Objective Four datasets
# ------------------------------------------------------------

o4_validation <- tibble(
  Dataset = c("Learner weights", "Weight stability", "Oracle results",
              "B1 learner weights", "B1 oracle results"),
  Expected = c(total_conditions * 7, total_conditions, total_conditions * 4,
               n_replications * 7, n_replications * 2),
  Observed = c(nrow(o4_weights), nrow(o4_stability), nrow(o4_oracle),
               nrow(o4_b1_weights), nrow(o4_b1_oracle))
) %>%
  mutate(Status = if_else(Expected == Observed, "PASS", "FAIL"))

cat("\n===== OBJECTIVE FOUR VALIDATION =====\n")

o4_validation |> data.frame()

stopifnot(
  all(o4_validation$Status == "PASS"),
  all(is.finite(o4_weights$Weight)),
  all(is.finite(o4_stability$Weight_TV)),
  all(is.finite(o4_oracle$Oracle_Gap)),
  all(o4_stability$Weight_TV >= -1e-8),
  all(o4_stability$Weight_TV <= 1 + 1e-8),
  !anyDuplicated(o4_weights[c("Rep", "ConditionKey", "LearnerShort")]),
  !anyDuplicated(o4_stability[c("Rep", "ConditionKey")]),
  !anyDuplicated(o4_oracle[c("Rep", "ConditionKey", "Scenario")])
)



# ============================================================
# SECTION 4.7.1: DISTRIBUTION OF SUPER LEARNER WEIGHTS
# ============================================================


# ------------------------------------------------------------
# 6. Overall distribution of candidate learner weights
# ------------------------------------------------------------

o4_weight_distribution <- o4_weights %>%
  group_by(LearnerShort) %>%
  summarise(N = n(), Mean_Weight = mean(Weight), SD_Weight = sd(Weight),
            Median_Weight = median(Weight),
            Q1 = quantile(Weight, 0.25), Q3 = quantile(Weight, 0.75),
            Minimum = min(Weight), Maximum = max(Weight),
            Active_Frequency = sum(Weight > 1e-8),
            Active_Percentage = 100 * mean(Weight > 1e-8),
            .groups = "drop") %>%
  arrange(desc(Mean_Weight))


# ------------------------------------------------------------
# 7. Monte Carlo uncertainty of mean learner weights
# ------------------------------------------------------------

o4_weight_rep <- o4_weights %>%
  group_by(Rep, LearnerShort) %>%
  summarise(Rep_Weight = mean(Weight), .groups = "drop")

o4_weight_mc <- o4_weight_rep %>%
  group_by(LearnerShort) %>%
  summarise(Replications = n(), Mean = mean(Rep_Weight),
            Rep_SD = sd(Rep_Weight), MCSE = Rep_SD / sqrt(Replications),
            CI_Lower = Mean - qt(0.975, df = Replications - 1) * MCSE,
            CI_Upper = Mean + qt(0.975, df = Replications - 1) * MCSE,
            .groups = "drop")


# ------------------------------------------------------------
# 8. Dominance frequency of candidate learners
# ------------------------------------------------------------

o4_dominance <- o4_stability %>%
  dplyr::count(DominantLearnerShort, name = "Dominance_Frequency") %>%
  rename(LearnerShort = DominantLearnerShort) %>%
  mutate(Dominance_Percentage = 100 * Dominance_Frequency / nrow(o4_stability))


# ------------------------------------------------------------
# 9. Combine weight distribution and dominance
# ------------------------------------------------------------

o4_weight_summary <- o4_weight_distribution %>%
  left_join(o4_dominance, by = "LearnerShort") %>%
  left_join(o4_weight_mc %>%
              dplyr::select(LearnerShort, MCSE, CI_Lower, CI_Upper),
            by = "LearnerShort") %>%
  mutate(Dominance_Frequency = replace_na(Dominance_Frequency, 0L),
         Dominance_Percentage = replace_na(Dominance_Percentage, 0)) %>%
  arrange(desc(Mean_Weight))

stopifnot(
  abs(sum(o4_weight_summary$Mean_Weight) - 1) < 1e-8,
  sum(o4_weight_summary$Dominance_Frequency) == total_conditions,
  abs(sum(o4_weight_summary$Dominance_Percentage) - 100) < 1e-8
)


# ------------------------------------------------------------
# TABLE 4.8
# Overall distribution and dominance of candidate learners
# ------------------------------------------------------------

table_48 <- o4_weight_summary %>%
  transmute(Learner = LearnerShort,
            Mean_Weight = round(Mean_Weight, 4),
            SD = round(SD_Weight, 4),
            Dominant_Frequency = Dominance_Frequency,
            Dominant_Percentage = round(Dominance_Percentage, 2))

cat("\n===== TABLE 4.8: LEARNER WEIGHTS AND DOMINANCE =====\n")

table_48 |> data.frame()





# ------------------------------------------------------------
# 10. Mean learner weights by imputation method
# ------------------------------------------------------------

o4_weights_by_method <- o4_weights %>%
  group_by(Method, LearnerShort) %>%
  summarise(Mean_Weight = mean(Weight), .groups = "drop") %>%
  pivot_wider(names_from = LearnerShort, values_from = Mean_Weight) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  arrange(Method)

cat("\n===== MEAN LEARNER WEIGHTS BY IMPUTATION METHOD =====\n")

o4_weights_by_method |> data.frame()


# ------------------------------------------------------------
# 11. Mean learner weights by missingness
# ------------------------------------------------------------

o4_weights_by_missingness <- o4_weights %>%
  group_by(MissingLabel, MissingPct, LearnerShort) %>%
  summarise(Mean_Weight = mean(Weight), .groups = "drop") %>%
  pivot_wider(names_from = LearnerShort, values_from = Mean_Weight) %>%
  arrange(MissingPct) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))

cat("\n===== MEAN LEARNER WEIGHTS BY MISSINGNESS =====\n")

o4_weights_by_missingness |> data.frame()


# ------------------------------------------------------------
# 12. Dominant learner frequency by imputation method
# ------------------------------------------------------------

o4_dominance_by_method <- o4_stability %>%
  dplyr::count(Method, DominantLearnerShort, name = "Frequency") %>%
  group_by(Method) %>%
  mutate(Percentage = 100 * Frequency / sum(Frequency)) %>%
  ungroup() %>%
  dplyr::select(Method, DominantLearnerShort, Percentage) %>%
  pivot_wider(names_from = DominantLearnerShort, values_from = Percentage,
              values_fill = 0) %>%
  mutate(across(where(is.numeric), ~ round(.x, 2))) %>%
  arrange(Method)




# ============================================================
# SECTION 4.7.2: STABILITY OF ENSEMBLE WEIGHTS
# ============================================================


# ------------------------------------------------------------
# 13. Replication-level weight stability
# ------------------------------------------------------------

o4_tv_rep <- o4_stability %>%
  group_by(Rep, Method, MissingLabel, MissingPct) %>%
  summarise(Rep_TV = mean(Weight_TV),
            Rep_Dominant_Transfer = mean(Dominant_Transfer),
            Rep_Active_Learners = mean(Active_Learners),
            N_Conditions = n(), .groups = "drop")

stopifnot(all(o4_tv_rep$N_Conditions == 4))


# ------------------------------------------------------------
# 14. Weight stability by method and missingness
# ------------------------------------------------------------

o4_tv_summary <- o4_tv_rep %>%
  group_by(Method, MissingLabel, MissingPct) %>%
  summarise(N = n(), Mean_TV = mean(Rep_TV), SD = sd(Rep_TV),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean_TV - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_TV + qt(0.975, df = N - 1) * MCSE,
            Dominant_Transfer = mean(Rep_Dominant_Transfer),
            Mean_Active_Learners = mean(Rep_Active_Learners),
            .groups = "drop") %>%
  arrange(Method, MissingPct)


# ------------------------------------------------------------
# 15. Overall weight stability by missingness
# ------------------------------------------------------------

o4_tv_overall <- o4_tv_rep %>%
  group_by(Rep, MissingLabel, MissingPct) %>%
  summarise(Rep_TV = mean(Rep_TV),
            Rep_Dominant_Transfer = mean(Rep_Dominant_Transfer),
            Rep_Active_Learners = mean(Rep_Active_Learners),
            .groups = "drop") %>%
  group_by(MissingLabel, MissingPct) %>%
  summarise(N = n(), Mean_TV = mean(Rep_TV), SD = sd(Rep_TV),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean_TV - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_TV + qt(0.975, df = N - 1) * MCSE,
            Dominant_Transfer = mean(Rep_Dominant_Transfer),
            Mean_Active_Learners = mean(Rep_Active_Learners),
            .groups = "drop") %>%
  arrange(MissingPct)

cat("\n===== OVERALL WEIGHT STABILITY BY MISSINGNESS =====\n")

o4_tv_overall |> data.frame()


# ------------------------------------------------------------
# 16. Supporting table of total variation distance
# ------------------------------------------------------------

o4_tv_table <- o4_tv_summary %>%
  dplyr::select(Method, MissingLabel, Mean_TV) %>%
  pivot_wider(names_from = MissingLabel, values_from = Mean_TV) %>%
  dplyr::select(Method, all_of(missing_levels)) %>%
  mutate(across(all_of(missing_levels), ~ round(.x, 4))) %>%
  arrange(Method)

cat("\n===== TOTAL VARIATION DISTANCE BY METHOD =====\n")

o4_tv_table |> data.frame()


# ------------------------------------------------------------
# 17. Weight stability across contamination conditions
# ------------------------------------------------------------

o4_tv_contamination <- o4_stability %>%
  group_by(Rep, Method, Contamination) %>%
  summarise(Rep_TV = mean(Weight_TV), .groups = "drop") %>%
  group_by(Method, Contamination) %>%
  summarise(N = n(), Mean_TV = mean(Rep_TV), SD = sd(Rep_TV),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean_TV - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_TV + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop")

o4_tv_contamination_table <- o4_tv_contamination %>%
  dplyr::select(Method, Contamination, Mean_TV) %>%
  pivot_wider(names_from = Contamination, values_from = Mean_TV) %>%
  mutate(across(all_of(contamination_levels), ~ round(.x, 4))) %>%
  arrange(Method)

cat("\n===== WEIGHT STABILITY BY CONTAMINATION =====\n")

o4_tv_contamination_table |> data.frame()





# ============================================================
# FIGURE 4.5
# Total variation distance across missingness proportions
# ============================================================

figure_45 <- ggplot(o4_tv_summary,
                    aes(x = MissingPct, y = Mean_TV, colour = Method,
                        shape = Method, linetype = Method, group = Method)) +
  
  geom_line(linewidth = 0.9) +
  
  geom_point(size = 3, stroke = 1) +
  
  scale_colour_manual(values = method_colours, labels = method_labels) +
  
  scale_shape_manual(values = method_shapes, labels = method_labels) +
  
  scale_linetype_manual(values = method_lines, labels = method_labels) +
  
  scale_x_continuous(breaks = c(5, 15, 30, 45, 50, 60),
                     labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0.04, 0.04))) +
  
  scale_y_continuous(labels = scales::label_number(accuracy = 0.01),
                     expand = expansion(mult = c(0.06, 0.08))) +
  
  labs(x = "Development missingness proportion",
       y = "Mean total variation distance from B1",
       colour = "Imputation method", shape = "Imputation method",
       linetype = "Imputation method") +
  
  guides(colour = guide_legend(nrow = 2, byrow = TRUE),
         shape = guide_legend(nrow = 2, byrow = TRUE),
         linetype = guide_legend(nrow = 2, byrow = TRUE)) +
  
  theme_bw(base_size = 12) +
  
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 10),
    legend.key.width = grid::unit(1.3, "cm"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
    plot.margin = margin(10, 12, 10, 10)
  )

print(figure_45)





# ============================================================
# STATISTICAL TESTS FOR ENSEMBLE WEIGHT STABILITY
# ============================================================


# ------------------------------------------------------------
# 18. Prepare mixed-effects model data
# ------------------------------------------------------------

o4_tv_model_data <- o4_stability

contrasts(o4_tv_model_data$Method) <- contr.sum(length(method_levels))
contrasts(o4_tv_model_data$MissingLabel) <- contr.sum(length(missing_levels))
contrasts(o4_tv_model_data$Contamination) <- contr.sum(length(contamination_levels))


# ------------------------------------------------------------
# 19. Fit weight stability model
# ------------------------------------------------------------

o4_tv_model <- lmerTest::lmer(
  Weight_TV ~ Method * MissingLabel * Contamination + (1 | Rep),
  data = o4_tv_model_data, REML = TRUE,
  control = lme4::lmerControl(optimizer = "bobyqa",
                              optCtrl = list(maxfun = 200000))
)


# ------------------------------------------------------------
# 20. Type III omnibus tests
# ------------------------------------------------------------

o4_tv_omnibus <- anova(o4_tv_model, type = 3, ddf = "Satterthwaite") %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Effect") %>%
  transmute(Effect, Sum_Squares = `Sum Sq`, Mean_Squares = `Mean Sq`,
            NumDF, DenDF, F_Value = `F value`, P_Value = `Pr(>F)`)

cat("\n===== WEIGHT STABILITY OMNIBUS TESTS =====\n")

o4_tv_omnibus |> data.frame()


# ------------------------------------------------------------
# 21. Paired change in weight stability from 5% to 60%
# ------------------------------------------------------------

o4_tv_change <- o4_tv_rep %>%
  filter(MissingPct %in% c(5, 60)) %>%
  dplyr::select(Rep, Method, MissingLabel, Rep_TV) %>%
  pivot_wider(names_from = MissingLabel, values_from = Rep_TV) %>%
  mutate(Difference = M60 - M5)

o4_tv_change_tests <- o4_tv_change %>%
  group_by(Method) %>%
  summarise(N = n(), Mean_M5 = mean(M5), Mean_M60 = mean(M60),
            Mean_Difference = mean(Difference), SD = sd(Difference),
            MCSE = SD / sqrt(N),
            CI_Lower = Mean_Difference - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_Difference + qt(0.975, df = N - 1) * MCSE,
            T_Value = if_else(MCSE > 0, Mean_Difference / MCSE, NA_real_),
            P_Value = 2 * pt(-abs(T_Value), df = N - 1),
            .groups = "drop") %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm"))

cat("\n===== CHANGE IN WEIGHT STABILITY FROM M5 TO M60 =====\n")

o4_tv_change_tests |> data.frame()





# ============================================================
# SECTION 4.7.3: EMPIRICAL ORACLE GAP
# ============================================================


# ------------------------------------------------------------
# 22. Validate empirical oracle gap calculation
# ------------------------------------------------------------

o4_gap_validation <- o4_oracle %>%
  group_by(Scenario) %>%
  summarise(Observations = n(),
            Maximum_Error = max(abs(Oracle_Gap - (SL_LogLoss - Oracle_LogLoss))),
            .groups = "drop")

cat("\n===== EMPIRICAL ORACLE GAP VALIDATION =====\n")

o4_gap_validation |> data.frame()

stopifnot(all(o4_gap_validation$Maximum_Error < 1e-10))


# ------------------------------------------------------------
# 23. Replication-level empirical oracle gap
# ------------------------------------------------------------

o4_gap_rep <- o4_oracle %>%
  group_by(Rep, Scenario) %>%
  summarise(Rep_Gap = mean(Oracle_Gap),
            Rep_Abs_Gap = mean(Abs_Oracle_Gap),
            Rep_Negative = mean(Negative_Gap),
            Rep_SL_Loss = mean(SL_LogLoss),
            Rep_Oracle_Loss = mean(Oracle_LogLoss),
            N_Conditions = n(), .groups = "drop")

stopifnot(all(o4_gap_rep$N_Conditions == n_conditions))


# ------------------------------------------------------------
# 24. Monte Carlo summary of empirical oracle gap
# ------------------------------------------------------------

o4_gap_summary <- o4_gap_rep %>%
  group_by(Scenario) %>%
  summarise(N = n(), Mean_Gap = mean(Rep_Gap),
            Mean_Abs_Gap = mean(Rep_Abs_Gap),
            SD = sd(Rep_Gap), MCSE = SD / sqrt(N),
            CI_Lower = Mean_Gap - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_Gap + qt(0.975, df = N - 1) * MCSE,
            Abs_MCSE = sd(Rep_Abs_Gap) / sqrt(N),
            Abs_CI_Lower = Mean_Abs_Gap - qt(0.975, df = N - 1) * Abs_MCSE,
            Abs_CI_Upper = Mean_Abs_Gap + qt(0.975, df = N - 1) * Abs_MCSE,
            Negative_Gap_Frequency = 100 * mean(Rep_Negative),
            Mean_SL_LogLoss = mean(Rep_SL_Loss),
            Mean_Oracle_LogLoss = mean(Rep_Oracle_Loss),
            .groups = "drop") %>%
  arrange(Scenario)

cat("\n===== OVERALL EMPIRICAL ORACLE GAP =====\n")

o4_gap_summary |> data.frame()


# ------------------------------------------------------------
# TABLE 4.9
# Empirical oracle gap across experimental scenarios
# ------------------------------------------------------------

table_49 <- o4_gap_summary %>%
  transmute(Scenario,
            Mean_Gap = round(Mean_Gap, 5),
            Mean_Absolute_Gap = round(Mean_Abs_Gap, 5),
            CI_95 = sprintf("(%.5f, %.5f)", CI_Lower, CI_Upper),
            Negative_Gap_Percentage = round(Negative_Gap_Frequency, 2))

cat("\n===== TABLE 4.9: EMPIRICAL ORACLE GAP =====\n")

table_49 |> data.frame()




# ------------------------------------------------------------
# 25. Replication-level oracle gap by missingness
# ------------------------------------------------------------

o4_gap_missingness_rep <- o4_oracle %>%
  group_by(Rep, Scenario, MissingLabel, MissingPct) %>%
  summarise(Rep_Gap = mean(Oracle_Gap),
            Rep_Abs_Gap = mean(Abs_Oracle_Gap),
            Rep_Negative = mean(Negative_Gap),
            .groups = "drop")


# ------------------------------------------------------------
# 26. Oracle gap summary by missingness
# ------------------------------------------------------------

o4_gap_missingness <- o4_gap_missingness_rep %>%
  group_by(Scenario, MissingLabel, MissingPct) %>%
  summarise(N = n(), Mean_Gap = mean(Rep_Gap),
            Mean_Abs_Gap = mean(Rep_Abs_Gap),
            Negative_Gap_Frequency = 100 * mean(Rep_Negative),
            SD = sd(Rep_Gap), MCSE = SD / sqrt(N),
            CI_Lower = Mean_Gap - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_Gap + qt(0.975, df = N - 1) * MCSE,
            Abs_MCSE = sd(Rep_Abs_Gap) / sqrt(N),
            Abs_CI_Lower = Mean_Abs_Gap - qt(0.975, df = N - 1) * Abs_MCSE,
            Abs_CI_Upper = Mean_Abs_Gap + qt(0.975, df = N - 1) * Abs_MCSE,
            .groups = "drop") %>%
  arrange(Scenario, MissingPct)

cat("\n===== ORACLE GAP ACROSS MISSINGNESS PROPORTIONS =====\n")

o4_gap_missingness |> data.frame()


# ------------------------------------------------------------
# 27. Oracle gap by imputation method
# ------------------------------------------------------------

o4_gap_method <- o4_oracle %>%
  group_by(Rep, Method, Scenario) %>%
  summarise(Rep_Gap = mean(Oracle_Gap),
            Rep_Abs_Gap = mean(Abs_Oracle_Gap),
            Rep_Negative = mean(Negative_Gap), .groups = "drop") %>%
  group_by(Method, Scenario) %>%
  summarise(N = n(), Mean_Gap = mean(Rep_Gap),
            Mean_Abs_Gap = mean(Rep_Abs_Gap),
            MCSE = sd(Rep_Gap) / sqrt(N),
            CI_Lower = Mean_Gap - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_Gap + qt(0.975, df = N - 1) * MCSE,
            Negative_Gap_Frequency = 100 * mean(Rep_Negative),
            .groups = "drop")

o4_gap_method_table <- o4_gap_method %>%
  dplyr::select(Method, Scenario, Mean_Gap) %>%
  pivot_wider(names_from = Scenario, values_from = Mean_Gap) %>%
  mutate(across(c(Development, D0, D1, D2), ~ round(.x, 5))) %>%
  arrange(Method)

cat("\n===== EMPIRICAL ORACLE GAP BY METHOD =====\n")

o4_gap_method_table |> data.frame()





# ============================================================
# FIGURE 4.6
# Empirical oracle gap across missingness proportions
# ============================================================

o4_scenario_colours <- c(
  Development = "#000000",
  D0 = "#009E73",
  D1 = "#0072B2",
  D2 = "#D55E00"
)

o4_scenario_shapes <- c(Development = 16, D0 = 17, D1 = 15, D2 = 18)

o4_scenario_lines <- c(
  Development = "solid", D0 = "dashed",
  D1 = "dotdash", D2 = "longdash"
)

o4_gap_figure_data <- o4_gap_missingness %>%
  dplyr::select(Scenario, MissingPct, Mean_Gap, Mean_Abs_Gap) %>%
  pivot_longer(cols = c(Mean_Gap, Mean_Abs_Gap),
               names_to = "Measure", values_to = "Estimate") %>%
  mutate(Measure = factor(Measure, levels = c("Mean_Gap", "Mean_Abs_Gap"),
                          labels = c("A. Mean empirical oracle gap",
                                     "B. Mean absolute oracle gap")))

figure_46 <- ggplot(o4_gap_figure_data,
                    aes(x = MissingPct, y = Estimate, colour = Scenario,
                        shape = Scenario, linetype = Scenario, group = Scenario)) +
  
  geom_hline(yintercept = 0, colour = "grey40",
             linetype = "dotted", linewidth = 0.6) +
  
  geom_line(linewidth = 0.9) +
  
  geom_point(size = 2.8, stroke = 1) +
  
  facet_wrap(~ Measure, scales = "free_y", ncol = 2) +
  
  scale_colour_manual(values = o4_scenario_colours) +
  
  scale_shape_manual(values = o4_scenario_shapes) +
  
  scale_linetype_manual(values = o4_scenario_lines) +
  
  scale_x_continuous(breaks = c(5, 15, 30, 45, 50, 60),
                     labels = function(x) paste0(x, "%")) +
  
  scale_y_continuous(labels = scales::label_number(accuracy = 0.001),
                     expand = expansion(mult = c(0.08, 0.08))) +
  
  labs(x = "Development missingness proportion",
       y = "Oracle gap (logarithmic loss)",
       colour = "Scenario", shape = "Scenario", linetype = "Scenario") +
  
  theme_bw(base_size = 12) +
  
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    legend.key.width = grid::unit(1.3, "cm"),
    strip.background = element_rect(fill = "grey95", colour = "black"),
    strip.text = element_text(face = "bold", size = 11),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
    panel.spacing = grid::unit(1, "lines")
  )

print(figure_46)





# ============================================================
# SECTION 4.7.4: ORACLE TRANSFER
# SUPERVISOR FIX 3: INCORPORATION OF D0 BASELINE
# ============================================================


# ------------------------------------------------------------
# 28. Extract deployment oracle transfer
# ------------------------------------------------------------

o4_transfer <- o4_oracle %>%
  filter(Scenario %in% c("D0", "D1", "D2")) %>%
  mutate(Scenario = factor(as.character(Scenario), levels = c("D0", "D1", "D2")),
         MissingLabel = factor(as.character(MissingLabel), levels = missing_levels),
         Method = factor(as.character(Method), levels = method_levels),
         Contamination = factor(as.character(Contamination), levels = contamination_levels),
         Rep = factor(Rep), Missing10 = MissingPct / 10)

stopifnot(
  nrow(o4_transfer) == total_conditions * 3,
  !anyNA(o4_transfer$Oracle_Transfer),
  all(o4_transfer$Oracle_Transfer %in% c(0, 1))
)


# ------------------------------------------------------------
# 29. Validate D1 and D2 oracle transfer at M50
# ------------------------------------------------------------

o4_transfer_m50 <- o4_transfer %>%
  filter(MissingPct == 50, Scenario %in% c("D1", "D2")) %>%
  dplyr::select(Rep, ConditionKey, Scenario, Oracle_Transfer) %>%
  pivot_wider(names_from = Scenario, values_from = Oracle_Transfer) %>%
  summarise(Comparisons = n(), Identical = sum(D1 == D2),
            Different = sum(D1 != D2),
            Maximum_Difference = max(abs(D1 - D2)))

cat("\n===== M50 ORACLE TRANSFER VALIDATION =====\n")

o4_transfer_m50 |> data.frame()

stopifnot(
  o4_transfer_m50$Comparisons == n_replications * 7 * 4,
  o4_transfer_m50$Different == 0
)




# ------------------------------------------------------------
# 31. Replication-level oracle transfer
# ------------------------------------------------------------

o4_transfer_rep <- o4_transfer %>%
  group_by(Rep, Scenario, MissingLabel, MissingPct) %>%
  summarise(Transfer = mean(Oracle_Transfer),
            N_Conditions = n(), .groups = "drop")

stopifnot(all(o4_transfer_rep$N_Conditions == 28))


# ------------------------------------------------------------
# 32. Oracle transfer by scenario and missingness
# ------------------------------------------------------------

o4_transfer_summary <- o4_transfer_rep %>%
  group_by(Scenario, MissingLabel, MissingPct) %>%
  summarise(N = n(), Transfer_Probability = mean(Transfer),
            SD = sd(Transfer), MCSE = SD / sqrt(N),
            CI_Lower = Transfer_Probability - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Transfer_Probability + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(MissingPct, Scenario)

cat("\n===== ORACLE TRANSFER BY SCENARIO AND MISSINGNESS =====\n")

o4_transfer_summary |> data.frame()


# ------------------------------------------------------------
# 33. Direct comparison with the D0 baseline
# ------------------------------------------------------------

o4_transfer_wide <- o4_transfer_summary %>%
  dplyr::select(MissingLabel, MissingPct, Scenario, Transfer_Probability) %>%
  pivot_wider(names_from = Scenario, values_from = Transfer_Probability) %>%
  arrange(MissingPct) %>%
  mutate(D1_minus_D0 = D1 - D0,
         D2_minus_D0 = D2 - D0,
         D1_minus_D0_PP = 100 * (D1 - D0),
         D2_minus_D0_PP = 100 * (D2 - D0),
         D0_Decline_From_M5 = first(D0) - D0,
         Total_D1_Decline = first(D0) - D1,
         Additional_D1_Decline = D0 - D1,
         Share_D1_Decline_Already_in_D0 = if_else(
           MissingPct > 5 & Total_D1_Decline > 1e-12,
           100 * D0_Decline_From_M5 / Total_D1_Decline,
           NA_real_))

cat("\n===== D0 BASELINE AND ADDITIONAL DEPLOYMENT EFFECT =====\n")

o4_transfer_wide |> data.frame()





# ------------------------------------------------------------
# 34. Oracle transfer by method, scenario and missingness
# ------------------------------------------------------------

o4_transfer_method <- o4_transfer %>%
  group_by(Rep, Method, Scenario, MissingLabel, MissingPct) %>%
  summarise(Transfer = mean(Oracle_Transfer), .groups = "drop") %>%
  group_by(Method, Scenario, MissingLabel, MissingPct) %>%
  summarise(N = n(), Transfer_Probability = mean(Transfer),
            SD = sd(Transfer), MCSE = SD / sqrt(N),
            CI_Lower = Transfer_Probability - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Transfer_Probability + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop") %>%
  arrange(Scenario, Method, MissingPct)


# ------------------------------------------------------------
# 35. Supporting oracle transfer table
# ------------------------------------------------------------

o4_transfer_method_table <- o4_transfer_method %>%
  dplyr::select(Method, Scenario, MissingLabel, Transfer_Probability) %>%
  pivot_wider(names_from = MissingLabel, values_from = Transfer_Probability) %>%
  dplyr::select(Method, Scenario, all_of(missing_levels)) %>%
  mutate(across(all_of(missing_levels), ~ round(.x, 4))) %>%
  arrange(Scenario, Method)

cat("\n===== ORACLE TRANSFER BY IMPUTATION METHOD =====\n")

o4_transfer_method_table |> data.frame()


# ------------------------------------------------------------
# 36. Overall oracle transfer by method and scenario
# ------------------------------------------------------------

o4_transfer_method_overall <- o4_transfer %>%
  group_by(Rep, Method, Scenario) %>%
  summarise(Transfer = mean(Oracle_Transfer), .groups = "drop") %>%
  group_by(Method, Scenario) %>%
  summarise(N = n(), Transfer_Probability = mean(Transfer),
            MCSE = sd(Transfer) / sqrt(N),
            CI_Lower = Transfer_Probability - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Transfer_Probability + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop")

o4_transfer_method_wide <- o4_transfer_method_overall %>%
  dplyr::select(Method, Scenario, Transfer_Probability) %>%
  pivot_wider(names_from = Scenario, values_from = Transfer_Probability) %>%
  mutate(D1_minus_D0 = D1 - D0, D2_minus_D0 = D2 - D0) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4))) %>%
  arrange(Method)

cat("\n===== OVERALL ORACLE TRANSFER BY METHOD =====\n")

o4_transfer_method_wide |> data.frame()




# ============================================================
# H4a: MAGNITUDE OF THE DEVELOPMENT ORACLE GAP
# ============================================================


# ------------------------------------------------------------
# 37. Overall development oracle gap
# ------------------------------------------------------------

h4_development_gap <- o4_gap_rep %>%
  filter(Scenario == "Development") %>%
  summarise(N = n(), Mean_Gap = mean(Rep_Gap),
            Mean_Absolute_Gap = mean(Rep_Abs_Gap),
            SD = sd(Rep_Abs_Gap), MCSE = SD / sqrt(N),
            CI_Lower = Mean_Absolute_Gap - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_Absolute_Gap + qt(0.975, df = N - 1) * MCSE,
            Upper_One_Sided_95 = Mean_Absolute_Gap + qt(0.95, df = N - 1) * MCSE,
            Negative_Gap_Percentage = 100 * mean(Rep_Negative))

cat("\n===== H4a: DEVELOPMENT ORACLE GAP =====\n")

h4_development_gap |> data.frame()


# ------------------------------------------------------------
# 38. Development oracle gap by missingness
# ------------------------------------------------------------

h4_gap_by_missingness <- o4_gap_missingness_rep %>%
  filter(Scenario == "Development") %>%
  group_by(MissingLabel, MissingPct) %>%
  summarise(N = n(), Mean_Gap = mean(Rep_Gap),
            Mean_Absolute_Gap = mean(Rep_Abs_Gap),
            MCSE = sd(Rep_Abs_Gap) / sqrt(N),
            Upper_One_Sided_95 = Mean_Absolute_Gap + qt(0.95, df = N - 1) * MCSE,
            Negative_Gap_Percentage = 100 * mean(Rep_Negative),
            .groups = "drop") %>%
  arrange(MissingPct)

cat("\n===== H4a: DEVELOPMENT GAP BY MISSINGNESS =====\n")

h4_gap_by_missingness |> data.frame()


# ------------------------------------------------------------
# 39. Function for formal small-gap assessment
# Run only after establishing a justified tolerance
# ------------------------------------------------------------

h4_small_gap_test <- function(delta) {
  
  stopifnot(is.numeric(delta), length(delta) == 1, is.finite(delta), delta > 0)
  
  h4_gap_by_missingness %>%
    mutate(Tolerance = delta,
           T_Value = if_else(MCSE > 0,
                             (Mean_Absolute_Gap - delta) / MCSE, NA_real_),
           P_Value = pt(T_Value, df = N - 1),
           Adjusted_P = p.adjust(P_Value, method = "holm"),
           Below_Tolerance = Adjusted_P < o4_alpha)
}




# ============================================================
# H4b: LOGISTIC MIXED-EFFECTS MODEL FOR ORACLE TRANSFER
# SUPERVISOR'S CORRECTED MODEL
# ============================================================


# ------------------------------------------------------------
# 40. Specify reference categories
# ------------------------------------------------------------

h4_model_data <- o4_transfer %>%
  mutate(Scenario = relevel(Scenario, ref = "D0"),
         MissingLabel = relevel(MissingLabel, ref = "M5"),
         Method = relevel(Method, ref = "Median"),
         Contamination = relevel(Contamination, ref = "O0"))


# ------------------------------------------------------------
# 41. Fit corrected logistic mixed-effects model
# ------------------------------------------------------------

h4_transfer_model <- lme4::glmer(
  Oracle_Transfer ~ Scenario * MissingLabel + Method + Contamination + (1 | Rep),
  data = h4_model_data, family = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa",
                         optCtrl = list(maxfun = 200000))
)


# ------------------------------------------------------------
# 42. Model convergence and diagnostics
# ------------------------------------------------------------

h4_convergence_message <- h4_transfer_model@optinfo$conv$lme4$messages

h4_model_diagnostics <- tibble(
  Observations = nobs(h4_transfer_model),
  Replications = nlevels(h4_model_data$Rep),
  AIC = AIC(h4_transfer_model),
  BIC = BIC(h4_transfer_model),
  LogLikelihood = as.numeric(logLik(h4_transfer_model)),
  Singular = lme4::isSingular(h4_transfer_model, tol = 1e-4),
  Convergence_Code = h4_transfer_model@optinfo$conv$opt,
  Replication_SD = sqrt(as.numeric(VarCorr(h4_transfer_model)$Rep[1, 1])),
  Convergence_Message = if (is.null(h4_convergence_message)) {
    "None"
  } else {
    paste(h4_convergence_message, collapse = "; ")
  }
)

cat("\n===== H4 LOGISTIC MIXED MODEL DIAGNOSTICS =====\n")

h4_model_diagnostics |> data.frame()


# ------------------------------------------------------------
# 43. Extract fixed-effect coefficients and odds ratios
# ------------------------------------------------------------

h4_coefficients <- as.data.frame(coef(summary(h4_transfer_model))) %>%
  tibble::rownames_to_column("Term") %>%
  transmute(Term, Log_Odds_Estimate = Estimate, SE = `Std. Error`,
            Z_Value = `z value`, P_Value = `Pr(>|z|)`,
            Odds_Ratio = exp(Log_Odds_Estimate),
            OR_CI_Lower = exp(Log_Odds_Estimate - qnorm(0.975) * SE),
            OR_CI_Upper = exp(Log_Odds_Estimate + qnorm(0.975) * SE))

cat("\n===== H4 LOGISTIC MIXED MODEL COEFFICIENTS =====\n")

h4_coefficients |> data.frame()


# ------------------------------------------------------------
# 44. Omnibus tests of model effects
# ------------------------------------------------------------

h4_omnibus_tests <- emmeans::joint_tests(h4_transfer_model) %>%
  as.data.frame()

cat("\n===== H4 OMNIBUS TESTS =====\n")

h4_omnibus_tests



# ============================================================
# MODEL-ESTIMATED ORACLE TRANSFER PROBABILITIES
# ============================================================


# ------------------------------------------------------------
# 45. Estimated marginal means on the probability scale
# ------------------------------------------------------------

h4_emm <- emmeans::emmeans(
  h4_transfer_model, ~ Scenario | MissingLabel,
  type = "response", weights = "equal"
)

h4_transfer_probabilities <- as.data.frame(
  summary(h4_emm, infer = c(TRUE, FALSE), level = 0.95)
) %>%
  transmute(Scenario, MissingLabel,
            MissingPct = as.numeric(sub("M", "", as.character(MissingLabel))),
            Transfer_Probability = prob, SE,
            CI_Lower = asymp.LCL, CI_Upper = asymp.UCL) %>%
  arrange(MissingPct, Scenario)

cat("\n===== MODEL-ESTIMATED ORACLE TRANSFER PROBABILITIES =====\n")

h4_transfer_probabilities |> data.frame()


# ------------------------------------------------------------
# 46. Wide summary of estimated transfer probabilities
# ------------------------------------------------------------

h4_transfer_probability_table <- h4_transfer_probabilities %>%
  mutate(Estimate = sprintf("%.4f (%.4f, %.4f)",
                            Transfer_Probability, CI_Lower, CI_Upper)) %>%
  dplyr::select(MissingLabel, MissingPct, Scenario, Estimate) %>%
  pivot_wider(names_from = Scenario, values_from = Estimate) %>%
  arrange(MissingPct) %>%
  dplyr::select(MissingLabel, D0, D1, D2)

cat("\n===== ORACLE TRANSFER PROBABILITIES AND 95% CI =====\n")

h4_transfer_probability_table |> data.frame()




# ============================================================
# PLANNED CONTRASTS AGAINST THE D0 BASELINE
# ============================================================


# ------------------------------------------------------------
# 47. Convert estimated marginal means to probability scale
# ------------------------------------------------------------

h4_emm_probability <- emmeans::regrid(h4_emm, transform = "response")


# ------------------------------------------------------------
# 48. D1 minus D0 and D2 minus D0 contrasts
# ------------------------------------------------------------

h4_d0_contrasts <- emmeans::contrast(
  h4_emm_probability,
  method = list("D1 - D0" = c(-1, 1, 0),
                "D2 - D0" = c(-1, 0, 1)),
  by = "MissingLabel"
)


# ------------------------------------------------------------
# 49. Extract probability differences and adjusted p-values
# ------------------------------------------------------------

h4_d0_tests <- as.data.frame(
  summary(h4_d0_contrasts, infer = c(TRUE, TRUE), adjust = "none")
) %>%
  mutate(MissingPct = as.numeric(sub("M", "", as.character(MissingLabel))),
         Adjusted_P = p.adjust(p.value, method = "holm"),
         Critical_Value = qnorm(1 - o4_alpha / (2 * n()))) %>%
  transmute(MissingLabel, MissingPct, Comparison = contrast,
            Probability_Difference = estimate,
            Difference_PP = 100 * estimate,
            SE_PP = 100 * SE,
            CI_Lower_PP = 100 * (estimate - Critical_Value * SE),
            CI_Upper_PP = 100 * (estimate + Critical_Value * SE),
            Z_Value = z.ratio, P_Value = p.value, Adjusted_P) %>%
  arrange(MissingPct, Comparison)

cat("\n===== H4: D1 AND D2 VERSUS D0 IN PERCENTAGE POINTS =====\n")

h4_d0_tests |> data.frame()





# ============================================================
# H4: CHANGE IN ORACLE TRANSFER FROM M5 TO M60
# ============================================================


# ------------------------------------------------------------
# 50. Estimated probabilities by missingness within scenario
# ------------------------------------------------------------

h4_missingness_emm <- emmeans::emmeans(
  h4_transfer_model, ~ MissingLabel | Scenario,
  weights = "equal"
)

h4_missingness_probability <- emmeans::regrid(
  h4_missingness_emm, transform = "response"
)


# ------------------------------------------------------------
# 51. M60 versus M5 contrasts
# ------------------------------------------------------------

h4_decline_contrasts <- emmeans::contrast(
  h4_missingness_probability,
  method = list("M60 - M5" = c(-1, 0, 0, 0, 0, 1)),
  by = "Scenario"
)


# ------------------------------------------------------------
# 52. Extract changes in percentage points
# ------------------------------------------------------------

h4_decline_tests <- as.data.frame(
  summary(h4_decline_contrasts, infer = c(TRUE, TRUE), adjust = "none")
) %>%
  mutate(Adjusted_P = p.adjust(p.value, method = "holm"),
         Critical_Value = qnorm(1 - o4_alpha / (2 * n()))) %>%
  transmute(Scenario, Comparison = contrast,
            Probability_Difference = estimate,
            Difference_PP = 100 * estimate,
            SE_PP = 100 * SE,
            CI_Lower_PP = 100 * (estimate - Critical_Value * SE),
            CI_Upper_PP = 100 * (estimate + Critical_Value * SE),
            Z_Value = z.ratio, P_Value = p.value, Adjusted_P)

cat("\n===== H4: CHANGE IN ORACLE TRANSFER FROM 5% TO 60% =====\n")

h4_decline_tests |> data.frame()




# ============================================================
# H4: SUPPLEMENTARY TREND ANALYSIS
# ============================================================


# ------------------------------------------------------------
# 53. Logistic mixed model per 10 percentage-point increase
# ------------------------------------------------------------

h4_trend_model <- lme4::glmer(
  Oracle_Transfer ~ Scenario * Missing10 + Method + Contamination + (1 | Rep),
  data = h4_model_data, family = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa",
                         optCtrl = list(maxfun = 200000))
)


# ------------------------------------------------------------
# 54. Estimate scenario-specific missingness trends
# ------------------------------------------------------------

h4_trends <- emmeans::emtrends(
  h4_trend_model, ~ Scenario, var = "Missing10"
)

h4_missing10_result <- as.data.frame(
  summary(h4_trends, infer = c(TRUE, TRUE), adjust = "none")
) %>%
  transmute(Scenario, Log_Odds_Estimate = Missing10.trend,
            SE, Z_Value = z.ratio, P_Value = p.value,
            Odds_Ratio = exp(Log_Odds_Estimate),
            OR_CI_Lower = exp(Log_Odds_Estimate - qnorm(0.975) * SE),
            OR_CI_Upper = exp(Log_Odds_Estimate + qnorm(0.975) * SE)) %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm"))

cat("\n===== H4: ODDS RATIOS PER 10-PERCENTAGE-POINT INCREASE =====\n")

h4_missing10_result |> data.frame()


# ------------------------------------------------------------
# 55. Compare missingness trends between scenarios
# ------------------------------------------------------------

h4_trend_comparisons <- as.data.frame(
  summary(pairs(h4_trends), infer = c(TRUE, TRUE), adjust = "none")
) %>%
  mutate(Adjusted_P = p.adjust(p.value, method = "holm"))

cat("\n===== COMPARISON OF MISSINGNESS TRENDS =====\n")

h4_trend_comparisons |> data.frame()





# ============================================================
# H4: PAIRED REPLICATION-LEVEL SENSITIVITY ANALYSIS
# ============================================================


# ------------------------------------------------------------
# 56. Construct paired differences against D0
# ------------------------------------------------------------

h4_paired_transfer <- o4_transfer_rep %>%
  dplyr::select(Rep, Scenario, MissingLabel, MissingPct, Transfer) %>%
  pivot_wider(names_from = Scenario, values_from = Transfer) %>%
  mutate(D1_minus_D0 = D1 - D0, D2_minus_D0 = D2 - D0)

stopifnot(!anyNA(h4_paired_transfer))


# ------------------------------------------------------------
# 57. Paired replication-level statistical tests
# ------------------------------------------------------------

h4_paired_tests <- h4_paired_transfer %>%
  pivot_longer(cols = c(D1_minus_D0, D2_minus_D0),
               names_to = "Comparison", values_to = "Difference") %>%
  group_by(MissingLabel, MissingPct, Comparison) %>%
  summarise(N = n(), Mean_Difference = mean(Difference),
            SD = sd(Difference), MCSE = SD / sqrt(N),
            Difference_PP = 100 * Mean_Difference,
            CI_Lower_PP = 100 * (Mean_Difference - qt(0.975, df = N - 1) * MCSE),
            CI_Upper_PP = 100 * (Mean_Difference + qt(0.975, df = N - 1) * MCSE),
            T_Value = if_else(MCSE > 0, Mean_Difference / MCSE, NA_real_),
            P_Value = 2 * pt(-abs(T_Value), df = N - 1),
            .groups = "drop") %>%
  mutate(Adjusted_P = p.adjust(P_Value, method = "holm")) %>%
  arrange(MissingPct, Comparison)

cat("\n===== H4: PAIRED REPLICATION-LEVEL SENSITIVITY TESTS =====\n")

h4_paired_tests |> data.frame()



# ------------------------------------------------------------
# B1 clean-data reference for oracle transfer
# ------------------------------------------------------------

o4_b1_transfer <- analysis_ready_data_V2$B1_Oracle %>%
  filter(Scenario == "Deployment") %>%
  select(Rep, Oracle_Transfer)

# Validate B1 oracle transfer

stopifnot(nrow(o4_b1_transfer) == 100,
          n_distinct(o4_b1_transfer$Rep) == 100,
          !anyNA(o4_b1_transfer$Oracle_Transfer),
          all(o4_b1_transfer$Oracle_Transfer %in% c(0, 1)))

# Monte Carlo summary of B1 oracle transfer

o4_b1_reference <- o4_b1_transfer %>%
  summarise(N = n(), Mean = mean(Oracle_Transfer),
            SD = sd(Oracle_Transfer), MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(0.975, df = N - 1) * MCSE,
            Transfer_Probability = Mean)

o4_b1_reference |> data.frame()


# ============================================================
# FIGURE 4.7
# Oracle transfer probability across deployment scenarios
# SUPERVISOR'S CORRECTED FIGURE
# ============================================================

o4_transfer_colours <- c(
  D0 = "#009E73",
  D1 = "#0072B2",
  D2 = "#D55E00"
)

o4_transfer_shapes <- c(D0 = 17, D1 = 16, D2 = 15)

o4_transfer_lines <- c(D0 = "solid", D1 = "dashed", D2 = "dotdash")

o4_transfer_labels <- c(
  D0 = "D0: Complete deployment",
  D1 = "D1: Matched missingness",
  D2 = "D2: Fixed 50% missingness"
)

o4_transfer_dodge <- position_dodge(width = 1.5)

figure_47 <- ggplot(h4_transfer_probabilities,
                    aes(x = MissingPct, y = Transfer_Probability,
                        colour = Scenario, shape = Scenario,
                        linetype = Scenario, group = Scenario)) +
  
  geom_hline(yintercept = o4_b1_reference$Transfer_Probability,
             linetype = "longdash", colour = "grey35", linewidth = 0.8) +
  
  annotate("text", x = 60, y = o4_b1_reference$Transfer_Probability,
           label = "B1 clean-data reference", hjust = 1,
           vjust = ifelse(o4_b1_reference$Transfer_Probability > 0.94, 1.5, -0.7),
           colour = "grey25", size = 3.5) +
  
  geom_line(linewidth = 0.9, position = o4_transfer_dodge) +
  
  geom_errorbar(aes(ymin = CI_Lower, ymax = CI_Upper),
                width = 1.2, linewidth = 0.65,
                position = o4_transfer_dodge) +
  
  geom_point(size = 3, stroke = 1, position = o4_transfer_dodge) +
  
  scale_colour_manual(values = o4_transfer_colours, labels = o4_transfer_labels) +
  
  scale_shape_manual(values = o4_transfer_shapes, labels = o4_transfer_labels) +
  
  scale_linetype_manual(values = o4_transfer_lines, labels = o4_transfer_labels) +
  
  scale_x_continuous(breaks = c(5, 15, 30, 45, 50, 60),
                     labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0.05, 0.05))) +
  
  scale_y_continuous(breaks = seq(0, 1, 0.1),
                     labels = scales::label_percent(accuracy = 1),
                     expand = expansion(mult = c(0.01, 0.04))) +
  
  coord_cartesian(ylim = c(0, 1)) +
  
  labs(x = "Development missingness proportion",
       y = "Model-estimated oracle transfer probability",
       colour = NULL, shape = NULL, linetype = NULL) +
  
  theme_bw(base_size = 12) +
  
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.text = element_text(size = 10.5),
    legend.key.width = grid::unit(1.5, "cm"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(colour = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
    plot.margin = margin(12, 15, 10, 10)
  )

print(figure_47)



# ============================================================
# OBJECTIVE FOUR: CONSOLIDATED RESULTS
# ============================================================

objective4_results <- list(
  
  Validation = o4_validation,
  
  Overall_Weight_Summary = o4_weight_summary,
  Weight_Distribution = o4_weight_distribution,
  Weight_MonteCarlo = o4_weight_mc,
  Weights_By_Method = o4_weights_by_method,
  Weights_By_Missingness = o4_weights_by_missingness,
  Dominant_Learner_Frequency = o4_dominance,
  Dominance_By_Method = o4_dominance_by_method,
  
  Weight_Stability_Summary = o4_tv_summary,
  Weight_Stability_Overall = o4_tv_overall,
  Weight_Stability_Table = o4_tv_table,
  Weight_Stability_Contamination = o4_tv_contamination_table,
  Weight_Stability_Model = o4_tv_model,
  Weight_Stability_Omnibus = o4_tv_omnibus,
  Weight_Stability_Change = o4_tv_change_tests,
  
  Oracle_Gap_Validation = o4_gap_validation,
  Oracle_Gap_Summary = o4_gap_summary,
  Oracle_Gap_By_Missingness = o4_gap_missingness,
  Oracle_Gap_By_Method = o4_gap_method,
  Oracle_Gap_Method_Table = o4_gap_method_table,
  
  M50_Transfer_Validation = o4_transfer_m50,
  B1_Transfer_Reference = o4_b1_reference,
  Transfer_By_Scenario = o4_transfer_summary,
  Transfer_D0_Baseline = o4_transfer_wide,
  Transfer_By_Method = o4_transfer_method,
  Transfer_Method_Table = o4_transfer_method_table,
  Transfer_Method_Overall = o4_transfer_method_wide,
  
  H4_Development_Gap = h4_development_gap,
  H4_Gap_By_Missingness = h4_gap_by_missingness,
  
  H4_Transfer_Model = h4_transfer_model,
  H4_Model_Diagnostics = h4_model_diagnostics,
  H4_Coefficients = h4_coefficients,
  H4_Omnibus = h4_omnibus_tests,
  H4_Transfer_Probabilities = h4_transfer_probabilities,
  H4_Probability_Table = h4_transfer_probability_table,
  
  H4_D0_Contrasts = h4_d0_tests,
  H4_Decline_M5_M60 = h4_decline_tests,
  H4_Trend_Model = h4_trend_model,
  H4_Missing10_Result = h4_missing10_result,
  H4_Trend_Comparisons = h4_trend_comparisons,
  H4_Paired_Sensitivity = h4_paired_tests,
  
  Table_4_8 = table_48,
  Table_4_9 = table_49,
  
  Figure_4_5 = figure_45,
  Figure_4_6 = figure_46,
  Figure_4_7 = figure_47
)

cat("\n===== OBJECTIVE FOUR ANALYSIS COMPLETE =====\n")

names(objective4_results)



# OUTPUT

# learner weights and stability

table_48 |> data.frame()

o4_tv_overall |> data.frame()

o4_tv_table |> data.frame()

o4_tv_omnibus |> data.frame()

print(figure_45)

# Empirical Oracle Gap

table_49 |> data.frame()

o4_gap_missingness |> data.frame()

o4_gap_method_table |> data.frame()

h4_development_gap |> data.frame()

print(figure_46)

# Oracle transfer and H4

o4_transfer_m50 |> data.frame()

o4_b1_reference |> data.frame()

o4_transfer_wide |> data.frame()

h4_model_diagnostics |> data.frame()

h4_omnibus_tests

h4_transfer_probability_table |> data.frame()

h4_d0_tests |> data.frame()

h4_decline_tests |> data.frame()

h4_missing10_result |> data.frame()

print(figure_47)







################################################################################



















################################################################################










# ============================================================
# SECTION 4.8
# IMPUTATION ACCURACY AND NUMERICAL RELIABILITY
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(tibble)

# ------------------------------------------------------------
# 1. Extract the relevant datasets
# ------------------------------------------------------------

nrmse_overall <- analysis_ready_data_V2$NRMSE_Overall
nrmse_variable <- analysis_ready_data_V2$NRMSE_Variable
irmi_v1 <- analysis_ready_data_V2$V1_IRMI_Robust_NRMSE
imputation_plausibility <- analysis_ready_data_V2$ImputationPlausibility
method_diagnostics <- analysis_ready_data_V2$MethodDiagnostics
method_failures <- analysis_ready_data_V2$MethodFailures

method_levels <- c("Median", "NNS", "HotDeck", "missForest",
                   "IRMI", "EMPCA", "NPCoImp")

missing_levels <- c("M5", "M15", "M30", "M45", "M50", "M60")
contamination_levels <- c("O0", "O1", "O2", "O3")
nrmse_scenarios <- c("Development", "D1", "D2")

nrmse_variable <- nrmse_variable %>%
  mutate(Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         Scenario = factor(Scenario, levels = nrmse_scenarios))

nrmse_overall <- nrmse_overall %>%
  mutate(Method = factor(Method, levels = method_levels),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels),
         Scenario = factor(Scenario, levels = nrmse_scenarios))

# ------------------------------------------------------------
# 2. Validate the NRMSE results
# ------------------------------------------------------------

nrmse_check <- nrmse_variable %>%
  group_by(Scenario, Method) %>%
  summarise(Replications = n_distinct(Rep), Variables = n_distinct(Variable),
            Total = n(), Valid = sum(is.finite(NRMSE)),
            Missing = sum(is.na(NRMSE)), Infinite = sum(is.infinite(NRMSE)),
            Negative = sum(NRMSE < 0, na.rm = TRUE),
            Zero = sum(NRMSE == 0, na.rm = TRUE), .groups = "drop")

nrmse_check |> data.frame()

nrmse_overall_check <- nrmse_overall %>%
  group_by(Scenario, Method) %>%
  summarise(Total = n(), Valid = sum(is.finite(Overall_NRMSE)),
            Missing = sum(is.na(Overall_NRMSE)),
            Infinite = sum(is.infinite(Overall_NRMSE)), .groups = "drop")

nrmse_overall_check |> data.frame()

stopifnot(!anyNA(nrmse_variable$Scenario),
          !anyNA(nrmse_variable$Method),
          sum(nrmse_check$Negative) == 0)

# ------------------------------------------------------------
# 3. Robust NRMSE summary function
# ------------------------------------------------------------

robust_nrmse <- function(data, ...) {
  
  data %>%
    group_by(...) %>%
    summarise(Total = n(), Valid = sum(is.finite(NRMSE)),
              Invalid = sum(!is.finite(NRMSE)),
              Mean = mean(NRMSE[is.finite(NRMSE)]),
              Median = median(NRMSE[is.finite(NRMSE)]),
              Q25 = quantile(NRMSE[is.finite(NRMSE)], 0.25, names = FALSE),
              Q75 = quantile(NRMSE[is.finite(NRMSE)], 0.75, names = FALSE),
              Q95 = quantile(NRMSE[is.finite(NRMSE)], 0.95, names = FALSE),
              Maximum = if (Valid > 0) max(NRMSE[is.finite(NRMSE)]) else NA_real_,
              Extreme_gt5 = sum(is.finite(NRMSE) & NRMSE > 5),
              Pct_Extreme_gt5 = 100 * Extreme_gt5 / Valid,
              Extreme_gt10 = sum(is.finite(NRMSE) & NRMSE > 10),
              Reps_With_Extreme = n_distinct(Rep[is.finite(NRMSE) & NRMSE > 5]),
              .groups = "drop")
}

# ------------------------------------------------------------
# 4. Variable-level NRMSE by method and scenario
# ------------------------------------------------------------

nrmse_method_summary <- robust_nrmse(nrmse_variable, Scenario, Method)

nrmse_method_summary |> data.frame()

# ------------------------------------------------------------
# 5. Monte Carlo summary of overall NRMSE
# ------------------------------------------------------------

nrmse_rep_summary <- nrmse_overall %>%
  group_by(Rep, Scenario, Method) %>%
  summarise(Conditions = n(), Valid = sum(is.finite(Overall_NRMSE)),
            Rep_Mean = if (Valid == Conditions) mean(Overall_NRMSE) else NA_real_,
            .groups = "drop")

nrmse_mc_summary <- nrmse_rep_summary %>%
  group_by(Scenario, Method) %>%
  summarise(N = sum(is.finite(Rep_Mean)),
            Mean = mean(Rep_Mean, na.rm = TRUE),
            SD = sd(Rep_Mean, na.rm = TRUE), MCSE = SD / sqrt(N),
            CI_Lower = Mean - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop")

nrmse_mc_summary |> data.frame()

# ------------------------------------------------------------
# 6. TABLE 4.10
# Distribution of variable-level NRMSE by imputation method
# ------------------------------------------------------------

table_410 <- nrmse_method_summary %>%
  transmute(Scenario, Method, Mean = round(Mean, 3),
            Median = round(Median, 3), Q95 = round(Q95, 3),
            Maximum = round(Maximum, 3),
            Extreme = Extreme_gt5, Extreme_Percent = round(Pct_Extreme_gt5, 2),
            Affected_Replications = Reps_With_Extreme)

table_410 |> data.frame()



# ============================================================
# SECTION 4.8.2
# EFFECT OF MISSINGNESS AND CONTAMINATION ON NRMSE
# ============================================================

# ------------------------------------------------------------
# 1. NRMSE by missingness severity
# ------------------------------------------------------------

nrmse_missingness <- robust_nrmse(nrmse_variable, Scenario, Method, MissingLabel)

nrmse_missingness_wide <- nrmse_missingness %>%
  select(Scenario, Method, MissingLabel, Median) %>%
  mutate(Median = round(Median, 3)) %>%
  pivot_wider(names_from = MissingLabel, values_from = Median) %>%
  arrange(Scenario, Method)

nrmse_missingness_wide |> data.frame()

# ------------------------------------------------------------
# 2. NRMSE by outlier contamination
# ------------------------------------------------------------

nrmse_contamination <- robust_nrmse(nrmse_variable, Scenario, Method, Contamination)

nrmse_contamination_wide <- nrmse_contamination %>%
  select(Scenario, Method, Contamination, Median) %>%
  mutate(Median = round(Median, 3)) %>%
  pivot_wider(names_from = Contamination, values_from = Median) %>%
  arrange(Scenario, Method)

nrmse_contamination_wide |> data.frame()

# ------------------------------------------------------------
# 3. FIGURE 4.8
# Distribution of development NRMSE across missingness levels
# ------------------------------------------------------------

nrmse_plot_data <- nrmse_variable %>%
  filter(Scenario == "Development", is.finite(NRMSE), NRMSE > 0)

figure_48 <- ggplot(nrmse_plot_data, aes(x = Method, y = NRMSE)) +
  geom_boxplot(fill = "grey85", colour = "black", linewidth = 0.45,
               outlier.size = 0.6, outlier.alpha = 0.35, width = 0.70) +
  geom_hline(yintercept = 5, linetype = "dashed", linewidth = 0.65,
             colour = "black") +
  facet_wrap(~ MissingLabel, nrow = 2,
             labeller = as_labeller(c(M5 = "5%", M15 = "15%", M30 = "30%",
                                      M45 = "45%", M50 = "50%", M60 = "60%"))) +
  scale_y_log10(labels = scales::label_number(accuracy = 0.01)) +
  scale_x_discrete(labels = c(Median = "Median", NNS = "NNS",
                              HotDeck = "Hot-Deck", missForest = "missForest",
                              IRMI = "IRMI", EMPCA = "EM-PCA", NPCoImp = "NPCoImp")) +
  labs(x = "Imputation method", y = "Variable-level NRMSE (log scale)") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold", size = 11),
        axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"),
        axis.text.y = element_text(colour = "black"),
        axis.title = element_text(face = "bold"))

print(figure_48)




# ============================================================
# SECTION 4.8.3
# NUMERICAL STABILITY AND PLAUSIBILITY OF IRMI
# ============================================================

# ------------------------------------------------------------
# 1. Extract original and stabilised IRMI results
# ------------------------------------------------------------

irmi_v1_data <- irmi_v1 %>%
  filter(Method == "IRMI") %>%
  mutate(Scenario = factor(Scenario, levels = nrmse_scenarios),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels))

irmi_v2_data <- nrmse_variable %>% filter(Method == "IRMI")

# ------------------------------------------------------------
# 2. Verify that both versions contain matching records
# ------------------------------------------------------------

irmi_keys <- c("Rep", "Contamination", "MissingLabel", "Scenario", "Variable")

irmi_matching_check <- tibble(
  V1_Records = nrow(irmi_v1_data),
  V2_Records = nrow(irmi_v2_data),
  V1_Duplicates = sum(duplicated(irmi_v1_data[irmi_keys])),
  V2_Duplicates = sum(duplicated(irmi_v2_data[irmi_keys])),
  Unmatched_V1 = nrow(anti_join(irmi_v1_data, irmi_v2_data, by = irmi_keys)),
  Unmatched_V2 = nrow(anti_join(irmi_v2_data, irmi_v1_data, by = irmi_keys))
)

irmi_matching_check |> data.frame()

stopifnot(irmi_matching_check$V1_Duplicates == 0,
          irmi_matching_check$V2_Duplicates == 0,
          irmi_matching_check$Unmatched_V1 == 0,
          irmi_matching_check$Unmatched_V2 == 0)

# ------------------------------------------------------------
# 3. Compare V1 robust IRMI and V2 stabilised IRMI
# ------------------------------------------------------------

irmi_combined <- bind_rows(
  irmi_v1_data %>% select(all_of(irmi_keys), NRMSE) %>%
    mutate(Version = "V1 Robust IRMI"),
  irmi_v2_data %>% select(all_of(irmi_keys), NRMSE) %>%
    mutate(Version = "V2 Stabilised IRMI")
)

irmi_version_summary <- robust_nrmse(irmi_combined, Version, Scenario)

irmi_version_summary |> data.frame()

irmi_version_missingness <- robust_nrmse(irmi_combined, Version, Scenario, MissingLabel)

irmi_version_missingness |> data.frame()

# ------------------------------------------------------------
# 4. Extreme NRMSE by variable
# ------------------------------------------------------------

irmi_variable_summary <- robust_nrmse(irmi_combined, Version, Scenario, Variable)

irmi_variable_summary |> data.frame()

# ------------------------------------------------------------
# 5. Overall V1 versus V2 comparison
# ------------------------------------------------------------

irmi_version_overall <- robust_nrmse(irmi_combined, Version)

irmi_version_overall |> data.frame()

# ------------------------------------------------------------
# 6. Prepare method-specific diagnostics
# ------------------------------------------------------------

diagnostics_clean <- method_diagnostics %>%
  mutate(Diagnostic = as.character(Diagnostic),
         Stage = case_when(
           grepl("^development\\.", Diagnostic) ~ "Development",
           grepl("^deployment\\.D1\\.", Diagnostic) ~ "D1",
           grepl("^deployment\\.D2\\.", Diagnostic) ~ "D2",
           TRUE ~ NA_character_),
         Item = sub("\\.[0-9]+$", "", sub("^.*\\.(IRMI_|EMPCA_)", "\\1", Diagnostic)),
         Stage = factor(Stage, levels = nrmse_scenarios),
         MissingLabel = factor(MissingLabel, levels = missing_levels),
         Contamination = factor(Contamination, levels = contamination_levels))

diagnostic_check <- diagnostics_clean %>%
  count(Method, Stage, Item, name = "Frequency")

diagnostic_check |> data.frame()

stopifnot(!anyNA(diagnostics_clean$Stage))

# ------------------------------------------------------------
# 7. Extract IRMI fallback and convergence diagnostics
# ------------------------------------------------------------

irmi_diagnostics <- diagnostics_clean %>%
  filter(Method == "IRMI",
         Item %in% c("IRMI_Fallback", "IRMI_Gross_Before_Fallback",
                     "IRMI_Gross_After", "IRMI_RLM_NonConverged")) %>%
  mutate(Value = as.numeric(as.character(Value))) %>%
  pivot_wider(id_cols = c(Rep, Contamination, MissingLabel, Stage),
              names_from = Item, values_from = Value)

stopifnot(nrow(irmi_diagnostics) == 7200,
          !anyNA(irmi_diagnostics),
          all(irmi_diagnostics$IRMI_Fallback %in% c(0, 1)))

# ------------------------------------------------------------
# 8. Overall IRMI fallback rates
# ------------------------------------------------------------

irmi_fallback_summary <- irmi_diagnostics %>%
  group_by(Stage) %>%
  summarise(Datasets = n(), Fallback_Count = sum(IRMI_Fallback),
            Fallback_Percent = 100 * mean(IRMI_Fallback),
            Gross_Before = sum(IRMI_Gross_Before_Fallback > 0),
            Gross_After = sum(IRMI_Gross_After > 0),
            RLM_Warnings = sum(IRMI_RLM_NonConverged > 0),
            RLM_Warning_Percent = 100 * mean(IRMI_RLM_NonConverged > 0),
            .groups = "drop")

irmi_fallback_summary |> data.frame()

# ------------------------------------------------------------
# 9. IRMI fallback by missingness severity
# ------------------------------------------------------------

irmi_fallback_missingness <- irmi_diagnostics %>%
  group_by(Stage, MissingLabel) %>%
  summarise(Datasets = n(), Fallback_Count = sum(IRMI_Fallback),
            Fallback_Percent = 100 * mean(IRMI_Fallback),
            Gross_Before = sum(IRMI_Gross_Before_Fallback > 0),
            Gross_After = sum(IRMI_Gross_After > 0),
            RLM_Warning_Percent = 100 * mean(IRMI_RLM_NonConverged > 0),
            .groups = "drop")

irmi_fallback_missingness |> data.frame()

# ------------------------------------------------------------
# 10. IRMI fallback by contamination and missingness
# ------------------------------------------------------------

irmi_fallback_condition <- irmi_diagnostics %>%
  group_by(Stage, Contamination, MissingLabel) %>%
  summarise(N = n(), Fallback_Count = sum(IRMI_Fallback),
            Fallback_Percent = 100 * mean(IRMI_Fallback),
            Median_Gross_Before = median(IRMI_Gross_Before_Fallback),
            Gross_After = sum(IRMI_Gross_After > 0),
            RLM_Warning_Percent = 100 * mean(IRMI_RLM_NonConverged > 0),
            .groups = "drop")

irmi_fallback_wide <- irmi_fallback_condition %>%
  select(Stage, Contamination, MissingLabel, Fallback_Percent) %>%
  pivot_wider(names_from = MissingLabel, values_from = Fallback_Percent)

irmi_fallback_wide |> data.frame()

# ------------------------------------------------------------
# 11. Plausibility of imputed values
# ------------------------------------------------------------

plausibility_summary <- imputation_plausibility %>%
  group_by(Method, Scenario, Variable) %>%
  summarise(Total_Imputed = sum(Imputed_Cells),
            Below_Limit = sum(Below_Bound),
            Above_Limit = sum(Above_Bound),
            Nonfinite = sum(NonFinite),
            Total_Implausible = sum(Implausible),
            Pct_Implausible = 100 * Total_Implausible / Total_Imputed,
            Minimum = min(Min_Imputed, na.rm = TRUE),
            Maximum = max(Max_Imputed, na.rm = TRUE),
            .groups = "drop")

plausibility_summary |> data.frame()

# ------------------------------------------------------------
# 12. Overall plausibility by method and scenario
# ------------------------------------------------------------

plausibility_overall <- imputation_plausibility %>%
  group_by(Method, Scenario) %>%
  summarise(Total_Imputed = sum(Imputed_Cells),
            Total_Implausible = sum(Implausible),
            Pct_Implausible = 100 * Total_Implausible / Total_Imputed,
            Below_Limit = sum(Below_Bound), Above_Limit = sum(Above_Bound),
            Nonfinite = sum(NonFinite), .groups = "drop")

plausibility_overall |> data.frame()




# ============================================================
# SECTION 4.8.4
# EM-PCA FAILURE, CONVERGENCE AND COMPONENT SELECTION
# ============================================================

# ------------------------------------------------------------
# 1. EM-PCA failure rates
# ------------------------------------------------------------

empca_n_rep <- n_distinct(analysis_ready_data_V2$Objective1_D0$Rep)

empca_grid <- expand_grid(Contamination = contamination_levels,
                          MissingLabel = missing_levels)

if (is.null(method_failures) || nrow(method_failures) == 0) {
  
  empca_failure_summary <- empca_grid %>%
    mutate(Expected = empca_n_rep, Failures = 0L, Failure_Percent = 0)
  
} else {
  
  empca_failures <- method_failures %>%
    filter(Method == "EMPCA") %>%
    mutate(Contamination = as.character(Contamination),
           MissingLabel = as.character(MissingLabel)) %>%
    count(Contamination, MissingLabel, name = "Failures")
  
  empca_failure_summary <- empca_grid %>%
    left_join(empca_failures, by = c("Contamination", "MissingLabel")) %>%
    mutate(Expected = empca_n_rep, Failures = replace_na(Failures, 0L),
           Failure_Percent = 100 * Failures / Expected)
}

empca_failure_summary |> data.frame()

# ------------------------------------------------------------
# 2. Extract EM-PCA diagnostics
# ------------------------------------------------------------

empca_diagnostics <- diagnostics_clean %>%
  filter(Method == "EMPCA",
         Item %in% c("EMPCA_ncp", "EMPCA_NonConverged")) %>%
  mutate(Value = as.numeric(as.character(Value))) %>%
  pivot_wider(id_cols = c(Rep, Contamination, MissingLabel, Stage),
              names_from = Item, values_from = Value)

stopifnot(nrow(empca_diagnostics) == 7200,
          !anyNA(empca_diagnostics),
          all(empca_diagnostics$EMPCA_NonConverged %in% c(0, 1)),
          all(empca_diagnostics$EMPCA_ncp %in% 0:5))

# ------------------------------------------------------------
# 3. Overall EM-PCA convergence summary
# ------------------------------------------------------------

empca_convergence_summary <- empca_diagnostics %>%
  group_by(Stage) %>%
  summarise(Datasets = n(),
            Converged = sum(EMPCA_NonConverged == 0),
            Nonconverged = sum(EMPCA_NonConverged == 1),
            Nonconvergence_Percent = 100 * mean(EMPCA_NonConverged),
            Median_Components = median(EMPCA_ncp),
            Minimum_Components = min(EMPCA_ncp),
            Maximum_Components = max(EMPCA_ncp),
            Zero_Components_Percent = 100 * mean(EMPCA_ncp == 0),
            .groups = "drop")

empca_convergence_summary |> data.frame()

# ------------------------------------------------------------
# 4. Convergence by missingness severity
# ------------------------------------------------------------

empca_convergence_missingness <- empca_diagnostics %>%
  group_by(Stage, MissingLabel) %>%
  summarise(Datasets = n(),
            Nonconverged = sum(EMPCA_NonConverged == 1),
            Nonconvergence_Percent = 100 * mean(EMPCA_NonConverged),
            Median_Components = median(EMPCA_ncp),
            Zero_Components_Percent = 100 * mean(EMPCA_ncp == 0),
            .groups = "drop")

empca_convergence_missingness |> data.frame()

# ------------------------------------------------------------
# 5. Convergence by contamination and missingness
# ------------------------------------------------------------

empca_convergence_condition <- empca_diagnostics %>%
  group_by(Stage, Contamination, MissingLabel) %>%
  summarise(N = n(), Nonconverged = sum(EMPCA_NonConverged),
            Nonconvergence_Percent = 100 * mean(EMPCA_NonConverged),
            Median_Components = median(EMPCA_ncp),
            Zero_Components_Percent = 100 * mean(EMPCA_ncp == 0),
            .groups = "drop")

empca_convergence_wide <- empca_convergence_condition %>%
  select(Stage, Contamination, MissingLabel, Nonconvergence_Percent) %>%
  pivot_wider(names_from = MissingLabel, values_from = Nonconvergence_Percent)

empca_convergence_wide |> data.frame()

# ------------------------------------------------------------
# 6. Distribution of selected principal components
# ------------------------------------------------------------

empca_component_summary <- empca_diagnostics %>%
  count(Stage, EMPCA_ncp, name = "Frequency") %>%
  group_by(Stage) %>%
  mutate(Percentage = 100 * Frequency / sum(Frequency)) %>%
  ungroup()

empca_component_summary |> data.frame()

empca_component_wide <- empca_convergence_condition %>%
  select(Stage, Contamination, MissingLabel, Median_Components) %>%
  pivot_wider(names_from = MissingLabel, values_from = Median_Components)

empca_component_wide |> data.frame()




# ============================================================
# SECTION 4.8.5
# IMPUTATION ACCURACY AND PREDICTIVE PERFORMANCE
# ============================================================

# ------------------------------------------------------------
# 1. Extract D1 predictive performance
# ------------------------------------------------------------

nrmse_predictive <- analysis_ready_data_V2$Objective2_Raw %>%
  filter(Scenario == "D1") %>%
  select(Rep, Contamination, MissingLabel, Method, Scenario,
         AUC, Brier, Scaled_Brier, LogLoss, CITL, Calibration_Slope) %>%
  mutate(Abs_CITL = abs(CITL),
         Slope_Deviation = abs(Calibration_Slope - 1))

nrmse_d1 <- nrmse_overall %>%
  filter(Scenario == "D1") %>%
  select(Rep, Contamination, MissingLabel, Method, Scenario, Overall_NRMSE)

# ------------------------------------------------------------
# 2. Match NRMSE with predictive performance
# ------------------------------------------------------------

nrmse_join_keys <- c("Rep", "Contamination", "MissingLabel", "Method", "Scenario")

stopifnot(!anyDuplicated(nrmse_d1[nrmse_join_keys]),
          !anyDuplicated(nrmse_predictive[nrmse_join_keys]))

nrmse_performance <- inner_join(nrmse_d1, nrmse_predictive, by = nrmse_join_keys)

stopifnot(nrow(nrmse_performance) == nrow(nrmse_d1),
          nrow(nrmse_performance) == nrow(nrmse_predictive))

# ------------------------------------------------------------
# 3. Check matched method sets
# ------------------------------------------------------------

nrmse_matching_check <- nrmse_performance %>%
  group_by(Rep, Contamination, MissingLabel) %>%
  summarise(Methods = n_distinct(Method), .groups = "drop") %>%
  count(Methods, name = "Matched_Conditions")

nrmse_matching_check |> data.frame()

stopifnot(all(nrmse_matching_check$Methods == 7))

# ------------------------------------------------------------
# 4. Spearman correlation function
# ------------------------------------------------------------

safe_spearman <- function(x, y) {
  
  valid <- is.finite(x) & is.finite(y)
  
  if (sum(valid) != 7 || n_distinct(x[valid]) < 2 ||
      n_distinct(y[valid]) < 2) return(NA_real_)
  
  cor(x[valid], y[valid], method = "spearman")
}

# ------------------------------------------------------------
# 5. Calculate within-condition correlations
# ------------------------------------------------------------

nrmse_correlation <- nrmse_performance %>%
  pivot_longer(cols = c(AUC, Brier, Scaled_Brier, LogLoss,
                        Abs_CITL, Slope_Deviation),
               names_to = "Metric", values_to = "Performance") %>%
  group_by(Rep, Contamination, MissingLabel, Metric) %>%
  summarise(Rho = safe_spearman(Overall_NRMSE, Performance),
            .groups = "drop") %>%
  mutate(Aligned_Rho = if_else(Metric %in% c("AUC", "Scaled_Brier"), -Rho, Rho))

# ------------------------------------------------------------
# 6. Distribution of condition-specific correlations
# ------------------------------------------------------------

nrmse_correlation_distribution <- nrmse_correlation %>%
  group_by(Metric) %>%
  summarise(Total = n(), Valid = sum(is.finite(Aligned_Rho)),
            Undefined = sum(!is.finite(Aligned_Rho)),
            Median = median(Aligned_Rho, na.rm = TRUE),
            Q25 = quantile(Aligned_Rho, 0.25, na.rm = TRUE),
            Q75 = quantile(Aligned_Rho, 0.75, na.rm = TRUE),
            Positive_Percent = 100 * mean(Aligned_Rho > 0, na.rm = TRUE),
            .groups = "drop")

nrmse_correlation_distribution |> data.frame()

# ------------------------------------------------------------
# 7. Replication-level correlation summary
# ------------------------------------------------------------

nrmse_correlation_rep <- nrmse_correlation %>%
  group_by(Rep, Metric) %>%
  summarise(Valid_Conditions = sum(is.finite(Aligned_Rho)),
            Mean_Rho = mean(Aligned_Rho, na.rm = TRUE),
            .groups = "drop")

nrmse_correlation_summary <- nrmse_correlation_rep %>%
  filter(is.finite(Mean_Rho)) %>%
  group_by(Metric) %>%
  summarise(N = n(), Mean_Aligned_Rho = mean(Mean_Rho),
            SD = sd(Mean_Rho), MCSE = SD / sqrt(N),
            CI_Lower = Mean_Aligned_Rho - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_Aligned_Rho + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop")

nrmse_correlation_summary |> data.frame()

# ------------------------------------------------------------
# 8. Correlation by missingness severity
# ------------------------------------------------------------

nrmse_correlation_missingness <- nrmse_correlation %>%
  filter(is.finite(Aligned_Rho)) %>%
  group_by(Rep, Metric, MissingLabel) %>%
  summarise(Rep_Rho = mean(Aligned_Rho), .groups = "drop") %>%
  group_by(Metric, MissingLabel) %>%
  summarise(N = n(), Mean_Rho = mean(Rep_Rho),
            MCSE = sd(Rep_Rho) / sqrt(N),
            CI_Lower = Mean_Rho - qt(0.975, df = N - 1) * MCSE,
            CI_Upper = Mean_Rho + qt(0.975, df = N - 1) * MCSE,
            .groups = "drop")

nrmse_correlation_wide <- nrmse_correlation_missingness %>%
  select(Metric, MissingLabel, Mean_Rho) %>%
  mutate(Mean_Rho = round(Mean_Rho, 3)) %>%
  pivot_wider(names_from = MissingLabel, values_from = Mean_Rho)

nrmse_correlation_wide |> data.frame()



# ============================================================
# CONSOLIDATE SECTION 4.8 RESULTS
# ============================================================

section_48_results <- list(
  
  NRMSE_Validation = nrmse_check,
  Overall_NRMSE_Validation = nrmse_overall_check,
  NRMSE_Method_Summary = nrmse_method_summary,
  NRMSE_MonteCarlo_Summary = nrmse_mc_summary,
  NRMSE_Missingness = nrmse_missingness,
  NRMSE_Missingness_Wide = nrmse_missingness_wide,
  NRMSE_Contamination = nrmse_contamination,
  NRMSE_Contamination_Wide = nrmse_contamination_wide,
  
  IRMI_Matching_Check = irmi_matching_check,
  IRMI_Version_Overall = irmi_version_overall,
  IRMI_Version_Summary = irmi_version_summary,
  IRMI_Version_Missingness = irmi_version_missingness,
  IRMI_Variable_Summary = irmi_variable_summary,
  IRMI_Fallback_Summary = irmi_fallback_summary,
  IRMI_Fallback_Missingness = irmi_fallback_missingness,
  IRMI_Fallback_Condition = irmi_fallback_condition,
  IRMI_Fallback_Wide = irmi_fallback_wide,
  
  Plausibility_Summary = plausibility_summary,
  Plausibility_Overall = plausibility_overall,
  
  EMPCA_Failure_Summary = empca_failure_summary,
  EMPCA_Convergence_Summary = empca_convergence_summary,
  EMPCA_Convergence_Missingness = empca_convergence_missingness,
  EMPCA_Convergence_Condition = empca_convergence_condition,
  EMPCA_Convergence_Wide = empca_convergence_wide,
  EMPCA_Component_Summary = empca_component_summary,
  EMPCA_Component_Wide = empca_component_wide,
  
  Correlation_Distribution = nrmse_correlation_distribution,
  Correlation_Summary = nrmse_correlation_summary,
  Correlation_Missingness = nrmse_correlation_missingness,
  Correlation_Wide = nrmse_correlation_wide,
  
  Table_410 = table_410,
  Figure_48 = figure_48
)

names(section_48_results)

cat("\n====================================================\n")
cat("SECTION 4.8 ANALYSIS COMPLETE\n")
cat("====================================================\n")


tictoc::toc()
