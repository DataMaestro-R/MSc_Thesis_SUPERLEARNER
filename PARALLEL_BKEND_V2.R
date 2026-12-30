# CODE IMPLEMENTATION WORKFLOW


# MODULE 0   configuration
# MODULE 1   data preparation
# MODULE 2   synthetic generation function
# MODULE 3   split function
# MODULE 4   contamination function
# MODULE 5   MAR functions
# MODULE 6   development imputation functions
# MODULE 7   deployment imputation functions
# MODULE 8   Super Learner functions
# MODULE 9   performance/oracle functions
# MODULE 10  deployment evaluation functions
# MODULE 11  clinical utility functions
# MODULE 12  B1/weight functions
# MODULE 13  NRMSE function
# MODULE 14  single-condition engine
# MODULE 15  condition grid functions
# MODULE 16  safe execution function
# MODULE 17  storage/aggregation functions
# MODULE 18  checkpoint/config functions
# MODULE 19  replication controller
# MODULE 20  local simulation runner
# MODULE 21  audit function
#
# END OF FILE




# ============================================================
# MODULE 0: PACKAGES AND GLOBAL CONFIGURATION
# ============================================================

library(synthpop)
library(NNS)
library(VIM)
library(missForest)
library(missMDA)   # V2: restored for EM-PCA
library(CoImp)
library(SuperLearner)
library(pROC)
library(glmnet)
library(earth)
library(ranger)
library(xgboost)
library(kernlab)

# Simulation settings
sample_size <- 2000
development_fraction <- 0.80
cv_folds <- 10
master_seed <- 1206
n_replications <- 100

# Factorial design
missing_rates <- c(.05, .15, .30, .45, .50, .60)
contam_levels <- c("O0", "O1", "O2", "O3")
# V2: EMPCA restored. It is listed LAST so that the condition numbers (and
# therefore the seeds) of the original 144 conditions are unchanged; see
# build_condition_grid(). This lets the V1 results of the four unchanged
# methods be reused, and only IRMI and EMPCA be run again.
original_methods <- c("Median",
                      "NNS",
                      "HotDeck",
                      "missForest",
                      "IRMI",
                      "NPCoImp")
imputation_methods <- c(original_methods, "EMPCA")

# ------------------------------------------------------------
# V2 FIX 1: methods whose failure is a RESULT, not a crash.
# A failed EMPCA condition is logged in the MethodFailures table and the
# replication can still be finalised. Any other method failing still stops
# the replication, exactly as in V1.
# ------------------------------------------------------------
failure_tolerant_methods <- c("EMPCA")

# EM-PCA settings. V1 chose the number of components by 10-fold
# cross-validation (method.cv = "Kfold"), which refits EM-PCA hundreds of
# times per dataset and did not finish in over 4 minutes on one dataset in
# our check. GCV approximates leave-one-out cross-validation from a single
# fit per candidate number of components (Josse & Husson 2012).
# method = "Regularized" (missMDA's default, regularised iterative PCA as in
# the proposal): in the 24-dataset check its worst variable NRMSE was at most
# 1.26 with no out-of-bounds values, vs 2.29 and some out-of-bounds values
# for method = "EM".
empca_settings <- list(ncp.min = 0, ncp.max = 5, method = "Regularized",
                       method.cv = "gcv", scale = TRUE, maxiter = 1000)

# ------------------------------------------------------------
# V2 FIX 2: IRMI stability.
# With robust = TRUE, VIM::irmi's robust regression (MASS::rlm) can fail to
# converge; IRMI then feeds the diverging values into the next iteration and
# imputes impossible values (e.g. skinfold thickness of -580,692 to 494,227 mm
# in replication 26, O0, 45% missingness). Modes:
#   "robust"    : V1 behaviour (robust = TRUE, no check)
#   "nonrobust" : robust = FALSE for every dataset
#   "fallback"  : robust = TRUE; if any imputed value is a GROSS value
#                 (beyond the observed range of that variable, in that
#                 dataset, by more than one range width), rerun that dataset
#                 with robust = FALSE and record IRMI_Fallback = 1
#                 (recommended)
# Why this trigger: in a check of 24 datasets (reps 1-3; O0, O2; 15-60%
# missingness) robust IRMI produced gross values in 13; non-robust IRMI in
# none. rlm's "failed to converge" warning missed 7 of those 13, so it is
# recorded but not used as the trigger. The clinical plausible_bounds
# below are NOT the trigger either: non-robust IRMI routinely imputes a few
# slightly negative insulin values, which are implausible but not a
# divergence, and these are reported in the ImputationPlausibility table.
# ------------------------------------------------------------
irmi_mode <- "fallback"
gross_range_multiple <- 1   # gross = outside [min - k*range, max + k*range]

# Physiologically plausible limits for IMPUTED cells only. They are wide
# enough to contain every contaminated value the design creates (mean + 5 SD)
# and are used for REPORTING only (ImputationPlausibility table); they never
# alter values.
plausible_bounds <- list(
  Glucose       = c(20, 600),    # mg/dL
  BloodPressure = c(20, 200),    # mm Hg (diastolic)
  SkinThickness = c(2, 100),     # mm
  Insulin       = c(2, 1500),    # uU/mL
  BMI           = c(10, 80)      # kg/m2
)

# Super Learner and clinical settings

decision_thresholds <- seq(.10, .50, by = .05)
prob_eps <- 1e-15




# ============================================================
# MODULE 1: DATA PREPARATION
# ============================================================

# Confirm that the original Pima dataset is available
if (!file.exists("diabetes.csv"))
  stop("File 'diabetes.csv' was not found in the current working directory.")

# Import the original Pima dataset
pima_raw <- read.csv("diabetes.csv", stringsAsFactors = FALSE)

# Validate raw dimensions before processing
stopifnot(nrow(pima_raw) == 768, ncol(pima_raw) == 9)

# Standardize variable names
names(pima_raw) <- c(
  "Pregnancies",
  "Glucose",
  "BloodPressure",
  "SkinThickness",
  "Insulin",
  "BMI",
  "DiabetesPedigree",
  "Age",
  "Diabetes"
)

# ------------------------------------------------------------
# Define variable roles used throughout the simulation
# ------------------------------------------------------------

predictor_vars <- c(
  "Pregnancies",
  "Glucose",
  "BloodPressure",
  "SkinThickness",
  "Insulin",
  "BMI",
  "DiabetesPedigree",
  "Age"
)

clinical_vars <- c("Glucose", "BloodPressure", "SkinThickness", "Insulin", "BMI")

missing_vars <- clinical_vars
contam_vars <- clinical_vars

always_observed <- c("Pregnancies", "DiabetesPedigree", "Age")

mar_drivers <- c("Age", "Pregnancies")

outcome_var <- "Diabetes"

# ------------------------------------------------------------
# Validate variable structure
# ------------------------------------------------------------

stopifnot(all(c(predictor_vars, outcome_var) %in% names(pima_raw)),
          all(vapply(pima_raw[c(predictor_vars, outcome_var)], is.numeric, logical(1))),
          all(pima_raw$Diabetes %in% c(0, 1)))

# ------------------------------------------------------------
# Record physiologically implausible zero counts
# ------------------------------------------------------------

zero_counts <- sapply(pima_raw[clinical_vars], function(x)
  sum(x == 0, na.rm = TRUE))

expected_zero_counts <- c(
  Glucose = 5,
  BloodPressure = 35,
  SkinThickness = 227,
  Insulin = 374,
  BMI = 11
)

stopifnot(identical(as.integer(zero_counts), as.integer(expected_zero_counts)))

# ------------------------------------------------------------
# Recode physiologically implausible zeros as missing
# ------------------------------------------------------------

pima_raw[clinical_vars] <- lapply(pima_raw[clinical_vars], function(x)
  replace(x, x == 0, NA))

# Pregnancies = 0 is valid and must remain unchanged
stopifnot(any(pima_raw$Pregnancies == 0))

# ------------------------------------------------------------
# Construct complete-case empirical source population
# ------------------------------------------------------------

pima_complete <- pima_raw[complete.cases(pima_raw), ]
rownames(pima_complete) <- NULL

# ------------------------------------------------------------
# Final Module 1 validation
# ------------------------------------------------------------

stopifnot(
  dim(pima_raw)[1] == 768,
  dim(pima_raw)[2] == 9,
  dim(pima_complete)[1] == 392,
  dim(pima_complete)[2] == 9,
  sum(is.na(pima_complete)) == 0,
  sum(duplicated(pima_complete)) == 0,
  all(pima_complete$Diabetes %in% c(0, 1)),
  identical(names(pima_complete), c(predictor_vars, outcome_var))
)





# ============================================================
# MODULE 2: SYNTHETIC DATA GENERATION
# ============================================================

# Prepare empirical source data; synthpop treats the outcome as categorical
pima_source <- pima_complete
pima_source$Diabetes <- factor(pima_source$Diabetes,
                               levels = c(0, 1),
                               labels = c("No", "Yes"))

# Generate one fresh synthetic dataset per Monte Carlo replication
generate_synthetic <- function(original_data, sample_size = 2000, seed) {
  stopifnot(
    is.data.frame(original_data),
    nrow(original_data) > 0,
    ncol(original_data) == 9,
    sample_size > 0,
    length(seed) == 1,
    identical(names(original_data), c(predictor_vars, outcome_var)),
    is.factor(original_data$Diabetes),
    identical(levels(original_data$Diabetes), c("No", "Yes")),
    sum(is.na(original_data)) == 0
  )
  
  syn_obj <- synthpop::syn(
    data = original_data,
    method = "cart",
    m = 1,
    k = sample_size,
    seed = seed,
    print.flag = FALSE
  )
  
  dat <- syn_obj$syn
  dat$Diabetes <- as.integer(dat$Diabetes == "Yes")
  rownames(dat) <- NULL
  
  stopifnot(
    nrow(dat) == sample_size,
    ncol(dat) == ncol(original_data),
    identical(names(dat), names(original_data)),
    sum(is.na(dat)) == 0,
    all(dat$Diabetes %in% c(0, 1)),
    all(vapply(dat[predictor_vars], is.numeric, logical(1)))
  )
  
  dat
}





# ============================================================
# MODULE 3: STRATIFIED DEVELOPMENT/DEPLOYMENT SPLIT
# ============================================================

# Create one fixed stratified split per Monte Carlo replication
split_data <- function(data, p = 0.80, seed) {
  stopifnot(is.data.frame(data),
            all(data$Diabetes %in% c(0, 1)),
            p > 0,
            p < 1,
            length(seed) == 1)
  
  set.seed(seed)
  n_dev <- round(nrow(data) * p)
  classes <- sort(unique(data$Diabetes))
  class_n <- table(factor(data$Diabetes, levels = classes))
  
  # Allocate development observations proportionally across outcome classes
  raw_alloc <- n_dev * class_n / sum(class_n)
  alloc <- floor(raw_alloc)
  remainder <- n_dev - sum(alloc)
  
  if (remainder > 0) {
    add_to <- order(raw_alloc - alloc, decreasing = TRUE)[seq_len(remainder)]
    alloc[add_to] <- alloc[add_to] + 1
  }
  
  # Sample development observations within each outcome class
  dev_index <- unlist(lapply(seq_along(classes), function(i) {
    idx <- which(data$Diabetes == classes[i])
    sample(idx, size = alloc[i], replace = FALSE)
  }))
  
  dep_index <- setdiff(seq_len(nrow(data)), dev_index)
  development <- data[dev_index, , drop = FALSE]
  deployment <- data[dep_index, , drop = FALSE]
  rownames(development) <- rownames(deployment) <- NULL
  
  stopifnot(
    nrow(development) == n_dev,
    nrow(deployment) == nrow(data) - n_dev,
    length(intersect(dev_index, dep_index)) == 0,
    length(union(dev_index, dep_index)) == nrow(data),
    sum(is.na(development)) == 0,
    sum(is.na(deployment)) == 0
  )
  
  list(
    development = development,
    deployment = deployment,
    development_index = dev_index,
    deployment_index = dep_index
  )
}





# ============================================================
# MODULE 4: OUTLIER CONTAMINATION
# ============================================================

# Generate clean, gross-outlier and disguised-zero contamination conditions
create_contamination <- function(data, seed) {
  stopifnot(
    is.data.frame(data),
    sum(is.na(data)) == 0,
    all(contam_vars %in% names(data)),
    length(seed) == 1
  )
  
  set.seed(seed)
  n <- nrow(data)
  n5 <- round(0.05 * n)
  n10 <- round(0.10 * n)
  
  # O1 is nested within O2; O3 is generated independently
  rows10 <- sample(seq_len(n), n10, replace = FALSE)
  rows5 <- rows10[seq_len(n5)]
  rows_zero <- sample(seq_len(n), n5, replace = FALSE)
  
  # One contaminated variable per selected patient
  vars10 <- sample(contam_vars, n10, replace = TRUE)
  vars_zero <- sample(contam_vars, n5, replace = TRUE)
  
  # Gross-outlier magnitude
  k <- runif(n10, 3, 5)
  
  O0 <- data
  O1 <- data
  O2 <- data
  O3 <- data
  
  # O1: 5% gross contamination; O2: 10% gross contamination
  # Gross contamination is generated 3–5 SD above the clean mean
  for (i in seq_len(n10)) {
    v <- vars10[i]
    value <- mean(data[[v]]) + k[i] * sd(data[[v]])
    O2[rows10[i], v] <- value
    if (i <= n5)
      O1[rows10[i], v] <- value
  }
  
  # O3: 5% disguised zeros retained as observed values
  for (i in seq_len(n5))
    O3[rows_zero[i], vars_zero[i]] <- 0
  
  stopifnot(
    identical(O0, data),
    all(rows5 %in% rows10),
    nrow(O1) == n,
    nrow(O2) == n,
    nrow(O3) == n,
    sum(is.na(O1)) == 0,
    sum(is.na(O2)) == 0,
    sum(is.na(O3)) == 0,
    identical(O1$Diabetes, data$Diabetes),
    identical(O2$Diabetes, data$Diabetes),
    identical(O3$Diabetes, data$Diabetes)
  )
  
  list(
    O0 = O0,
    O1 = O1,
    O2 = O2,
    O3 = O3,
    rows_O1 = rows5,
    rows_O2 = rows10,
    rows_O3 = rows_zero,
    vars_O1 = vars10[seq_len(n5)],
    vars_O2 = vars10,
    vars_O3 = vars_zero
  )
}





# ============================================================
# MODULE 5: CALIBRATED NESTED MAR MISSINGNESS
# ============================================================

# Logistic function
expit <- function(x)
  1 / (1 + exp(-x))

# Find intercept that gives the required expected missingness rate
solve_intercept <- function(target, z_age, z_preg, beta = log(2)) {
  f <- function(alpha)
    mean(expit(alpha + beta * z_age + beta * z_preg)) - target
  uniroot(f, interval = c(-30, 30))$root
}

# Generate nested MAR datasets for one complete dataset
generate_mar <- function(data,
                         rates = missing_rates,
                         seed,
                         beta = log(2)) {
  stopifnot(
    is.data.frame(data),
    sum(is.na(data)) == 0,
    all(missing_vars %in% names(data)),
    all(mar_drivers %in% names(data)),
    all(rates > 0 & rates < 1),
    length(seed) == 1
  )
  
  set.seed(seed)
  z_age <- as.numeric(scale(data$Age))
  z_preg <- as.numeric(scale(data$Pregnancies))
  
  # One patient-variable uniform draw reused across all missingness levels
  U <- matrix(
    runif(nrow(data) * length(missing_vars)),
    nrow = nrow(data),
    ncol = length(missing_vars),
    dimnames = list(NULL, missing_vars)
  )
  
  mar_data <- vector("list", length(rates))
  names(mar_data) <- paste0("M", as.integer(round(rates * 100)))
  
  for (r in seq_along(rates)) {
    target <- rates[r]
    dat <- data
    alpha <- solve_intercept(target, z_age, z_preg, beta)
    prob <- expit(alpha + beta * z_age + beta * z_preg)
    
    for (v in missing_vars)
      dat[[v]][U[, v] < prob] <- NA
    mar_data[[r]] <- dat
  }
  
  stopifnot(all(sapply(mar_data, function(dat)
    sum(is.na(
      dat[c(always_observed, outcome_var)]
    )) == 0)))
  
  mar_data
}

# Generate identical MAR masks across contamination conditions
generate_all_mar <- function(contam_data,
                             base_seed,
                             rates = missing_rates,
                             beta = log(2)) {
  out <- lapply(contam_levels, function(o)
    generate_mar(
      contam_data[[o]],
      rates = rates,
      seed = base_seed,
      beta = beta
    ))
  names(out) <- contam_levels
  out
}







# ============================================================
# MODULE 6: DEVELOPMENT IMPUTATION
# ============================================================

# ------------------------------------------------------------
# Median
# ------------------------------------------------------------

median_impute <- function(data, vars = missing_vars) {
  original <- data
  medians <- sapply(data[vars], function(x)
    median(x, na.rm = TRUE))
  dat <- data
  
  for (v in vars)
    dat[[v]][is.na(dat[[v]])] <- medians[v]
  
  list(data = dat, medians = medians)
}

# ------------------------------------------------------------
# NNS
# ------------------------------------------------------------

nns_impute <- function(data,
                       vars = missing_vars,
                       maxiter = 10,
                       tol = 0.01) {
  original <- data
  dat <- data
  
  # Initial median fill
  for (v in vars)
    dat[[v]][is.na(dat[[v]])] <- median(dat[[v]], na.rm = TRUE)
  
  for (iter in seq_len(maxiter)) {
    old <- dat[vars]
    
    for (v in vars) {
      miss <- is.na(original[[v]])
      if (!any(miss))
        next
      
      xvars <- setdiff(predictor_vars, v)
      X_obs <- dat[!miss, xvars, drop = FALSE]
      y_obs <- original[[v]][!miss]
      X_mis <- dat[miss, xvars, drop = FALSE]
      
      fit <- NNS::NNS.reg(
        x = as.matrix(X_obs),
        y = y_obs,
        point.est = as.matrix(X_mis),
        n.best = 1,
        ncores = 1,
        plot = FALSE,
        residual.plot = FALSE,
        point.only = TRUE
      )
      
      dat[[v]][miss] <- as.numeric(fit$Point.est)
    }
    
    change <- mean(sapply(vars, function(v) {
      miss <- is.na(original[[v]])
      if (!any(miss))
        return(0)
      mean(abs(dat[[v]][miss] - old[[v]][miss]) /
             (abs(old[[v]][miss]) + 1e-8))
    }))
    
    if (change < tol)
      break
  }
  
  list(
    data = dat,
    iterations = iter,
    change = change,
    converged = change < tol
  )
}

# ------------------------------------------------------------
# Hot-Deck
# ------------------------------------------------------------

hotdeck_impute <- function(data,
                           seed,
                           vars = missing_vars,
                           ord_vars = c("Age", "Pregnancies")) {
  set.seed(seed)
  original <- data
  X <- data[predictor_vars]
  
  fit <- VIM::hotdeck(
    data = X,
    variable = vars,
    ord_var = ord_vars,
    impNA = TRUE,
    imp_var = FALSE
  )
  
  dat <- as.data.frame(fit)
  dat$Diabetes <- original$Diabetes
  dat <- dat[names(original)]
  
  list(data = dat)
}

# ------------------------------------------------------------
# missForest
# ------------------------------------------------------------

missforest_impute <- function(data,
                              seed,
                              ntree = 100,
                              maxiter = 10) {
  set.seed(seed)
  original <- data
  X <- data[predictor_vars]
  
  fit <- missForest::missForest(
    xmis = X,
    ntree = ntree,
    maxiter = maxiter,
    verbose = FALSE
  )
  
  dat <- as.data.frame(fit$ximp)
  dat$Diabetes <- original$Diabetes
  dat <- dat[names(original)]
  
  list(data = dat, OOBerror = fit$OOBerror)
}

# ------------------------------------------------------------
# IRMI
# ------------------------------------------------------------

# V2: count GROSS imputed values: beyond the observed range of the variable
# in the same dataset by more than k range widths (the IRMI fallback trigger)
count_gross <- function(incomplete, imputed, vars = missing_vars,
                        k = gross_range_multiple) {
  sum(vapply(vars, function(v) {
    miss <- is.na(incomplete[[v]])
    if (!any(miss)) return(0)
    obs <- incomplete[[v]][!miss]
    w <- diff(range(obs))
    x <- imputed[[v]][miss]
    sum(!is.finite(x) | x < min(obs) - k * w | x > max(obs) + k * w)
  }, numeric(1)))
}

irmi_impute <- function(data, seed, maxit = 10, mode = irmi_mode) {
  stopifnot(mode %in% c("robust", "nonrobust", "fallback"))
  original <- data
  X <- data[predictor_vars]

  run_irmi <- function(robust) {
    set.seed(seed)
    rlm_warnings <- 0L
    fit <- withCallingHandlers(
      VIM::irmi(
        x = X,
        maxit = maxit,
        robust = robust,
        force = TRUE,
        imp_var = FALSE,
        trace = FALSE
      ),
      warning = function(w) {
        if (grepl("failed to converge", conditionMessage(w)))
          rlm_warnings <<- rlm_warnings + 1L
        # Other warnings (e.g. VIM's deprecation notice) still reach
        # run_condition_safe's log
      }
    )
    list(data = as.data.frame(fit), rlm_nonconverged = rlm_warnings)
  }

  first <- run_irmi(robust = mode != "nonrobust")
  n_bad_robust <- count_gross(original, first$data)
  fallback <- mode == "fallback" && n_bad_robust > 0
  final <- if (fallback) run_irmi(robust = FALSE) else first

  dat <- final$data
  dat$Diabetes <- original$Diabetes
  dat <- dat[names(original)]

  list(
    data = dat,
    IRMI_Mode = mode,
    IRMI_Fallback = as.integer(fallback),
    IRMI_Gross_Before_Fallback = n_bad_robust,
    IRMI_Gross_After = count_gross(original, final$data),
    IRMI_RLM_NonConverged = first$rlm_nonconverged
  )
}

# ------------------------------------------------------------
# EM-PCA
# ------------------------------------------------------------

# V2: restored. Component number chosen by GCV (see empca_settings).
# Non-convergence is recorded, not hidden; an error is allowed to propagate
# so that run_condition_safe logs the condition as a tolerated EMPCA failure.
em_pca_impute <- function(data, seed, settings = empca_settings) {
  set.seed(seed)
  original <- data
  X <- data[predictor_vars]
  nonconverged <- 0L

  ncp_fit <- missMDA::estim_ncpPCA(
    X,
    ncp.min = settings$ncp.min,
    ncp.max = settings$ncp.max,
    method = settings$method,
    scale = settings$scale,
    method.cv = settings$method.cv,
    verbose = FALSE
  )
  ncp <- ncp_fit$ncp

  fit <- withCallingHandlers(
    missMDA::imputePCA(
      X,
      ncp = ncp,
      scale = settings$scale,
      method = settings$method,
      maxiter = settings$maxiter,
      seed = seed
    ),
    warning = function(w) {
      if (grepl("Stopped after", conditionMessage(w))) {
        nonconverged <<- 1L
        invokeRestart("muffleWarning")
      }
    }
  )

  dat <- as.data.frame(fit$completeObs)
  if (anyNA(dat) || any(!is.finite(as.matrix(dat))))
    stop("EM-PCA returned non-finite imputations.")
  dat$Diabetes <- original$Diabetes
  dat <- dat[names(original)]

  list(data = dat, EMPCA_ncp = ncp, EMPCA_NonConverged = nonconverged)
}

# ------------------------------------------------------------
# NPCoImp
# ------------------------------------------------------------

npcoimp_impute <- function(data, seed) {
  set.seed(seed)
  original <- data
  X <- as.matrix(data[predictor_vars])
  
  fit <- CoImp::NPCoImp(
    X,
    Psi = seq(0.05, 0.45, by = 0.05),
    smoothing = "beta",
    high = TRUE,
    K = 7,
    method = "gower"
  )
  
  dat <- as.data.frame(fit@Imputed.matrix)
  dat$Diabetes <- original$Diabetes
  dat <- dat[names(original)]
  
  list(
    data = dat,
    selected_alpha = fit@Selected.alpha,
    numFlat = fit@numFlat
  )
}

# ------------------------------------------------------------
# Unified development imputation interface
# ------------------------------------------------------------

impute_development <- function(data, method, seed) {
  stopifnot(
    is.data.frame(data),
    method %in% imputation_methods,
    all(predictor_vars %in% names(data)),
    all(data$Diabetes %in% c(0, 1))
  )
  
  if (any(vapply(data[missing_vars], function(x)
    all(is.na(x)), logical(1))))
    stop("At least one imputation variable is completely missing.")
  
  result <- switch(
    method,
    "Median"     = median_impute(data),
    "NNS"        = nns_impute(data, maxiter = 10, tol = 0.01),
    "HotDeck"    = hotdeck_impute(data, seed = seed),
    "missForest" = missforest_impute(data, seed = seed, ntree = 100, maxiter = 10),
    "IRMI"       = irmi_impute(data, seed = seed, maxit = 10),
    "EMPCA"      = em_pca_impute(data, seed = seed),
    "NPCoImp"    = npcoimp_impute(data, seed = seed)
  )

  completed <- result$data
  
  # Restore every originally observed predictor value exactly
  for (v in predictor_vars) {
    observed <- !is.na(data[[v]])
    completed[[v]][observed] <- data[[v]][observed]
  }
  
  completed$Diabetes <- data$Diabetes
  completed <- completed[names(data)]
  rownames(completed) <- NULL
  result$data <- completed
  
  stopifnot(
    nrow(completed) == nrow(data),
    ncol(completed) == ncol(data),
    sum(is.na(completed[predictor_vars])) == 0,
    identical(completed$Diabetes, data$Diabetes)
  )
  
  for (v in predictor_vars) {
    observed <- !is.na(data[[v]])
    stopifnot(all(completed[[v]][observed] == data[[v]][observed]))
  }
  
  result
}






# ============================================================
# MODULE 7: DEPLOYMENT IMPUTATION
# ============================================================

batch_methods <- c("NNS", "missForest", "IRMI", "NPCoImp", "EMPCA")

# ------------------------------------------------------------
# Median: development-derived parameters
# ------------------------------------------------------------

median_impute_deployment <- function(development_data, deployment_data, vars = missing_vars) {
  original_dep <- deployment_data
  dev_medians <- sapply(development_data[vars], function(x)
    median(x, na.rm = TRUE))
  dat <- deployment_data
  
  for (v in vars)
    dat[[v]][is.na(dat[[v]])] <- dev_medians[v]
  
  stopifnot(sum(is.na(dat[predictor_vars])) == 0,
            identical(dat$Diabetes, original_dep$Diabetes))
  
  list(data = dat, development_medians = dev_medians)
}

# ------------------------------------------------------------
# Hot-Deck: development-only donors
# ------------------------------------------------------------

hotdeck_impute_deployment <- function(development_data,
                                      deployment_data,
                                      seed,
                                      vars = missing_vars,
                                      ord_vars = c("Age", "Pregnancies")) {
  set.seed(seed)
  original_dep <- deployment_data
  dev <- development_data[predictor_vars]
  dep <- deployment_data[predictor_vars]
  
  dev$.source <- "development"
  dep$.source <- "deployment"
  dev$.row_id <- seq_len(nrow(dev))
  dep$.row_id <- seq_len(nrow(dep))
  
  combined <- rbind(dev, dep)
  combined <- combined[do.call(order, combined[ord_vars]), ]
  rownames(combined) <- NULL
  
  for (v in vars) {
    recipients <- which(combined$.source == "deployment" &
                          is.na(combined[[v]]))
    donors <- combined$.source == "development" &
      !is.na(combined[[v]])
    
    if (length(recipients) > 0 && !any(donors))
      stop("No eligible development donors available for variable: ", v)
    
    for (r in recipients) {
      donor_positions <- which(donors)
      if (!length(donor_positions))
        stop("No eligible development donor found for variable: ", v)
      
      donor <- donor_positions[which.min(abs(donor_positions - r))]
      combined[[v]][r] <- combined[[v]][donor]
    }
  }
  
  dat <- combined[combined$.source == "deployment", ]
  dat <- dat[order(dat$.row_id), predictor_vars, drop = FALSE]
  dat$Diabetes <- original_dep$Diabetes
  dat <- dat[names(original_dep)]
  rownames(dat) <- NULL
  
  stopifnot(
    nrow(dat) == nrow(original_dep),
    sum(is.na(dat[predictor_vars])) == 0,
    identical(dat$Diabetes, original_dep$Diabetes)
  )
  
  list(data = dat)
}

# ------------------------------------------------------------
# Outcome-blind batch deployment imputation
# ------------------------------------------------------------

impute_batch_deployment <- function(development_data,
                                    deployment_data,
                                    method,
                                    seed) {
  stopifnot(method %in% batch_methods)
  
  original_dep <- deployment_data
  n_dev <- nrow(development_data)
  n_dep <- nrow(deployment_data)
  
  combined <- rbind(development_data[predictor_vars], deployment_data[predictor_vars])
  combined$Diabetes <- 0L
  
  result <- switch(
    method,
    "NNS"        = nns_impute(combined, maxiter = 10, tol = 0.01),
    "missForest" = missforest_impute(
      combined,
      seed = seed,
      ntree = 100,
      maxiter = 10
    ),
    "IRMI"       = irmi_impute(combined, seed = seed, maxit = 10),
    "EMPCA"      = em_pca_impute(combined, seed = seed),
    "NPCoImp"    = npcoimp_impute(combined, seed = seed)
  )
  
  dat <- result$data[(n_dev + 1):(n_dev + n_dep), predictor_vars, drop = FALSE]
  dat$Diabetes <- original_dep$Diabetes
  dat <- dat[names(original_dep)]
  rownames(dat) <- NULL
  
  stopifnot(
    nrow(dat) == n_dep,
    sum(is.na(dat[predictor_vars])) == 0,
    identical(dat$Diabetes, original_dep$Diabetes)
  )
  
  list(data = dat, diagnostics = result[setdiff(names(result), "data")])
}

# ------------------------------------------------------------
# Unified deployment imputation interface
# ------------------------------------------------------------

impute_deployment <- function(development_data,
                              deployment_D0,
                              deployment_D1,
                              deployment_D2,
                              method,
                              seed) {
  stopifnot(method %in% imputation_methods)
  
  D0 <- deployment_D0
  stopifnot(sum(is.na(D0[predictor_vars])) == 0, identical(D0, deployment_D0))
  
  same_D1_D2 <- identical(deployment_D1, deployment_D2)
  
  if (method == "Median") {
    fit_D1 <- median_impute_deployment(development_data, deployment_D1)
    fit_D2 <- if (same_D1_D2)
      fit_D1
    else
      median_impute_deployment(development_data, deployment_D2)
    
  } else if (method == "HotDeck") {
    fit_D1 <- hotdeck_impute_deployment(development_data, deployment_D1, seed = seed)
    fit_D2 <- if (same_D1_D2)
      fit_D1
    else
      hotdeck_impute_deployment(development_data, deployment_D2, seed = seed + 1)
    
  } else {
    fit_D1 <- impute_batch_deployment(development_data,
                                      deployment_D1,
                                      method = method,
                                      seed = seed)
    fit_D2 <- if (same_D1_D2)
      fit_D1
    else
      impute_batch_deployment(development_data,
                              deployment_D2,
                              method = method,
                              seed = seed + 1)
  }
  
  D1 <- fit_D1$data
  D2 <- fit_D2$data
  
  stopifnot(
    sum(is.na(D1[predictor_vars])) == 0,
    sum(is.na(D2[predictor_vars])) == 0,
    identical(D1$Diabetes, deployment_D1$Diabetes),
    identical(D2$Diabetes, deployment_D2$Diabetes)
  )
  
  if (same_D1_D2)
    stopifnot(identical(D1[predictor_vars], D2[predictor_vars]))
  
  list(
    D0 = D0,
    D1 = D1,
    D2 = D2,
    diagnostics = list(D1 = fit_D1[setdiff(names(fit_D1), "data")], D2 = fit_D2[setdiff(names(fit_D2), "data")])
  )
}







# ============================================================
# MODULE 8: SUPER LEARNER CONFIGURATION AND FITTING
# ============================================================

sl_library <- c("SL.mean",
                "SL.glm",
                "SL.glmnet",
                "SL.earth",
                "SL.ranger",
                "SL.xgboost",
                "SL.ksvm")

# Use authentic wrappers while enforcing single-core execution
sl_env <- new.env(parent = asNamespace("SuperLearner"))

sl_env$SL.ranger <- function(Y,
                             X,
                             newX,
                             family,
                             obsWeights,
                             id = NULL,
                             verbose = TRUE,
                             ...)
  SuperLearner::SL.ranger(
    Y = Y,
    X = X,
    newX = newX,
    family = family,
    obsWeights = obsWeights,
    num.threads = 1,
    verbose = FALSE,
    ...
  )

# XGBoost wrapper compatible with current XGBoost classification interface
sl_env$SL.xgboost <- function(Y,
                              X,
                              newX,
                              family,
                              obsWeights,
                              id = NULL,
                              verbose = TRUE,
                              ...) {
  stopifnot(family$family == "binomial", all(Y %in% c(0, 1)))
  
  X <- as.data.frame(X)
  newX <- as.data.frame(newX)
  Y_factor <- factor(Y, levels = c(0, 1), labels = c("No", "Yes"))
  
  fit <- xgboost::xgboost(
    x = X,
    y = Y_factor,
    weights = obsWeights,
    objective = "binary:logistic",
    nrounds = 1000,
    max_depth = 4,
    learning_rate = 0.1,
    min_child_weight = 10,
    eval_metric = "logloss",
    verbosity = 0,
    nthreads = 1
  )
  
  pred <- as.numeric(predict(fit, newdata = newX))
  fit_object <- list(object = fit)
  class(fit_object) <- "SL.xgboost"
  
  list(pred = pred, fit = fit_object)
}

# Generate one common set of stratified CV folds per replication
make_sl_folds <- function(Y, seed, V = 10) {
  stopifnot(all(Y %in% c(0, 1)), V >= 2, V < length(Y), length(seed) == 1)
  set.seed(seed)
  
  control <- SuperLearner::SuperLearner.CV.control(V = V,
                                                   stratifyCV = TRUE,
                                                   shuffle = TRUE)
  
  folds <- SuperLearner::CVFolds(
    N = length(Y),
    id = NULL,
    Y = Y,
    cvControl = control
  )
  
  stopifnot(length(folds) == V,
            length(unlist(folds)) == length(Y),
            length(unique(unlist(folds))) == length(Y))
  
  folds
}

# Fit Super Learner using fixed common CV folds
fit_superlearner <- function(data, validRows, seed) {
  stopifnot(
    is.data.frame(data),
    sum(is.na(data[predictor_vars])) == 0,
    all(data$Diabetes %in% c(0, 1)),
    length(validRows) >= 2
  )
  
  set.seed(seed)
  Y <- as.numeric(data$Diabetes)
  X <- data[predictor_vars]
  
  fit <- SuperLearner::SuperLearner(
    Y = Y,
    X = X,
    family = binomial(),
    SL.library = sl_library,
    method = "method.NNloglik",
    verbose = FALSE,
    control = SuperLearner::SuperLearner.control(saveFitLibrary = TRUE),
    cvControl = SuperLearner::SuperLearner.CV.control(
      V = length(validRows),
      stratifyCV = TRUE,
      shuffle = TRUE,
      validRows = validRows
    ),
    env = sl_env
  )
  
  stopifnot(
    !any(fit$errorsInCVLibrary),
    !any(fit$errorsInLibrary),
    nrow(fit$Z) == nrow(data),
    ncol(fit$Z) == length(sl_library),
    length(fit$coef) == length(sl_library),
    all(is.finite(fit$coef)),
    all(fit$coef >= -1e-12),
    abs(sum(fit$coef) - 1) < 1e-8
  )
  
  fit
}





# ============================================================
# MODULE 9: PREDICTIVE PERFORMANCE AND DEVELOPMENT ORACLE
# ============================================================

# Restrict probabilities away from exactly 0 and 1
clip_prob <- function(p, eps = prob_eps)
  pmin(pmax(as.numeric(p), eps), 1 - eps)

# Binary log-loss
logloss <- function(Y, pred, eps = prob_eps) {
  pred <- clip_prob(pred, eps)
  - mean(Y * log(pred) + (1 - Y) * log(1 - pred))
}

# Calculate discrimination, accuracy and calibration metrics
binary_metrics <- function(Y, pred, eps = prob_eps) {
  pred <- clip_prob(pred, eps)
  lp <- qlogis(pred)
  
  auc <- as.numeric(pROC::auc(pROC::roc(Y, pred, quiet = TRUE)))
  brier <- mean((Y - pred)^2)
  brier_null <- mean((Y - mean(Y))^2)
  scaled_brier <- 1 - brier / brier_null
  ll <- logloss(Y, pred, eps)
  
  citl_fit <- suppressWarnings(glm(Y ~ 1, offset = lp, family = binomial()))
  slope_fit <- suppressWarnings(glm(Y ~ lp, family = binomial()))
  citl <- unname(coef(citl_fit)[1])
  slope <- unname(coef(slope_fit)["lp"])
  
  c(
    AUC = auc,
    Brier = brier,
    Scaled_Brier = scaled_brier,
    CITL = citl,
    Calibration_Slope = slope,
    LogLoss = ll
  )
}

# Evaluate Super Learner and all candidate learners
evaluate_prediction_set <- function(Y, sl_pred, library_pred) {
  sl_metrics <- binary_metrics(Y, sl_pred)
  candidate_metrics <- t(sapply(seq_len(ncol(library_pred)), function(j)
    binary_metrics(Y, library_pred[, j])))
  rownames(candidate_metrics) <- colnames(library_pred)
  
  rbind(SuperLearner = sl_metrics, candidate_metrics)
}

# Reconstruct cross-validated SL prediction and determine development oracle
development_oracle <- function(fit, Y) {
  Z <- fit$Z
  learner_names <- fit$libraryNames
  colnames(Z) <- learner_names
  
  coef <- fit$coef
  names(coef) <- learner_names
  active <- coef > 0
  if (!any(active))
    stop("All Super Learner weights are zero.")
  
  Z_logit <- SuperLearner::trimLogit(Z[, active, drop = FALSE], trim = fit$control$trimLogit)
  
  sl_cv_pred <- as.numeric(plogis(Z_logit %*% coef[active]))
  
  # Oracle uses the study's stabilized log-loss consistently
  candidate_loss <- sapply(seq_len(ncol(Z)), function(j)
    logloss(Y, Z[, j]))
  names(candidate_loss) <- learner_names
  
  package_cv_risk <- setNames(as.numeric(fit$cvRisk), learner_names)
  cv_risk_difference <- candidate_loss - package_cv_risk
  
  sl_loss <- logloss(Y, sl_cv_pred)
  oracle_index <- which.min(candidate_loss)
  oracle_name <- learner_names[oracle_index]
  oracle_loss <- candidate_loss[oracle_index]
  oracle_gap <- sl_loss - oracle_loss
  
  stopifnot(
    length(sl_cv_pred) == length(Y),
    all(sl_cv_pred > 0 & sl_cv_pred < 1),
    all(is.finite(candidate_loss)),
    length(package_cv_risk) == length(candidate_loss)
  )
  
  list(
    sl_cv_pred = sl_cv_pred,
    sl_logloss = sl_loss,
    candidate_logloss = candidate_loss,
    package_cv_risk = package_cv_risk,
    cv_risk_difference = cv_risk_difference,
    oracle = oracle_name,
    oracle_logloss = oracle_loss,
    oracle_gap = oracle_gap,
    weights = coef
  )
}

# Evaluate development performance using out-of-fold predictions
evaluate_development <- function(fit, Y) {
  dev_oracle <- development_oracle(fit, Y)
  Z <- fit$Z
  colnames(Z) <- fit$libraryNames
  
  metrics <- evaluate_prediction_set(Y, dev_oracle$sl_cv_pred, Z)
  
  stopifnot(abs(metrics["SuperLearner", "LogLoss"] -
                  dev_oracle$sl_logloss) < 1e-8, max(abs(
                    metrics[fit$libraryNames, "LogLoss"] -
                      dev_oracle$candidate_logloss
                  )) < 1e-8)
  
  list(metrics = metrics, oracle = dev_oracle)
}






# ============================================================
# MODULE 10: DEPLOYMENT PREDICTION, ORACLE AND PERFORMANCE LOSS
# ============================================================

# Evaluate fixed development-fitted models on one deployment dataset
evaluate_deployment_oracle <- function(fit, deployment_data, development_oracle) {
  stopifnot(
    is.data.frame(deployment_data),
    sum(is.na(deployment_data[predictor_vars])) == 0,
    all(deployment_data$Diabetes %in% c(0, 1))
  )
  
  X <- deployment_data[predictor_vars]
  Y <- deployment_data$Diabetes
  
  # No model refitting occurs at deployment
  pred <- predict(fit, newdata = X, onlySL = FALSE)
  sl_pred <- as.numeric(pred$pred)
  library_pred <- pred$library.predict
  learner_names <- fit$libraryNames
  colnames(library_pred) <- learner_names
  
  stopifnot(
    length(sl_pred) == nrow(deployment_data),
    nrow(library_pred) == nrow(deployment_data),
    ncol(library_pred) == length(learner_names),
    !anyNA(sl_pred),
    !anyNA(library_pred),
    all(sl_pred >= 0 & sl_pred <= 1),
    all(library_pred >= 0 & library_pred <= 1)
  )
  
  # Deployment log-loss and discrete oracle
  sl_loss <- logloss(Y, sl_pred)
  candidate_loss <- sapply(seq_along(learner_names), function(j)
    logloss(Y, library_pred[, j]))
  names(candidate_loss) <- learner_names
  
  oracle_index <- which.min(candidate_loss)
  oracle_name <- learner_names[oracle_index]
  oracle_loss <- candidate_loss[oracle_index]
  oracle_gap <- sl_loss - oracle_loss
  oracle_transfer <- as.integer(development_oracle == oracle_name)
  
  list(
    sl_pred = sl_pred,
    library_pred = library_pred,
    sl_logloss = sl_loss,
    candidate_logloss = candidate_loss,
    oracle = oracle_name,
    oracle_logloss = oracle_loss,
    oracle_gap = oracle_gap,
    oracle_transfer = oracle_transfer
  )
}

# Quantify deployment deterioration relative to complete deployment D0
deployment_loss <- function(metric_results) {
  stopifnot(all(c("D0", "D1", "D2") %in% names(metric_results)))
  D0 <- metric_results$D0["SuperLearner", ]
  
  out <- do.call(rbind, lapply(c("D1", "D2"), function(d) {
    x <- metric_results[[d]]["SuperLearner", ]
    
    data.frame(
      Scenario = d,
      AUC_Loss = D0["AUC"] - x["AUC"],
      Brier_Increase = x["Brier"] - D0["Brier"],
      Scaled_Brier_Loss = D0["Scaled_Brier"] - x["Scaled_Brier"],
      LogLoss_Increase = x["LogLoss"] - D0["LogLoss"],
      CITL_Abs_Change = abs(x["CITL"]) - abs(D0["CITL"]),
      Slope_Deviation_Change = abs(x["Calibration_Slope"] - 1) -
        abs(D0["Calibration_Slope"] - 1)
    )
  }))
  
  rownames(out) <- NULL
  out
}






# ============================================================
# MODULE 11: CLINICAL UTILITY AND NET BENEFIT
# ============================================================

# Calculate decision-curve net benefit across thresholds
net_benefit_curve <- function(Y, pred, thresholds = decision_thresholds) {
  stopifnot(
    length(Y) == length(pred),
    all(Y %in% c(0, 1)),
    all(pred >= 0 &
          pred <= 1),
    all(thresholds > 0 & thresholds < 1)
  )
  
  n <- length(Y)
  prevalence <- mean(Y)
  
  out <- do.call(rbind, lapply(thresholds, function(pt) {
    positive <- pred >= pt
    TP <- sum(positive & Y == 1)
    FP <- sum(positive & Y == 0)
    
    data.frame(
      Threshold = pt,
      NetBenefit = TP / n - FP / n * pt / (1 - pt),
      TreatAll = prevalence - (1 - prevalence) * pt / (1 - pt),
      TreatNone = 0
    )
  }))
  
  rownames(out) <- NULL
  out
}

# Summarize clinically relevant net-benefit thresholds
clinical_summary <- function(curve) {
  stopifnot(is.data.frame(curve), all(
    c("Threshold", "NetBenefit", "TreatAll", "TreatNone") %in% names(curve)
  ))
  
  nb20 <- curve$NetBenefit[which.min(abs(curve$Threshold - 0.20))]
  nb30 <- curve$NetBenefit[which.min(abs(curve$Threshold - 0.30))]
  use_mean <- curve$Threshold >= 0.10 & curve$Threshold <= 0.40
  
  c(
    NB_20 = nb20,
    NB_30 = nb30,
    MeanNB_10_40 = mean(curve$NetBenefit[use_mean])
  )
}

# Evaluate clinical utility for one prediction set
evaluate_clinical_utility <- function(Y, pred, thresholds = decision_thresholds) {
  curve <- net_benefit_curve(Y, pred, thresholds)
  list(curve = curve, summary = clinical_summary(curve))
}






# ============================================================
# MODULE 12: CLEAN-DATA BENCHMARK AND WEIGHT STABILITY
# ============================================================

# Quantify Super Learner weight change relative to clean benchmark B1
weight_stability <- function(fit, reference_fit, active_tol = 1e-8) {
  learners <- reference_fit$libraryNames
  stopifnot(identical(fit$libraryNames, learners))
  
  w <- fit$coef
  w_ref <- reference_fit$coef
  names(w) <- names(w_ref) <- learners
  dominant <- learners[which.max(w)]
  dominant_ref <- learners[which.max(w_ref)]
  
  data.frame(
    Weight_TV = 0.5 * sum(abs(w - w_ref)),
    Dominant_Learner = dominant,
    B1_Dominant_Learner = dominant_ref,
    Dominant_Transfer = as.integer(dominant == dominant_ref),
    Max_Weight = max(w),
    Active_Learners = sum(w > active_tol),
    row.names = NULL
  )
}

# Fit and evaluate clean complete-data benchmark
run_B1 <- function(development_data,
                   deployment_data,
                   validRows,
                   seed) {
  stopifnot(sum(is.na(development_data[predictor_vars])) == 0, sum(is.na(deployment_data[predictor_vars])) == 0)
  
  fit <- fit_superlearner(development_data, validRows = validRows, seed = seed)
  dev <- evaluate_development(fit, development_data$Diabetes)
  
  dep_oracle <- evaluate_deployment_oracle(fit, deployment_data, development_oracle = dev$oracle$oracle)
  
  dep_metrics <- evaluate_prediction_set(deployment_data$Diabetes,
                                         dep_oracle$sl_pred,
                                         dep_oracle$library_pred)
  
  clinical <- evaluate_clinical_utility(deployment_data$Diabetes, dep_oracle$sl_pred)
  
  summary <- data.frame(
    Development_AUC = dev$metrics["SuperLearner", "AUC"],
    Development_Brier = dev$metrics["SuperLearner", "Brier"],
    Development_LogLoss = dev$metrics["SuperLearner", "LogLoss"],
    Development_Oracle = dev$oracle$oracle,
    Development_Oracle_Gap = dev$oracle$oracle_gap,
    Deployment_AUC = dep_metrics["SuperLearner", "AUC"],
    Deployment_Brier = dep_metrics["SuperLearner", "Brier"],
    Deployment_LogLoss = dep_metrics["SuperLearner", "LogLoss"],
    Deployment_Oracle = dep_oracle$oracle,
    Deployment_Oracle_Gap = dep_oracle$oracle_gap,
    Oracle_Transfer = dep_oracle$oracle_transfer,
    NB_20 = clinical$summary["NB_20"],
    NB_30 = clinical$summary["NB_30"],
    MeanNB_10_40 = clinical$summary["MeanNB_10_40"],
    row.names = NULL
  )
  
  list(
    fit = fit,
    development = dev,
    deployment = list(metrics = dep_metrics, oracle = dep_oracle),
    clinical = clinical,
    summary = summary
  )
}







# ============================================================
# MODULE 13: NRMSE IMPUTATION DIAGNOSTICS
# ============================================================

# Calculate variable-specific and overall NRMSE on masked cells only
calculate_nrmse <- function(truth, incomplete, imputed, vars = missing_vars) {
  stopifnot(
    identical(dim(truth), dim(incomplete)),
    identical(dim(truth), dim(imputed)),
    identical(names(truth), names(incomplete)),
    identical(names(truth), names(imputed)),
    sum(is.na(truth[vars])) == 0,
    sum(is.na(imputed[vars])) == 0
  )
  
  results <- lapply(vars, function(v) {
    miss <- is.na(incomplete[[v]])
    n_miss <- sum(miss)
    
    if (n_miss == 0)
      return(data.frame(
        Variable = v,
        Missing_Cells = 0,
        RMSE = NA,
        Truth_SD = NA,
        NRMSE = NA
      ))
    
    truth_values <- truth[[v]][miss]
    imputed_values <- imputed[[v]][miss]
    truth_sd <- sd(truth_values)
    rmse <- sqrt(mean((imputed_values - truth_values)^2))
    nrmse <- if (is.finite(truth_sd) &&
                 truth_sd > 0)
      rmse / truth_sd
    else
      NA
    
    data.frame(
      Variable = v,
      Missing_Cells = n_miss,
      RMSE = rmse,
      Truth_SD = truth_sd,
      NRMSE = nrmse
    )
  })
  
  variable_results <- do.call(rbind, results)
  rownames(variable_results) <- NULL
  
  standardized_error <- unlist(lapply(vars, function(v) {
    miss <- is.na(incomplete[[v]])
    if (!any(miss))
      return(numeric(0))
    
    truth_values <- truth[[v]][miss]
    truth_sd <- sd(truth_values)
    if (!is.finite(truth_sd) || truth_sd <= 0)
      return(numeric(0))
    
    ((imputed[[v]][miss] - truth_values) / truth_sd)^2
  }))
  
  overall <- if (length(standardized_error) > 0)
    sqrt(mean(standardized_error))
  else
    NA_real_
  
  list(
    variable = variable_results,
    overall = overall,
    total_masked = sum(variable_results$Missing_Cells)
  )
}

# V2 (FIX 2): describe imputed values against plausible_bounds, per variable.
# NRMSE alone cannot show WHY an error is large; this table shows whether the
# imputed values were physically possible at all.
imputation_plausibility <- function(incomplete, imputed, scenario, vars = missing_vars) {
  out <- do.call(rbind, lapply(vars, function(v) {
    miss <- is.na(incomplete[[v]])
    x <- imputed[[v]][miss]
    b <- plausible_bounds[[v]]
    data.frame(
      Scenario = scenario,
      Variable = v,
      Imputed_Cells = length(x),
      NonFinite = sum(!is.finite(x)),
      Below_Bound = sum(is.finite(x) & x < b[1]),
      Above_Bound = sum(is.finite(x) & x > b[2]),
      Min_Imputed = if (length(x)) suppressWarnings(min(x)) else NA_real_,
      Max_Imputed = if (length(x)) suppressWarnings(max(x)) else NA_real_,
      Lower_Bound = b[1],
      Upper_Bound = b[2],
      row.names = NULL
    )
  }))
  out$Implausible <- out$NonFinite + out$Below_Bound + out$Above_Bound
  out
}





# ============================================================
# MODULE 14: SINGLE-CONDITION SIMULATION ENGINE
# ============================================================

# Convert metric matrix to analysis-ready data frame
format_metrics <- function(metrics, scenario) {
  data.frame(
    Scenario = scenario,
    Model = rownames(metrics),
    metrics,
    row.names = NULL,
    check.names = FALSE
  )
}

# Run one contamination × missingness × imputation condition
run_condition <- function(contamination,
                          missing_rate,
                          method,
                          contaminated_dev,
                          contaminated_dep,
                          mar_dev,
                          mar_dep,
                          validRows,
                          B1_fit,
                          seed) {
  stopifnot(
    contamination %in% contam_levels,
    method %in% imputation_methods,
    any(abs(missing_rates - missing_rate) < 1e-12),
    length(seed) == 1
  )
  
  m_label <- paste0("M", as.integer(round(missing_rate * 100)))
  stopifnot(
    m_label %in% names(mar_dev[[contamination]]),
    m_label %in% names(mar_dep[[contamination]]),
    "M50" %in% names(mar_dep[[contamination]])
  )
  
  # Complete truth immediately before MAR and corresponding incomplete datasets
  dev_truth <- contaminated_dev[[contamination]]
  dev_incomplete <- mar_dev[[contamination]][[m_label]]
  dep_truth <- contaminated_dep[[contamination]]
  dep_D0 <- dep_truth
  dep_D1 <- mar_dep[[contamination]][[m_label]]
  dep_D2 <- mar_dep[[contamination]][["M50"]]
  
  stopifnot(
    identical(dev_truth$Diabetes, dev_incomplete$Diabetes),
    identical(dep_truth$Diabetes, dep_D1$Diabetes),
    identical(dep_truth$Diabetes, dep_D2$Diabetes)
  )
  
  # Development imputation and Super Learner fitting
  dev_imp <- impute_development(dev_incomplete, method = method, seed = seed + 1)
  fit <- fit_superlearner(dev_imp$data, validRows = validRows, seed = seed + 2)
  dev_eval <- evaluate_development(fit, dev_imp$data$Diabetes)
  
  # Deployment imputation; D0 bypasses imputation
  dep_imp <- impute_deployment(dev_incomplete,
                               dep_D0,
                               dep_D1,
                               dep_D2,
                               method = method,
                               seed = seed + 3)
  
  # Fixed-model deployment evaluation
  dep_oracle <- lapply(c("D0", "D1", "D2"), function(d)
    evaluate_deployment_oracle(fit, dep_imp[[d]], development_oracle = dev_eval$oracle$oracle))
  names(dep_oracle) <- c("D0", "D1", "D2")
  
  dep_metrics <- lapply(c("D0", "D1", "D2"), function(d)
    evaluate_prediction_set(
      dep_imp[[d]]$Diabetes,
      dep_oracle[[d]]$sl_pred,
      dep_oracle[[d]]$library_pred
    ))
  names(dep_metrics) <- c("D0", "D1", "D2")
  
  # Clinical utility
  clinical <- lapply(c("D0", "D1", "D2"), function(d)
    evaluate_clinical_utility(dep_imp[[d]]$Diabetes, dep_oracle[[d]]$sl_pred))
  names(clinical) <- c("D0", "D1", "D2")
  
  # Imputation accuracy on masked cells only
  nrmse <- list(
    Development = calculate_nrmse(dev_truth, dev_incomplete, dev_imp$data),
    D1 = calculate_nrmse(dep_truth, dep_D1, dep_imp$D1),
    D2 = calculate_nrmse(dep_truth, dep_D2, dep_imp$D2)
  )

  # V2: plausibility of the imputed values themselves (FIX 2)
  plausibility <- rbind(
    imputation_plausibility(dev_incomplete, dev_imp$data, "Development"),
    imputation_plausibility(dep_D1, dep_imp$D1, "D1"),
    imputation_plausibility(dep_D2, dep_imp$D2, "D2")
  )
  
  # Analysis-ready metric tables
  development_metrics <- format_metrics(dev_eval$metrics, "Development")
  deployment_metrics <- do.call(rbind, lapply(names(dep_metrics), function(d)
    format_metrics(dep_metrics[[d]], d)))
  rownames(deployment_metrics) <- NULL
  
  oracle <- rbind(
    data.frame(
      Scenario = "Development",
      Oracle = dev_eval$oracle$oracle,
      SL_LogLoss = dev_eval$oracle$sl_logloss,
      Oracle_LogLoss = dev_eval$oracle$oracle_logloss,
      Oracle_Gap = dev_eval$oracle$oracle_gap,
      Oracle_Transfer = NA_integer_
    ),
    do.call(rbind, lapply(names(dep_oracle), function(d) {
      x <- dep_oracle[[d]]
      data.frame(
        Scenario = d,
        Oracle = x$oracle,
        SL_LogLoss = x$sl_logloss,
        Oracle_LogLoss = x$oracle_logloss,
        Oracle_Gap = x$oracle_gap,
        Oracle_Transfer = x$oracle_transfer
      )
    }))
  )
  rownames(oracle) <- NULL
  
  clinical_summary <- do.call(rbind, lapply(names(clinical), function(d)
    data.frame(
      Scenario = d,
      t(clinical[[d]]$summary),
      row.names = NULL
    )))
  
  clinical_curve <- do.call(rbind, lapply(names(clinical), function(d) {
    x <- clinical[[d]]$curve
    data.frame(Scenario = d, x, row.names = NULL)
  }))
  
  nrmse_summary <- do.call(rbind, lapply(names(nrmse), function(d)
    data.frame(
      Scenario = d,
      Overall_NRMSE = nrmse[[d]]$overall,
      Masked_Cells = nrmse[[d]]$total_masked
    )))
  
  nrmse_variable <- do.call(rbind, lapply(names(nrmse), function(d) {
    x <- nrmse[[d]]$variable
    data.frame(Scenario = d, x, row.names = NULL)
  }))
  
  weights <- data.frame(
    Learner = fit$libraryNames,
    Weight = as.numeric(fit$coef),
    row.names = NULL
  )
  
  list(
    condition = data.frame(
      Contamination = contamination,
      MissingRate = missing_rate,
      MissingLabel = m_label,
      Method = method
    ),
    development_metrics = development_metrics,
    deployment_metrics = deployment_metrics,
    oracle = oracle,
    deployment_loss = deployment_loss(dep_metrics),
    clinical_summary = clinical_summary,
    clinical_curve = clinical_curve,
    weights = weights,
    weight_stability = weight_stability(fit, B1_fit),
    nrmse_summary = nrmse_summary,
    nrmse_variable = nrmse_variable,
    plausibility = plausibility,
    diagnostics = list(
      development = dev_imp[setdiff(names(dev_imp), "data")],
      deployment = dep_imp$diagnostics
    )
  )
}






# ============================================================
# MODULE 15: FACTORIAL CONDITION GRID AND VALIDATION
# ============================================================

# Validate full or reduced simulation condition grids
validate_condition_grid <- function(grid) {
  required <- c(
    "Condition",
    "ConditionKey",
    "Contamination",
    "MissingRate",
    "MissingLabel",
    "Method"
  )
  
  stopifnot(
    is.data.frame(grid),
    nrow(grid) > 0,
    all(required %in% names(grid)),
    is.numeric(grid$Condition),
    all(is.finite(grid$Condition)),
    all(grid$Condition > 0),
    all(grid$Condition == as.integer(grid$Condition)),
    !anyDuplicated(grid$Condition),
    !anyDuplicated(grid$ConditionKey),
    all(grid$Contamination %in% contam_levels),
    all(grid$Method %in% imputation_methods)
  )
  
  valid_rates <- vapply(grid$MissingRate, function(x)
    any(abs(x - missing_rates) < 1e-12), logical(1))
  stopifnot(all(valid_rates))
  
  expected_label <- paste0("M", as.integer(round(grid$MissingRate * 100)))
  expected_key <- paste(grid$Contamination, expected_label, grid$Method, sep = "_")
  
  stopifnot(
    identical(as.character(grid$MissingLabel), expected_label),
    identical(as.character(grid$ConditionKey), expected_key)
  )
  
  invisible(TRUE)
}

# Construct deterministic contamination × missingness × method grid.
# V2: the original six methods keep Condition numbers 1-144 exactly as in V1
# (so their seeds, data and results are unchanged); methods added later
# (EMPCA) are numbered after them. `methods` selects a subset to run, e.g.
# build_condition_grid(c("IRMI", "EMPCA")) for the V2 rerun.
build_condition_grid <- function(methods = imputation_methods) {
  stopifnot(all(methods %in% imputation_methods))

  block <- function(method_set) do.call(rbind, lapply(contam_levels, function(o)
    do.call(
      rbind, lapply(missing_rates, function(r)
        data.frame(
          Contamination = o,
          MissingRate = r,
          MissingLabel = paste0("M", as.integer(round(r * 100))),
          Method = method_set,
          stringsAsFactors = FALSE
        ))
    )))

  added_methods <- setdiff(imputation_methods, original_methods)
  grid <- block(original_methods)
  grid$Condition <- seq_len(nrow(grid))

  for (m in added_methods) {
    extra <- block(m)
    extra$Condition <- max(grid$Condition) + seq_len(nrow(extra))
    grid <- rbind(grid, extra)
  }

  grid <- grid[grid$Method %in% methods, , drop = FALSE]
  rownames(grid) <- NULL
  grid$ConditionKey <- paste(grid$Contamination, grid$MissingLabel, grid$Method, sep = "_")
  
  grid <- grid[, c(
    "Condition",
    "ConditionKey",
    "Contamination",
    "MissingRate",
    "MissingLabel",
    "Method"
  )]
  
  validate_condition_grid(grid)
  grid
}






# ============================================================
# MODULE 16: SAFE CONDITION EXECUTION AND RETRY
# ============================================================

# Run one condition safely; retry failures with exactly the same seed
run_condition_safe <- function(...,
                               seed,
                               max_retries = 1,
                               condition_fun = run_condition) {
  stopifnot(
    is.function(condition_fun),
    length(seed) == 1,
    length(max_retries) == 1,
    max_retries >= 0,
    max_retries == as.integer(max_retries)
  )
  
  logs <- vector("list", max_retries + 1)
  
  for (attempt in seq_len(max_retries + 1)) {
    set.seed(seed)
    warnings <- character(0)
    error_message <- NA_character_
    start_time <- proc.time()[["elapsed"]]
    
    result <- tryCatch(
      withCallingHandlers(
        condition_fun(..., seed = seed),
        warning = function(w) {
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) {
        error_message <<- conditionMessage(e)
        NULL
      }
    )
    
    runtime <- proc.time()[["elapsed"]] - start_time
    success <- is.na(error_message)
    
    logs[[attempt]] <- data.frame(
      Attempt = attempt,
      Seed = seed,
      Success = success,
      Runtime_Seconds = runtime,
      Warnings = if (length(warnings))
        paste(unique(warnings), collapse = " | ")
      else
        NA_character_,
      Error = error_message,
      stringsAsFactors = FALSE
    )
    
    if (success)
      return(list(
        success = TRUE,
        result = result,
        log = do.call(rbind, logs[seq_len(attempt)])
      ))
  }
  
  list(success = FALSE,
       result = NULL,
       log = do.call(rbind, logs))
}






# ============================================================
# MODULE 17: CONDITION STORAGE AND AGGREGATION
# ============================================================

# Safely combine a list of data frames
bind_results <- function(x) {
  x <- Filter(function(z)
    is.data.frame(z) && nrow(z) > 0, x)
  if (!length(x))
    return(data.frame())
  out <- do.call(rbind, x)
  rownames(out) <- NULL
  out
}

# Proportion of patients whose contamination variables were altered
contamination_rate <- function(clean, contaminated, vars = contam_vars) {
  stopifnot(nrow(clean) == nrow(contaminated),
            all(vars %in% names(clean)),
            all(vars %in% names(contaminated)))
  changed <- as.matrix(clean[vars]) != as.matrix(contaminated[vars])
  mean(rowSums(changed) > 0)
}

# Construct one-row metadata record for a simulation condition
condition_metadata <- function(rep_id,
                               rep_seed,
                               condition_row,
                               condition_seed,
                               clean_dev,
                               clean_dep,
                               contaminated_dev,
                               contaminated_dep,
                               dev_incomplete,
                               dep_D0,
                               dep_D1,
                               dep_D2) {
  stopifnot(nrow(condition_row) == 1)
  
  eligible_rate <- function(x)
    mean(is.na(as.matrix(x[missing_vars])))
  overall_rate <- function(x)
    mean(is.na(as.matrix(x[predictor_vars])))
  
  data.frame(
    Rep = rep_id,
    RepSeed = rep_seed,
    Condition = condition_row$Condition,
    ConditionSeed = condition_seed,
    ConditionKey = condition_row$ConditionKey,
    Contamination = condition_row$Contamination,
    MissingRate = condition_row$MissingRate,
    MissingLabel = condition_row$MissingLabel,
    Method = condition_row$Method,
    DevelopmentN = nrow(clean_dev),
    DeploymentN = nrow(clean_dep),
    DevelopmentContaminationRate = contamination_rate(clean_dev, contaminated_dev),
    DeploymentContaminationRate = contamination_rate(clean_dep, contaminated_dep),
    TargetMissing_Development = condition_row$MissingRate,
    TargetMissing_D0 = 0,
    TargetMissing_D1 = condition_row$MissingRate,
    TargetMissing_D2 = 0.50,
    RealizedEligible_Development = eligible_rate(dev_incomplete),
    RealizedEligible_D0 = eligible_rate(dep_D0),
    RealizedEligible_D1 = eligible_rate(dep_D1),
    RealizedEligible_D2 = eligible_rate(dep_D2),
    RealizedOverall_Development = overall_rate(dev_incomplete),
    RealizedOverall_D0 = overall_rate(dep_D0),
    RealizedOverall_D1 = overall_rate(dep_D1),
    RealizedOverall_D2 = overall_rate(dep_D2),
    stringsAsFactors = FALSE
  )
}

# Variable-level missingness diagnostics for Development, D0, D1 and D2
missingness_diagnostics <- function(dev_incomplete,
                                    dep_D0,
                                    dep_D1,
                                    dep_D2,
                                    missing_rate) {
  datasets <- list(
    Development = dev_incomplete,
    D0 = dep_D0,
    D1 = dep_D1,
    D2 = dep_D2
  )
  targets <- c(
    Development = missing_rate,
    D0 = 0,
    D1 = missing_rate,
    D2 = 0.50
  )
  
  out <- do.call(rbind, lapply(names(datasets), function(s) {
    dat <- datasets[[s]]
    do.call(rbind, lapply(missing_vars, function(v)
      data.frame(
        Scenario = s,
        Variable = v,
        N = nrow(dat),
        MissingCells = sum(is.na(dat[[v]])),
        MissingRate = mean(is.na(dat[[v]])),
        TargetRate = targets[s],
        row.names = NULL
      )))
  }))
  
  rownames(out) <- NULL
  out
}

# Convert method-specific nested diagnostics to long format
diagnostics_long <- function(x) {
  empty <- data.frame(
    Diagnostic = character(),
    Value = character(),
    ValueType = character(),
    stringsAsFactors = FALSE
  )
  
  flatten <- function(obj, prefix = "") {
    if (is.null(obj) || length(obj) == 0)
      return(empty)
    
    if (is.list(obj) && !is.data.frame(obj)) {
      nms <- names(obj)
      if (is.null(nms))
        nms <- as.character(seq_along(obj))
      
      return(bind_results(lapply(seq_along(obj), function(i) {
        name <- if (nzchar(prefix))
          paste(prefix, nms[i], sep = ".")
        else
          nms[i]
        flatten(obj[[i]], name)
      })))
    }
    
    values <- as.vector(obj)
    if (!length(values))
      return(empty)
    nms <- names(obj)
    if (is.null(nms) ||
        any(!nzchar(nms)))
      nms <- as.character(seq_along(values))
    
    data.frame(
      Diagnostic = if (nzchar(prefix))
        paste(prefix, nms, sep = ".")
      else
        nms,
      Value = as.character(values),
      ValueType = class(obj)[1],
      stringsAsFactors = FALSE
    )
  }
  
  flatten(x)
}

# Attach condition metadata to every row of an output table
add_condition_meta <- function(x, meta) {
  if (!is.data.frame(x) || nrow(x) == 0)
    return(x)
  stopifnot(is.data.frame(meta), nrow(meta) == 1)
  out <- cbind(meta[rep(1, nrow(x)), , drop = FALSE], x)
  rownames(out) <- NULL
  out
}

# Convert one successful condition result to storage-ready tables
prepare_condition_output <- function(result, meta, missingness) {
  stopifnot(is.list(result), is.data.frame(meta), nrow(meta) == 1)
  
  diag_long <- diagnostics_long(result$diagnostics)
  
  list(
    ConditionMetadata = meta,
    DevelopmentMetrics = add_condition_meta(result$development_metrics, meta),
    DeploymentMetrics = add_condition_meta(result$deployment_metrics, meta),
    Oracle = add_condition_meta(result$oracle, meta),
    DeploymentLoss = add_condition_meta(result$deployment_loss, meta),
    ClinicalSummary = add_condition_meta(result$clinical_summary, meta),
    ClinicalCurve = add_condition_meta(result$clinical_curve, meta),
    Weights = add_condition_meta(result$weights, meta),
    WeightStability = add_condition_meta(result$weight_stability, meta),
    NRMSESummary = add_condition_meta(result$nrmse_summary, meta),
    NRMSEVariable = add_condition_meta(result$nrmse_variable, meta),
    ImputationPlausibility = add_condition_meta(result$plausibility, meta),
    MissingnessDiagnostics = add_condition_meta(missingness, meta),
    Diagnostics = add_condition_meta(diag_long, meta)
  )
}

# Aggregate prepared outputs across simulation conditions
aggregate_conditions <- function(prepared_results) {
  stopifnot(is.list(prepared_results), length(prepared_results) > 0)
  
  table_names <- unique(unlist(lapply(prepared_results, names)))
  out <- lapply(table_names, function(nm)
    bind_results(lapply(prepared_results, function(x)
      x[[nm]])))
  names(out) <- table_names
  
  out
}





# ============================================================
# MODULE 18: CONFIGURATION SIGNATURE AND CHECKPOINTS
# ============================================================

backend_version <- "MI6_Local_v2.0.0"

# Capture all settings capable of changing simulation results
simulation_config <- function(grid) {
  packages <- c(
    "synthpop",
    "NNS",
    "VIM",
    "missForest",
    "missMDA",
    "CoImp",
    "SuperLearner",
    "pROC",
    "glmnet",
    "earth",
    "ranger",
    "xgboost",
    "kernlab"
  )
  
  list(
    BackendVersion = backend_version,
    RVersion = R.version.string,
    PackageVersions = setNames(sapply(packages, function(x)
      as.character(utils::packageVersion(x))), packages),
    SampleSize = sample_size,
    DevelopmentFraction = development_fraction,
    CVFolds = cv_folds,
    MasterSeed = master_seed,
    MissingRates = missing_rates,
    ContaminationLevels = contam_levels,
    ImputationMethods = imputation_methods,
    SLLibrary = sl_library,
    DecisionThresholds = decision_thresholds,
    ProbabilityEpsilon = prob_eps,
    PredictorVariables = predictor_vars,
    MissingVariables = missing_vars,
    ContaminationVariables = contam_vars,
    MARDrivers = mar_drivers,
    MARBeta = log(2),
    ContaminationSettings = list(
      Gross5 = 0.05,
      Gross10 = 0.10,
      DisguisedZero = 0.05,
      GrossMultiplier = c(3, 5)
    ),
    ImputationSettings = list(
      Median = list(
        Development = "ObservedDevelopmentMedian",
        Deployment = "IncompleteDevelopmentObservedMedian"
      ),
      NNS = list(
        maxiter = 10, tol = 0.01, n.best = 1, ncores = 1,
        initialization = "Median",
        predictors = "AllOtherPredictors"
      ),
      HotDeck = list(
        DevelopmentEngine = "VIM::hotdeck",
        OrderingVariables = c("Age", "Pregnancies"),
        DeploymentDonors = "DevelopmentOnly",
        DeploymentSelection = "NearestSortedEligibleDonor"),
      missForest = list(ntree = 100, maxiter = 10, verbose = TRUE),
      IRMI = list(maxit = 10, mode = irmi_mode, trace = FALSE,
                  FallbackRule = "AnyGrossValueBeyondObservedRange",
                  GrossRangeMultiple = gross_range_multiple),
      EMPCA = empca_settings,
      PlausibleBounds = plausible_bounds,
      FailureTolerantMethods = failure_tolerant_methods,
      NPCoImp = list(Psi = seq(0.05, 0.45, 0.05),
        smoothing = "beta", high = TRUE, K = 7,
        method = "gower"),
      DeploymentBatch = list(
        DevelopmentSource = "IncompleteDevelopment",
        OutcomeBlind = TRUE,
        M50Reuse = TRUE )),
    SLSettings = list(
      Method = "method.NNloglik",
      CVFolds = cv_folds,
      RangerThreads = 1,
      XGBObjective = "binary:logistic",
      XGBThreads = 1,
      XGBRounds = 1000,
      XGBDepth = 4,
      XGBLearningRate = 0.1,
      XGBMinChildWeight = 10,
      XGBEvalMetric = "logloss"
    ),
    OracleSettings = list(
      Loss = "ClippedLogLoss",
      Epsilon = prob_eps,
      DevelopmentSource = "OutOfFoldZ",
      DeploymentSource = "FixedModelPredictions"
    ),
    Grid = grid
  )
}

# Generate deterministic configuration signature
config_signature <- function(config) {
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(config, file, version = 3)
  unname(tools::md5sum(file))
}

# Save RDS atomically
save_rds_atomic <- function(object, path) {
  dir.create(dirname(path),
             recursive = TRUE,
             showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(basename(path), "_"),
                  tmpdir = dirname(path))
  saveRDS(object, tmp, version = 3)
  
  backup <- paste0(path, ".bak")
  if (file.exists(backup))
    unlink(backup)
  
  if (file.exists(path) && !file.rename(path, backup))
    stop("Could not create checkpoint backup: ", path)
  
  if (!file.rename(tmp, path)) {
    if (file.exists(backup))
      file.rename(backup, path)
    stop("Atomic checkpoint save failed: ", path)
  }
  
  if (file.exists(backup))
    unlink(backup)
  invisible(path)
}

# Create a new replication checkpoint
new_replication_checkpoint <- function(rep_id, rep_seed, signature) {
  list(
    Rep = rep_id,
    RepSeed = rep_seed,
    ConfigSignature = signature,
    Status = "in_progress",
    SuccessfulConditions = list(),
    ConditionLogs = list(),
    PermanentFailures = character(0),
    Updated = Sys.time()
  )
}

# Record one condition execution
record_condition <- function(checkpoint,
                             condition_key,
                             safe_result,
                             prepared_result = NULL) {
  stopifnot(
    is.list(checkpoint),
    is.character(condition_key),
    length(condition_key) == 1,
    is.list(safe_result)
  )
  
  old_logs <- checkpoint$ConditionLogs[[condition_key]]
  checkpoint$ConditionLogs[[condition_key]] <- c(old_logs, list(safe_result$log))
  
  if (isTRUE(safe_result$success)) {
    if (is.null(prepared_result))
      stop("Successful condition requires prepared output.")
    
    checkpoint$SuccessfulConditions[[condition_key]] <- prepared_result
    checkpoint$PermanentFailures <- setdiff(checkpoint$PermanentFailures, condition_key)
  } else {
    checkpoint$PermanentFailures <- union(checkpoint$PermanentFailures, condition_key)
  }
  
  checkpoint$Updated <- Sys.time()
  checkpoint
}

# Save replication checkpoint
save_replication_checkpoint <- function(checkpoint, checkpoint_dir = "checkpoints") {
  path <- file.path(checkpoint_dir,
                    sprintf("rep_%03d_checkpoint.rds", checkpoint$Rep))
  save_rds_atomic(checkpoint, path)
}

# Load replication checkpoint and verify configuration
load_replication_checkpoint <- function(rep_id,
                                        expected_signature,
                                        checkpoint_dir = "checkpoints") {
  path <- file.path(checkpoint_dir, sprintf("rep_%03d_checkpoint.rds", rep_id))
  
  if (!file.exists(path))
    return(NULL)
  
  checkpoint <- readRDS(path)
  
  if (!identical(checkpoint$ConfigSignature, expected_signature))
    stop("Checkpoint configuration does not match the current simulation configuration.")
  
  checkpoint
}

# V2: method named in a condition key such as "O2_M45_EMPCA"
key_method <- function(keys) sub("^.*_", "", keys)

# V2: TRUE when every failure belongs to a failure-tolerant method
only_tolerated_failures <- function(failed_keys) {
  all(key_method(failed_keys) %in% failure_tolerant_methods)
}

# Finalize only when every expected condition succeeded, or failed for a
# failure-tolerant method (V2: EMPCA). Tolerated failures are kept as results.
finalize_replication <- function(checkpoint,
                                 grid,
                                 aggregated_results,
                                 completed_dir = "completed") {
  expected <- as.character(grid$ConditionKey)
  successful <- names(checkpoint$SuccessfulConditions)
  failed <- checkpoint$PermanentFailures

  if (length(failed) > 0 && !only_tolerated_failures(failed))
    stop("Replication cannot be finalized while permanent failures remain.")

  if (!setequal(union(successful, failed), expected) ||
      length(intersect(successful, failed)) > 0)
    stop("Replication cannot be finalized: not all conditions are complete.")
  
  completed <- list(
    Rep = checkpoint$Rep,
    RepSeed = checkpoint$RepSeed,
    ConfigSignature = checkpoint$ConfigSignature,
    Status = "complete",
    CompletedConditions = length(successful),
    ToleratedFailures = length(failed),
    Results = aggregated_results,
    ConditionLogs = checkpoint$ConditionLogs,
    Completed = Sys.time()
  )
  
  path <- file.path(completed_dir,
                    sprintf("rep_%03d_completed.rds", checkpoint$Rep))
  save_rds_atomic(completed, path)
  invisible(path)
}






# ============================================================
# MODULE 19: FULL REPLICATION CONTROLLER
# ============================================================

# Prepare clean-data benchmark for permanent storage
prepare_B1_output <- function(B1, rep_id, rep_seed) {
  dev_metrics <- format_metrics(B1$development$metrics, "Development")
  dep_metrics <- format_metrics(B1$deployment$metrics, "Deployment")
  
  oracle <- rbind(
    data.frame(
      Scenario = "Development",
      Oracle = B1$development$oracle$oracle,
      SL_LogLoss = B1$development$oracle$sl_logloss,
      Oracle_LogLoss = B1$development$oracle$oracle_logloss,
      Oracle_Gap = B1$development$oracle$oracle_gap,
      Oracle_Transfer = NA_integer_
    ),
    data.frame(
      Scenario = "Deployment",
      Oracle = B1$deployment$oracle$oracle,
      SL_LogLoss = B1$deployment$oracle$sl_logloss,
      Oracle_LogLoss = B1$deployment$oracle$oracle_logloss,
      Oracle_Gap = B1$deployment$oracle$oracle_gap,
      Oracle_Transfer = B1$deployment$oracle$oracle_transfer
    )
  )
  
  clinical_summary <- data.frame(Scenario = "Deployment",
                                 t(B1$clinical$summary),
                                 row.names = NULL)
  clinical_curve <- data.frame(Scenario = "Deployment",
                               B1$clinical$curve,
                               row.names = NULL)
  weights <- data.frame(
    Learner = B1$fit$libraryNames,
    Weight = as.numeric(B1$fit$coef),
    row.names = NULL
  )
  
  add_rep <- function(x) {
    x <- cbind(Rep = rep_id, RepSeed = rep_seed, x)
    rownames(x) <- NULL
    x
  }
  
  list(
    B1Summary = add_rep(B1$summary),
    B1DevelopmentMetrics = add_rep(dev_metrics),
    B1DeploymentMetrics = add_rep(dep_metrics),
    B1Oracle = add_rep(oracle),
    B1ClinicalSummary = add_rep(clinical_summary),
    B1ClinicalCurve = add_rep(clinical_curve),
    B1Weights = add_rep(weights)
  )
}

# Run one complete Monte Carlo replication
run_replication <- function(rep_id,
                            grid = build_condition_grid(),
                            checkpoint_dir = "checkpoints",
                            completed_dir = "completed",
                            resume = TRUE,
                            retry_failed = FALSE,
                            max_new_conditions = Inf,
                            progress = TRUE) {
  validate_condition_grid(grid)
  
  stopifnot(
    length(rep_id) == 1,
    rep_id >= 1,
    rep_id == as.integer(rep_id),
    is.logical(resume),
    length(resume) == 1,
    is.logical(retry_failed),
    length(retry_failed) == 1,
    is.numeric(max_new_conditions),
    length(max_new_conditions) == 1,
    max_new_conditions > 0
  )
  
  config <- simulation_config(grid)
  signature <- config_signature(config)
  rep_seed <- master_seed + rep_id * 100000
  
  checkpoint_path <- file.path(checkpoint_dir, sprintf("rep_%03d_checkpoint.rds", rep_id))
  completed_path <- file.path(completed_dir, sprintf("rep_%03d_completed.rds", rep_id))
  
  # Return completed replication without recomputation
  if (file.exists(completed_path)) {
    completed <- readRDS(completed_path)
    
    if (!identical(completed$ConfigSignature, signature))
      stop("Completed replication configuration does not match current configuration.")
    
    if (progress)
      message("Replication ", rep_id, " already complete.")
    return(completed)
  }
  
  if (!resume && file.exists(checkpoint_path))
    stop("Checkpoint already exists. Set resume = TRUE or remove it explicitly.")
  
  # ----------------------------------------------------------
  # Stage 1: synthetic complete dataset
  # ----------------------------------------------------------
  
  if (progress)
    message("Replication ", rep_id, " | Stage 1: synthetic data")
  synthetic <- generate_synthetic(pima_source, sample_size = sample_size, seed = rep_seed + 1)
  
  # ----------------------------------------------------------
  # Stage 2: fixed stratified split
  # ----------------------------------------------------------
  
  if (progress)
    message("Replication ", rep_id, " | Stage 2: data split")
  split <- split_data(synthetic, p = development_fraction, seed = rep_seed + 2)
  
  clean_dev <- split$development
  clean_dep <- split$deployment
  
  # ----------------------------------------------------------
  # Stage 3: contamination
  # ----------------------------------------------------------
  
  if (progress)
    message("Replication ", rep_id, " | Stage 3: contamination")
  contaminated_dev <- create_contamination(clean_dev, seed = rep_seed + 3)
  contaminated_dep <- create_contamination(clean_dep, seed = rep_seed + 4)
  
  # ----------------------------------------------------------
  # Stage 4: nested MAR missingness
  # ----------------------------------------------------------
  
  if (progress)
    message("Replication ", rep_id, " | Stage 4: MAR missingness")
  mar_dev <- generate_all_mar(contaminated_dev, base_seed = rep_seed + 5)
  mar_dep <- generate_all_mar(contaminated_dep, base_seed = rep_seed + 6)
  
  # ----------------------------------------------------------
  # Stage 5: common Super Learner folds
  # ----------------------------------------------------------
  
  if (progress)
    message("Replication ", rep_id, " | Stage 5: CV folds")
  validRows <- make_sl_folds(clean_dev$Diabetes, seed = rep_seed + 7, V = cv_folds)
  
  # ----------------------------------------------------------
  # Stage 6: clean-data benchmark B1
  # ----------------------------------------------------------
  
  if (progress)
    message("Replication ", rep_id, " | Stage 6: B1 benchmark")
  B1 <- run_B1(clean_dev,
               clean_dep,
               validRows = validRows,
               seed = rep_seed + 8)
  
  B1_output <- prepare_B1_output(B1, rep_id, rep_seed)
  
  # ----------------------------------------------------------
  # Stage 7: initialize or resume checkpoint
  # ----------------------------------------------------------
  
  checkpoint <- if (resume)
    load_replication_checkpoint(rep_id, signature, checkpoint_dir)
  else
    NULL
  
  if (is.null(checkpoint))
    checkpoint <- new_replication_checkpoint(rep_id, rep_seed, signature)
  
  successful_keys <- names(checkpoint$SuccessfulConditions)
  failed_keys <- checkpoint$PermanentFailures
  
  pending <- grid[!grid$ConditionKey %in% successful_keys, , drop = FALSE]
  
  if (!retry_failed && length(failed_keys))
    pending <- pending[!pending$ConditionKey %in% failed_keys, , drop = FALSE]
  
  if (is.finite(max_new_conditions))
    pending <- head(pending, as.integer(max_new_conditions))
  
  if (progress)
    message(
      "Replication ",
      rep_id,
      " | Stage 7: ",
      length(successful_keys),
      "/",
      nrow(grid),
      " complete; ",
      nrow(pending),
      " pending"
    )
  
  # ----------------------------------------------------------
  # Stage 8: run pending conditions
  # ----------------------------------------------------------
  
  for (i in seq_len(nrow(pending))) {
    row <- pending[i, , drop = FALSE]
    condition_seed <- rep_seed + 1000 + row$Condition * 20
    
    if (progress)
      message(
        "Replication ",
        rep_id,
        " | Condition ",
        row$Condition,
        "/",
        nrow(grid),
        " | ",
        row$ConditionKey
      )
    
    safe <- run_condition_safe(
      contamination = row$Contamination,
      missing_rate = row$MissingRate,
      method = row$Method,
      contaminated_dev = contaminated_dev,
      contaminated_dep = contaminated_dep,
      mar_dev = mar_dev,
      mar_dep = mar_dep,
      validRows = validRows,
      B1_fit = B1$fit,
      seed = condition_seed,
      max_retries = 1
    )
    
    prepared <- NULL
    
    if (safe$success) {
      o <- row$Contamination
      m <- row$MissingLabel
      
      meta <- condition_metadata(
        rep_id = rep_id,
        rep_seed = rep_seed,
        condition_row = row,
        condition_seed = condition_seed,
        clean_dev = clean_dev,
        clean_dep = clean_dep,
        contaminated_dev = contaminated_dev[[o]],
        contaminated_dep = contaminated_dep[[o]],
        dev_incomplete = mar_dev[[o]][[m]],
        dep_D0 = contaminated_dep[[o]],
        dep_D1 = mar_dep[[o]][[m]],
        dep_D2 = mar_dep[[o]][["M50"]]
      )
      
      miss_diag <- missingness_diagnostics(
        mar_dev[[o]][[m]],
        contaminated_dep[[o]],
        mar_dep[[o]][[m]],
        mar_dep[[o]][["M50"]],
        missing_rate = row$MissingRate
      )
      
      prepared <- prepare_condition_output(safe$result, meta, miss_diag)
    }
    
    checkpoint <- record_condition(checkpoint, row$ConditionKey, safe, prepared)
    
    save_replication_checkpoint(checkpoint, checkpoint_dir)
    
    if (progress && !safe$success)
      message("Replication ",
              rep_id,
              " | Permanent failure: ",
              row$ConditionKey)
  }
  
  # ----------------------------------------------------------
  # Stage 9: determine completion status
  # ----------------------------------------------------------
  
  successful_keys <- names(checkpoint$SuccessfulConditions)
  expected_keys <- as.character(grid$ConditionKey)
  failed_keys <- checkpoint$PermanentFailures

  # V2: a replication is complete when every condition either succeeded or
  # failed for a failure-tolerant method (EMPCA)
  complete <- setequal(union(successful_keys, failed_keys), expected_keys) &&
    only_tolerated_failures(failed_keys)
  
  if (!complete) {
    if (progress)
      message(
        "Replication ",
        rep_id,
        " incomplete: ",
        length(successful_keys),
        "/",
        nrow(grid),
        " successful; ",
        length(checkpoint$PermanentFailures),
        " permanent failures."
      )
    
    return(
      list(
        Rep = rep_id,
        RepSeed = rep_seed,
        ConfigSignature = signature,
        Status = "in_progress",
        ExpectedConditions = nrow(grid),
        SuccessfulConditions = length(successful_keys),
        PermanentFailures = checkpoint$PermanentFailures,
        CheckpointPath = checkpoint_path
      )
    )
  }
  
  # ----------------------------------------------------------
  # Stage 10: aggregate and finalize replication
  # ----------------------------------------------------------
  
  ordered_results <- checkpoint$SuccessfulConditions[intersect(expected_keys, successful_keys)]
  aggregated <- aggregate_conditions(ordered_results)
  aggregated[names(B1_output)] <- B1_output

  # V2: one row per tolerated failure, with its last error message
  aggregated$MethodFailures <- bind_results(lapply(failed_keys, function(k) {
    row <- grid[grid$ConditionKey == k, , drop = FALSE]
    logs <- checkpoint$ConditionLogs[[k]]
    last <- logs[[length(logs)]]
    data.frame(
      Rep = rep_id,
      RepSeed = rep_seed,
      Condition = row$Condition,
      ConditionKey = k,
      Contamination = row$Contamination,
      MissingRate = row$MissingRate,
      MissingLabel = row$MissingLabel,
      Method = row$Method,
      Attempts = nrow(last),
      Error = last$Error[nrow(last)],
      stringsAsFactors = FALSE
    )
  }))

  aggregated$ReplicationSummary <- data.frame(
    Rep = rep_id,
    RepSeed = rep_seed,
    ExpectedConditions = nrow(grid),
    SuccessfulConditions = length(successful_keys),
    PermanentFailures = 0,
    ToleratedFailures = length(failed_keys),
    DevelopmentN = nrow(clean_dev),
    DeploymentN = nrow(clean_dep),
    stringsAsFactors = FALSE
  )
  
  checkpoint$Status <- "complete"
  checkpoint$Updated <- Sys.time()
  
  finalize_replication(checkpoint, grid, aggregated, completed_dir = completed_dir)
  
  if (file.exists(checkpoint_path))
    unlink(checkpoint_path)
  
  completed <- readRDS(completed_path)
  
  if (progress)
    message(
      "Replication ",
      rep_id,
      " complete: ",
      length(successful_keys),
      "/",
      nrow(grid),
      " conditions."
    )
  
  completed
}





# ============================================================
# MODULE 20: PARALLEL MULTI-REPLICATION RUNNER
# ============================================================

run_simulation_parallel <- function(
    rep_ids = seq_len(n_replications),
    grid = build_condition_grid(),
    checkpoint_dir = "checkpoints",
    completed_dir = "completed",
    resume = TRUE,
    retry_failed = FALSE,
    rep_workers = 10L,
    progress = TRUE,
    combine = TRUE,
    combined_path = NULL,
    run_audit = TRUE,
    audit_path = NULL,
    backend_file = "BKEND_V1.2.0.R") {
  
  validate_condition_grid(grid)
  
  stopifnot(
    length(rep_ids) > 0,
    all(rep_ids >= 1),
    all(rep_ids == as.integer(rep_ids)),
    !anyDuplicated(rep_ids)
  )
  
  rep_workers <- as.integer(rep_workers)
  
  if (length(rep_workers) != 1L || is.na(rep_workers) || rep_workers < 1L)
    stop("rep_workers must be a positive integer.")
  
  rep_workers <- min(rep_workers, length(rep_ids))
  
  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(completed_dir, recursive = TRUE, showWarnings = FALSE)
  
  start_all <- Sys.time()
  
  if (progress) {
    message("============================================================")
    message("PROJECT MI6 PARALLEL SIMULATION")
    message("Platform: ", .Platform$OS.type)
    message("Replications: ", length(rep_ids))
    message("Parallel replication workers: ", rep_workers)
    message("Conditions per replication: ", nrow(grid))
    message("Total conditions: ", length(rep_ids) * nrow(grid))
    message("============================================================")
  }
  
  
  # ----------------------------------------------------------
  # Worker function
  # ----------------------------------------------------------
  
  run_one_rep <- function(r) {
    
    start_time <- Sys.time()
    
    if (progress) {
      message("")
      message("============================================================")
      message("STARTING REPLICATION ", r, " | PID = ", Sys.getpid())
      message("============================================================")
    }
    
    result <- tryCatch(
      run_replication(
        rep_id = r,
        grid = grid,
        checkpoint_dir = checkpoint_dir,
        completed_dir = completed_dir,
        resume = resume,
        retry_failed = retry_failed,
        progress = progress
      ),
      error = function(e) {
        list(Rep = r, Status = "error", Error = conditionMessage(e))
      }
    )
    
    runtime <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
    
    if (progress) {
      message("============================================================")
      message("FINISHED REPLICATION ", r, " | PID = ", Sys.getpid(),
              " | Status = ", result$Status,
              " | Runtime = ", round(runtime, 2), " minutes")
      message("============================================================")
    }
    
    list(
      Rep = r,
      Result = result,
      RuntimeMinutes = runtime,
      PID = Sys.getpid()
    )
  }
  
  
  # ----------------------------------------------------------
  # Parallel execution
  # PSOCK is used on both Windows and Linux/HPC
  # ----------------------------------------------------------
  
  if (!file.exists(backend_file))
    stop("Backend file not found: ", backend_file)
  
  project_dir <- getwd()
  
  if (progress) {
    message("")
    message("Creating ", rep_workers, " parallel workers...")
  }
  
  cl <- parallel::makeCluster(
    rep_workers,
    outfile = ""
  )
  
  cluster_open <- TRUE
  
  on.exit({
    if (exists("cluster_open", inherits = FALSE) && isTRUE(cluster_open))
      try(parallel::stopCluster(cl), silent = TRUE)
  }, add = TRUE)
  
  # ----------------------------------------------------------
  # Initialize every worker
  # ----------------------------------------------------------
  
  parallel::clusterExport(
    cl,
    varlist = c("project_dir", "backend_file"),
    envir = environment()
  )
  
  worker_setup <- parallel::clusterEvalQ(cl, {
    
    setwd(project_dir)
    
    source(backend_file)
    
    list(
      PID = Sys.getpid(),
      Host = Sys.info()[["nodename"]],
      WorkingDirectory = getwd()
    )
  })
  
  if (progress) {
    message("Workers initialized successfully.")
    
    for (i in seq_along(worker_setup)) {
      message(
        "Worker ", i,
        " | PID = ", worker_setup[[i]]$PID,
        " | Host = ", worker_setup[[i]]$Host
      )
    }
  }
  
  # ----------------------------------------------------------
  # Export simulation settings
  # ----------------------------------------------------------
  
  parallel::clusterExport(
    cl,
    varlist = c(
      "grid",
      "checkpoint_dir",
      "completed_dir",
      "resume",
      "retry_failed",
      "progress"
    ),
    envir = environment()
  )
  
  # ----------------------------------------------------------
  # Run replications with load balancing
  # ----------------------------------------------------------
  
  results <- parallel::parLapplyLB(
    cl,
    rep_ids,
    function(r) {
      
      start_time <- Sys.time()
      pid <- Sys.getpid()
      
      if (progress) {
        message("")
        message("============================================================")
        message("STARTING REPLICATION ", r, " | PID = ", pid)
        message("============================================================")
      }
      
      result <- tryCatch(
        
        run_replication(
          rep_id = r,
          grid = grid,
          checkpoint_dir = checkpoint_dir,
          completed_dir = completed_dir,
          resume = resume,
          retry_failed = retry_failed,
          progress = progress
        ),
        
        error = function(e) {
          list(
            Rep = r,
            Status = "error",
            Error = conditionMessage(e)
          )
        }
      )
      
      runtime <- as.numeric(
        difftime(Sys.time(), start_time, units = "mins")
      )
      
      if (progress) {
        message("============================================================")
        message(
          "FINISHED REPLICATION ", r,
          " | PID = ", pid,
          " | Status = ", result$Status,
          " | Runtime = ", round(runtime, 2), " minutes"
        )
        message("============================================================")
      }
      
      list(
        Rep = r,
        Result = result,
        RuntimeMinutes = runtime,
        PID = pid,
        WorkerError = NA_character_
      )
    }
  )
  
  parallel::stopCluster(cl)
  cluster_open <- FALSE
  
  names(results) <- as.character(rep_ids)
  
  
  # ----------------------------------------------------------
  # Status table
  # ----------------------------------------------------------
  
  status <- do.call(rbind, lapply(results, function(z) {
    
    x <- z$Result
    
    if (is.null(x) || identical(x$Status, "error")) {
      return(data.frame(
        Rep = z$Rep,
        Status = "error",
        ExpectedConditions = nrow(grid),
        SuccessfulConditions = NA_integer_,
        PermanentFailures = NA_integer_,
        RuntimeMinutes = z$RuntimeMinutes,
        PID = z$PID,
        Error = if (!is.null(x$Error)) x$Error else "Unknown worker error",
        stringsAsFactors = FALSE
      ))
    }
    
    data.frame(
      Rep = z$Rep,
      Status = x$Status,
      ExpectedConditions = if (!is.null(x$CompletedConditions)) nrow(grid) else x$ExpectedConditions,
      SuccessfulConditions = if (!is.null(x$CompletedConditions)) x$CompletedConditions else x$SuccessfulConditions,
      PermanentFailures = if (!is.null(x$PermanentFailures)) length(x$PermanentFailures) else 0L,
      RuntimeMinutes = z$RuntimeMinutes,
      PID = z$PID,
      Error = NA_character_,
      stringsAsFactors = FALSE
    )
  }))
  
  rownames(status) <- NULL
  all_complete <- all(status$Status == "complete")
  
  if (progress) {
    message("")
    message("============================================================")
    message("PARALLEL REPLICATION STATUS")
    message("Complete: ", sum(status$Status == "complete"), "/", nrow(status))
    message("Incomplete/Error: ", sum(status$Status != "complete"))
    message("============================================================")
    print(status)
  }
  
  
  # ----------------------------------------------------------
  # Combine completed replications
  # ----------------------------------------------------------
  
  combined_results <- NULL
  final_audit <- NULL
  
  if (all_complete && combine) {
    
    if (progress) {
      message("")
      message("============================================================")
      message("COMBINING ", length(rep_ids), " COMPLETED REPLICATIONS")
      message("============================================================")
    }
    
    combined_results <- combine_completed_replications(
      rep_ids = rep_ids,
      grid = grid,
      completed_dir = completed_dir
    )
    
    if (!is.null(combined_path)) {
      save_combined_simulation(combined_results, combined_path)
      
      if (progress)
        message("Combined results saved: ", combined_path)
    }
    
    
    # --------------------------------------------------------
    # Final structural audit
    # --------------------------------------------------------
    
    if (run_audit) {
      
      if (progress) {
        message("")
        message("============================================================")
        message("RUNNING FINAL STRUCTURAL AUDIT")
        message("============================================================")
      }
      
      final_audit <- audit_simulation_results(combined_results)
      
      if (!is.null(audit_path)) {
        saveRDS(final_audit, audit_path)
        
        if (progress)
          message("Final audit saved: ", audit_path)
      }
      
      if (progress)
        print(final_audit$Checks)
      
      if (!final_audit$Overall_Pass)
        stop("Final simulation audit failed.")
    }
    
  } else if (!all_complete && combine) {
    
    message("")
    message("Results were not combined because one or more replications are incomplete.")
    message("Resolve failed/incomplete replications and rerun with resume = TRUE.")
  }
  
  
  # ----------------------------------------------------------
  # Final runtime summary
  # ----------------------------------------------------------
  
  end_all <- Sys.time()
  elapsed_minutes <- as.numeric(difftime(end_all, start_all, units = "mins"))
  
  if (progress) {
    message("")
    message("============================================================")
    message("PROJECT MI6 PARALLEL RUN FINISHED")
    message("Replications: ", length(rep_ids))
    message("Workers: ", rep_workers)
    message("Complete replications: ", sum(status$Status == "complete"))
    message("Total wall-clock time: ", round(elapsed_minutes, 2), " minutes")
    message("Combined: ", !is.null(combined_results))
    
    if (!is.null(final_audit))
      message("Final audit passed: ", final_audit$Overall_Pass)
    
    message("============================================================")
  }
  
  list(
    results = results,
    status = status,
    all_complete = all_complete,
    rep_workers = rep_workers,
    combined_results = combined_results,
    final_audit = final_audit,
    elapsed_minutes = elapsed_minutes
  )
}


# ------------------------------------------------------------
# Combine completed replication files
# ------------------------------------------------------------

combine_completed_replications <- function(
    rep_ids,
    grid = build_condition_grid(),
    completed_dir = "completed") {
  
  validate_condition_grid(grid)
  
  config <- simulation_config(grid)
  signature <- config_signature(config)
  
  completed <- lapply(rep_ids, function(r) {
    
    path <- file.path(
      completed_dir,
      sprintf("rep_%03d_completed.rds", r)
    )
    
    if (!file.exists(path))
      stop("Completed replication file not found: ", path)
    
    x <- readRDS(path)
    
    if (!identical(x$Status, "complete"))
      stop("Replication ", r, " is not marked complete.")
    
    if (!identical(x$ConfigSignature, signature))
      stop("Replication ", r, " has an incompatible configuration signature.")
    
    tolerated <- if (is.null(x$ToleratedFailures)) 0 else x$ToleratedFailures
    if (x$CompletedConditions + tolerated != nrow(grid))
      stop("Replication ", r, " has an incorrect number of completed conditions.")
    
    x
  })
  
  table_names <- unique(unlist(
    lapply(completed, function(x) names(x$Results))
  ))
  
  combined <- lapply(table_names, function(nm)
    bind_results(
      lapply(completed, function(x) x$Results[[nm]])
    ))
  
  names(combined) <- table_names
  
  combined$SimulationSummary <- data.frame(
    Replications = length(rep_ids),
    ExpectedConditionsPerRep = nrow(grid),
    ExpectedTotalConditions = length(rep_ids) * nrow(grid),
    SuccessfulTotalConditions = sum(
      vapply(
        completed,
        function(x) x$CompletedConditions,
        numeric(1)
      )
    ),
    PermanentFailures = 0L,
    ToleratedFailures = sum(vapply(completed, function(x)
      if (is.null(x$ToleratedFailures)) 0 else as.numeric(x$ToleratedFailures),
      numeric(1))),
    ConfigSignature = signature,
    BackendVersion = backend_version,
    stringsAsFactors = FALSE
  )

  combined
}


# ------------------------------------------------------------
# Save final combined simulation
# ------------------------------------------------------------

save_combined_simulation <- function(
    results,
    path = "simulation_results.rds") {
  
  stopifnot(
    is.list(results),
    "SimulationSummary" %in% names(results)
  )
  
  summary <- results$SimulationSummary
  
  tolerated <- if (is.null(summary$ToleratedFailures)) 0 else summary$ToleratedFailures
  stopifnot(
    summary$ExpectedTotalConditions ==
      summary$SuccessfulTotalConditions + tolerated,
    summary$PermanentFailures == 0
  )
  
  save_rds_atomic(results, path)
  
  invisible(path)
}








# ============================================================
# MODULE 21: FINAL STRUCTURAL AUDIT
# ============================================================

audit_simulation_results <- function(results) {
  required <- c(
    "ConditionMetadata",
    "DevelopmentMetrics",
    "DeploymentMetrics",
    "Oracle",
    "DeploymentLoss",
    "ClinicalSummary",
    "ClinicalCurve",
    "Weights",
    "WeightStability",
    "NRMSESummary",
    "NRMSEVariable",
    "ImputationPlausibility",
    "MissingnessDiagnostics",
    "B1Summary",
    "B1DevelopmentMetrics",
    "B1DeploymentMetrics",
    "B1Oracle",
    "B1ClinicalSummary",
    "B1ClinicalCurve",
    "B1Weights",
    "ReplicationSummary",
    "SimulationSummary"
  )
  
  stopifnot(is.list(results),
            all(required %in% names(results)),
            nrow(results$SimulationSummary) == 1)
  
  sim <- results$SimulationSummary[1, ]
  n_rep <- sim$Replications
  n_cond <- sim$ExpectedConditionsPerRep
  # V2: row counts follow the conditions that succeeded; tolerated EMPCA
  # failures produce no result rows (they are in MethodFailures instead)
  tolerated <- if (is.null(sim$ToleratedFailures)) 0 else sim$ToleratedFailures
  total_cond <- sim$SuccessfulTotalConditions
  failures <- if (is.null(results$MethodFailures)) data.frame() else results$MethodFailures
  
  # ----------------------------------------------------------
  # Exact expected output dimensions
  # ----------------------------------------------------------
  
  expected <- c(
    ConditionMetadata = total_cond,
    DevelopmentMetrics = total_cond * 8,
    DeploymentMetrics = total_cond * 24,
    Oracle = total_cond * 4,
    DeploymentLoss = total_cond * 2,
    ClinicalSummary = total_cond * 3,
    ClinicalCurve = total_cond * 27,
    Weights = total_cond * 7,
    WeightStability = total_cond,
    NRMSESummary = total_cond * 3,
    NRMSEVariable = total_cond * 15,
    ImputationPlausibility = total_cond * 15,
    MissingnessDiagnostics = total_cond * 20,
    B1Summary = n_rep,
    B1DevelopmentMetrics = n_rep * 8,
    B1DeploymentMetrics = n_rep * 8,
    B1Oracle = n_rep * 2,
    B1ClinicalSummary = n_rep,
    B1ClinicalCurve = n_rep * 9,
    B1Weights = n_rep * 7,
    ReplicationSummary = n_rep
  )
  
  actual <- sapply(names(expected), function(x)
    nrow(results[[x]]))
  row_audit <- data.frame(
    Table = names(expected),
    Expected = as.numeric(expected),
    Actual = as.numeric(actual),
    Valid = as.numeric(expected) == as.numeric(actual),
    row.names = NULL
  )
  
  # ----------------------------------------------------------
  # Condition completeness and uniqueness
  # ----------------------------------------------------------
  
  meta <- results$ConditionMetadata
  condition_counts <- aggregate(ConditionKey ~ Rep, meta, function(x)
    length(unique(x)))
  names(condition_counts)[2] <- "Conditions"

  # V2: add each replication's tolerated failures to its successful count
  failure_counts <- if (nrow(failures)) table(failures$Rep) else integer(0)
  condition_counts$ToleratedFailures <- as.integer(
    ifelse(as.character(condition_counts$Rep) %in% names(failure_counts),
           failure_counts[as.character(condition_counts$Rep)], 0))

  # V2: successful + failed keys must give the same full set in every rep
  same_condition_sets <- {
    keys_all <- rbind(meta[c("Rep", "ConditionKey")],
                      if (nrow(failures)) failures[c("Rep", "ConditionKey")] else NULL)
    sets <- split(as.character(keys_all$ConditionKey), keys_all$Rep)
    all(vapply(sets, function(x)
      setequal(x, sets[[1]]), logical(1)))
  }

  only_tolerant_failed <- !nrow(failures) ||
    all(failures$Method %in% failure_tolerant_methods)
  
  unique_metadata <- !anyDuplicated(meta[c("Rep", "ConditionKey")])
  unique_dev <- !anyDuplicated(results$DevelopmentMetrics[c("Rep", "ConditionKey", "Scenario", "Model")])
  unique_dep <- !anyDuplicated(results$DeploymentMetrics[c("Rep", "ConditionKey", "Scenario", "Model")])
  unique_weights <- !anyDuplicated(results$Weights[c("Rep", "ConditionKey", "Learner")])
  unique_curve <- !anyDuplicated(results$ClinicalCurve[c("Rep", "ConditionKey", "Scenario", "Threshold")])
  
  # ----------------------------------------------------------
  # Super Learner weight validation
  # ----------------------------------------------------------
  
  condition_weights <- aggregate(Weight ~ Rep + ConditionKey, results$Weights, sum)
  b1_weights <- aggregate(Weight ~ Rep, results$B1Weights, sum)
  
  condition_weights_valid <- all(abs(condition_weights$Weight - 1) < 1e-8)
  b1_weights_valid <- all(abs(b1_weights$Weight - 1) < 1e-8)
  
  # ----------------------------------------------------------
  # D0 and completion validation
  # ----------------------------------------------------------
  
  d0_complete <- all(meta$RealizedEligible_D0 == 0 &
                       meta$RealizedOverall_D0 == 0)
  
  rs <- results$ReplicationSummary
  rs_tol <- if (is.null(rs$ToleratedFailures)) 0 else rs$ToleratedFailures
  replication_complete <- all(
    rs$SuccessfulConditions + rs_tol == n_cond &
      rs$PermanentFailures == 0
  )

  simulation_complete <- sim$SuccessfulTotalConditions + tolerated ==
    n_rep * n_cond &&
    sim$PermanentFailures == 0 &&
    nrow(failures) == tolerated
  
  # ----------------------------------------------------------
  # M50 identity check: D1 and D2 must be identical
  # ----------------------------------------------------------
  
  m50 <- results$DeploymentMetrics[abs(results$DeploymentMetrics$MissingRate - 0.50) < 1e-12 &
                                     results$DeploymentMetrics$Scenario %in% c("D1", "D2"), ]
  
  m50_applicable <- nrow(m50) > 0
  
  m50_identical <- if (!m50_applicable) {
    NA
  } else {
    metric_vars <- c("AUC",
                     "Brier",
                     "Scaled_Brier",
                     "CITL",
                     "Calibration_Slope",
                     "LogLoss")
    keys <- c("Rep", "ConditionKey", "Model")
    
    d1 <- m50[m50$Scenario == "D1", c(keys, metric_vars)]
    d2 <- m50[m50$Scenario == "D2", c(keys, metric_vars)]
    paired <- merge(d1, d2, by = keys, suffixes = c(".D1", ".D2"))
    
    nrow(paired) == nrow(d1) && nrow(d1) == nrow(d2) &&
      all(vapply(metric_vars, function(v)
        isTRUE(
          all.equal(
            paired[[paste0(v, ".D1")]],
            paired[[paste0(v, ".D2")]],
            tolerance = 1e-12,
            check.attributes = FALSE
          )
        ), logical(1)))
  }
  
  # ----------------------------------------------------------
  # Final audit checks
  # ----------------------------------------------------------
  
  checks <- data.frame(
    Check = c(
      "All output row counts exact",
      "Expected conditions present in every replication",
      "Same condition set across replications",
      "Condition metadata unique",
      "Development metric rows unique",
      "Deployment metric rows unique",
      "Weight rows unique",
      "Clinical curve rows unique",
      "Condition weights sum to one",
      "B1 weights sum to one",
      "D0 contains no induced missingness",
      "All replications complete",
      "Simulation complete with no permanent failures",
      "M50 D1 equals D2 when applicable",
      "Only failure-tolerant methods (EMPCA) failed"
    ),
    Passed = c(
      all(row_audit$Valid),
      all(condition_counts$Conditions + condition_counts$ToleratedFailures == n_cond),
      same_condition_sets,
      unique_metadata,
      unique_dev,
      unique_dep,
      unique_weights,
      unique_curve,
      condition_weights_valid,
      b1_weights_valid,
      d0_complete,
      replication_complete,
      simulation_complete,
      if (m50_applicable)
        m50_identical
      else
        TRUE,
      only_tolerant_failed
    ),
    stringsAsFactors = FALSE
  )
  
  list(
    Simulation_Summary = sim,
    Row_Audit = row_audit,
    Condition_Counts = condition_counts,
    M50_Check_Applicable = m50_applicable,
    M50_D1_D2_Identical = m50_identical,
    Checks = checks,
    Overall_Pass = all(checks$Passed)
  )
}
