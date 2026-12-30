# ============================================================
# PROJECT MI6: SIMULATION FRONTEND  (V2)
# ------------------------------------------------------------
# V2 runs ONLY the two methods that changed:
#   IRMI  - now with the plausibility fallback (see irmi_mode in the backend)
#   EMPCA - restored, with GCV component selection and failure logging
# The other four methods (Median, NNS, HotDeck, missForest, NPCoImp) keep the
# same condition numbers and seeds as V1, so their V1 results are reused by
# MERGE_V1_V2_RESULTS.R. No other result changes.
#
# To rerun the whole 7-method grid from scratch instead, set
#   run_methods <- imputation_methods
# ============================================================

rm(list = ls())
gc()

project_dir <- getwd()
setwd(project_dir)

# ------------------------------------------------------------
# Load backend
# ------------------------------------------------------------

backend_file <- "PARALLEL_BKEND_V2.R"
source(backend_file)

# ------------------------------------------------------------
# Simulation settings
# ------------------------------------------------------------

run_methods <- c("IRMI", "EMPCA")   # V2 rerun; see header
run_name <- "MI6 V2 IRMI-EMPCA"

simulation_grid <- build_condition_grid(run_methods)

# Use the SAME replication numbers as V1 (1:100), so that every replication
# regenerates the same synthetic, contaminated and masked data as before.
# Test first with 1:2, then run 1:100.
rep_ids <- 1:2

rep_workers <- 1L

resume <- TRUE
retry_failed <- TRUE
progress <- TRUE

# ------------------------------------------------------------
# Output directories (new folder: V1 checkpoints are not compatible)
# ------------------------------------------------------------

output_dir <- file.path("simulation_output", run_name)
checkpoint_dir <- file.path(output_dir, "checkpoints")
completed_dir <- file.path(output_dir, "completed")

combined_path <- file.path(output_dir, "MI6_V2_Combined_Results.rds")
audit_path <- file.path(output_dir, "MI6_V2_Final_Audit.rds")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Validate design before execution
# ------------------------------------------------------------

validate_condition_grid(simulation_grid)

cat("\n============================================================\n")
cat("PROJECT MI6 SIMULATION (V2)\n")
cat("============================================================\n")
cat("Backend version:", backend_version, "\n")
cat("Methods run:", paste(run_methods, collapse = ", "), "\n")
cat("IRMI mode:", irmi_mode, "\n")
cat("EM-PCA component selection:", empca_settings$method.cv, "\n")
cat("Replications:", length(rep_ids), "\n")
cat("Conditions per replication:", nrow(simulation_grid), "\n")
cat("Condition numbers:", min(simulation_grid$Condition), "to",
    max(simulation_grid$Condition), "\n")
cat("Total conditions:", length(rep_ids) * nrow(simulation_grid), "\n")
cat("Concurrent replications:", rep_workers, "\n")
cat("Output:", output_dir, "\n")
cat("============================================================\n\n")

# ------------------------------------------------------------
# Run parallel simulation
# ------------------------------------------------------------

simulation_run <- run_simulation_parallel(
  rep_ids = rep_ids,
  grid = simulation_grid,
  checkpoint_dir = checkpoint_dir,
  completed_dir = completed_dir,
  resume = resume,
  retry_failed = retry_failed,
  rep_workers = rep_workers,
  progress = progress,
  combine = TRUE,
  combined_path = combined_path,
  run_audit = TRUE,
  audit_path = audit_path,
  backend_file = backend_file
)

print(simulation_run$status)

if (!simulation_run$all_complete) {
  cat("\nSimulation is incomplete.\n")
  cat("Check failed replications and resume after resolving failures.\n")
  quit(save = "no")
}

combined_results <- simulation_run$combined_results
final_audit <- simulation_run$final_audit

stopifnot(
  !is.null(combined_results),
  !is.null(final_audit),
  final_audit$Overall_Pass
)

# ------------------------------------------------------------
# Completion summary, including the two V2 diagnostics
# ------------------------------------------------------------

cat("\n============================================================\n")
cat("PROJECT MI6 V2 SIMULATION COMPLETE\n")
cat("============================================================\n")
cat("Total successful conditions:",
    combined_results$SimulationSummary$SuccessfulTotalConditions, "\n")
cat("Tolerated EM-PCA failures:",
    combined_results$SimulationSummary$ToleratedFailures, "\n")

if (nrow(combined_results$MethodFailures)) {
  cat("\nEM-PCA failures by contamination and missingness:\n")
  print(table(combined_results$MethodFailures$Contamination,
              combined_results$MethodFailures$MissingLabel))
}

plaus <- combined_results$ImputationPlausibility
cat("\nImplausible imputed values by method (should be 0 for IRMI in V2):\n")
print(aggregate(Implausible ~ Method + Scenario, data = plaus, FUN = sum))

cat("Final audit:", final_audit$Overall_Pass, "\n")
cat("Wall-clock runtime:", round(simulation_run$elapsed_minutes, 2), "minutes\n")
cat("Results:", combined_path, "\n")
cat("Next step: run MERGE_V1_V2_RESULTS.R\n")
cat("============================================================\n")
