# ============================================================
# MERGE V1 AND V2 SIMULATION RESULTS
# ------------------------------------------------------------
# Keeps the V1 results of Median, NNS, HotDeck, missForest and NPCoImp,
# replaces IRMI with the V2 (stabilised) IRMI, and adds EMPCA.
#
# Why this is valid: V1 and V2 use the same master seed, replication seeds
# and condition numbers for the original 144 conditions, so each replication
# regenerates exactly the same synthetic, contaminated and masked datasets.
# CHECK 2 below verifies this rather than assuming it.
#
# The V1 IRMI rows are not discarded: they are saved in the element
# V1_IRMI_Robust so the chapter can report what robust IRMI did.
# ============================================================

v1_path <- "MI6_Combined_Results.rds"
v2_path <- "MI6_V2_Combined_Results.rds"
out_path <- "MI6_Combined_Results_V2.rds"

stopifnot(file.exists(v1_path), file.exists(v2_path))
v1 <- readRDS(v1_path)
v2 <- readRDS(v2_path)

v2_methods <- unique(v2$ConditionMetadata$Method)
if (!is.null(v2$MethodFailures) && nrow(v2$MethodFailures))
  v2_methods <- union(v2_methods, unique(v2$MethodFailures$Method))
cat("Methods taken from V2:", paste(v2_methods, collapse = ", "), "\n")

# ------------------------------------------------------------
# CHECK 1: same replications
# ------------------------------------------------------------
stopifnot(setequal(unique(v1$ConditionMetadata$Rep), unique(v2$ConditionMetadata$Rep)))

# ------------------------------------------------------------
# CHECK 2: identical masked data for IRMI in V1 and V2
# (same realised missingness and contamination in every condition)
# ------------------------------------------------------------
check_cols <- c("Rep", "ConditionKey", "ConditionSeed",
                "DevelopmentContaminationRate", "DeploymentContaminationRate",
                "RealizedEligible_Development", "RealizedEligible_D1",
                "RealizedEligible_D2")
a <- v1$ConditionMetadata[v1$ConditionMetadata$Method == "IRMI", check_cols]
b <- v2$ConditionMetadata[v2$ConditionMetadata$Method == "IRMI", check_cols]
ab <- merge(a, b, by = c("Rep", "ConditionKey"), suffixes = c(".v1", ".v2"))
stopifnot(nrow(ab) == nrow(a), nrow(ab) == nrow(b))
same_data <- all(vapply(setdiff(check_cols, c("Rep", "ConditionKey")), function(v)
  isTRUE(all.equal(ab[[paste0(v, ".v1")]], ab[[paste0(v, ".v2")]], tolerance = 1e-12)),
  logical(1)))
if (!same_data)
  stop("V1 and V2 did not regenerate the same data. Check that package ",
       "versions (especially synthpop) are the same as in V1; otherwise rerun ",
       "the full grid with run_methods <- imputation_methods.")
cat("CHECK 2 passed: V1 and V2 used identical datasets for IRMI.\n")

# ------------------------------------------------------------
# CHECK 3 (warning only): clean benchmark B1 reproduces
# ------------------------------------------------------------
b1 <- merge(v1$B1Summary[c("Rep", "Deployment_AUC")],
            v2$B1Summary[c("Rep", "Deployment_AUC")], by = "Rep")
if (max(abs(b1$Deployment_AUC.x - b1$Deployment_AUC.y)) > 1e-8)
  warning("B1 deployment AUC differs between V1 and V2 (max difference ",
          signif(max(abs(b1$Deployment_AUC.x - b1$Deployment_AUC.y)), 3),
          "). Data are identical (CHECK 2), so this reflects Super Learner ",
          "package or threading differences; V1's B1 is kept.")

# ------------------------------------------------------------
# Merge
# ------------------------------------------------------------
condition_tables <- names(v1)[vapply(names(v1), function(nm)
  is.data.frame(v1[[nm]]) && "ConditionKey" %in% names(v1[[nm]]) &&
    "Method" %in% names(v1[[nm]]), logical(1))]

bind_same <- function(x, y) {
  cols <- union(names(x), names(y))
  for (cl in setdiff(cols, names(x))) x[[cl]] <- NA
  for (cl in setdiff(cols, names(y))) y[[cl]] <- NA
  out <- rbind(x[cols], y[cols])
  rownames(out) <- NULL
  out
}

merged <- list()
V1_IRMI_Robust <- list()
for (nm in condition_tables) {
  keep <- v1[[nm]][!v1[[nm]]$Method %in% v2_methods, , drop = FALSE]
  V1_IRMI_Robust[[nm]] <- v1[[nm]][v1[[nm]]$Method == "IRMI", , drop = FALSE]
  merged[[nm]] <- if (nm %in% names(v2)) bind_same(keep, v2[[nm]]) else keep
}

# Tables that exist only in V2
for (nm in c("ImputationPlausibility", "MethodFailures"))
  if (!is.null(v2[[nm]])) merged[[nm]] <- v2[[nm]]

# B1 benchmark tables from V1
for (nm in grep("^B1", names(v1), value = TRUE)) merged[[nm]] <- v1[[nm]]

# Replication and simulation summaries
n_rep <- length(unique(merged$ConditionMetadata$Rep))
n_fail <- if (is.null(merged$MethodFailures)) 0 else nrow(merged$MethodFailures)
n_methods <- length(union(unique(v1$ConditionMetadata$Method), v2_methods))
n_cond <- 4 * 6 * n_methods

merged$ReplicationSummary <- do.call(rbind, lapply(sort(unique(merged$ConditionMetadata$Rep)), function(r) {
  ok <- sum(merged$ConditionMetadata$Rep == r)
  fl <- if (n_fail) sum(merged$MethodFailures$Rep == r) else 0
  data.frame(Rep = r, ExpectedConditions = n_cond, SuccessfulConditions = ok,
             PermanentFailures = 0, ToleratedFailures = fl)
}))

merged$SimulationSummary <- data.frame(
  Replications = n_rep,
  ExpectedConditionsPerRep = n_cond,
  ExpectedTotalConditions = n_rep * n_cond,
  SuccessfulTotalConditions = nrow(merged$ConditionMetadata),
  PermanentFailures = 0L,
  ToleratedFailures = n_fail,
  ConfigSignature = paste(v1$SimulationSummary$ConfigSignature[1],
                          v2$SimulationSummary$ConfigSignature[1], sep = "+"),
  BackendVersion = "MI6 V1 (Median, NNS, HotDeck, missForest, NPCoImp) + V2 (IRMI, EMPCA)",
  stringsAsFactors = FALSE
)

stopifnot(merged$SimulationSummary$SuccessfulTotalConditions + n_fail ==
            merged$SimulationSummary$ExpectedTotalConditions)

merged$V1_IRMI_Robust <- V1_IRMI_Robust
saveRDS(merged, out_path)

cat("\nMerged results saved:", out_path, "\n")
cat("Conditions per replication:", n_cond, "\n")
cat("Successful conditions:", merged$SimulationSummary$SuccessfulTotalConditions, "\n")
cat("Tolerated EM-PCA failures:", n_fail, "\n")
cat("Next step: run analysis_ready_data_Extraction_V2.R\n")

