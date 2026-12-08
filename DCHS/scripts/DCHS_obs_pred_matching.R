# =============================================================================
# DCHS - Objective 1: match observed (ComBat-adjusted) and predicted
# methylation on samples and CpGs
#
# Inputs (data/, read-only):
#   DCHS_noob_qcd_crossReactiveProbesRemoved_combat_CP.Rdata  -> beta (ComBat chip/position, no protected variables)
#   DCHS_pred_meth.Rdata                                              -> pred_meth
#   DCHS_phenotype.Rdata                                              -> DCHS_pheno
#
#   beta:       data.frame, 814611 CpGs x 92 samples, colnames = Methylation_ID,
#               range 0.0029-0.9959 (bounded beta values), no duplicate IDs
#   pred_meth:  matrix, 123042 CpGs x 93 samples, colnames ALREADY Methylation_ID
#               -- the FID -> Methylation_ID linker step from the previous
#               version of this script is therefore already resolved for this
#               object. Do NOT repeat that merge; it would silently produce NAs
#               everywhere because there is no FID column left to map from.
#               range -1.2448 to 2.4601 (NOT bounded to 0-1 -- different scale
#               to observed; carried through explicitly in obj1_DCHS.R)
#   DCHS_pheno: 94 x 27, includes Methylation_ID, CT_harm, PCs, ancestry
#               proportions, cell proportions
#   Raw overlap: 91 common samples, 122166 common CpGs
#
# Output (results/, NOT data/ -- this is a derived analysis object, and
# data/ is read-only by protocol):
#   obj1_dchs_matched_obs_pred.rds   -- list(obs, pred, samples, cpgs, pheno_matched)
#   obj1_dchs_alignment_qc.csv       -- sample/CpG counts kept & dropped, both sides
#
# =============================================================================

data_dir    <- "/scratch/brhhay001/DCHS/data"
results_dir <- "/scratch/brhhay001/DCHS/results"
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

## ---- load (do not modify anything under data_dir) ----
load(file.path(data_dir, "DCHS_noob_qcd_crossReactiveProbesRemoved_combat_CP.Rdata"))  # -> beta
load(file.path(data_dir, "DCHS_pred_meth.Rdata"))                                               # -> pred_meth
load(file.path(data_dir, "DCHS_phenotype.Rdata"))                                               # -> DCHS_pheno

obs_meth  <- as.matrix(beta)
pred_meth <- as.matrix(pred_meth)
rm(beta); gc()

## ---- sample overlap (verified by ID, never by position) ----
common_samples <- intersect(colnames(obs_meth), colnames(pred_meth))
cat("Samples -- obs:", ncol(obs_meth), " pred:", ncol(pred_meth),
    " common:", length(common_samples),
    " | dropped from obs:", ncol(obs_meth) - length(common_samples),
    " dropped from pred:", ncol(pred_meth) - length(common_samples), "\n")

## ---- CpG overlap ----
common_cpgs <- intersect(rownames(obs_meth), rownames(pred_meth))
cat("CpGs -- obs:", nrow(obs_meth), " pred:", nrow(pred_meth),
    " common:", length(common_cpgs),
    " | dropped from obs:", nrow(obs_meth) - length(common_cpgs),
    " dropped from pred:", nrow(pred_meth) - length(common_cpgs), "\n")

## ---- subset to common set, matched order, verified explicitly ----
obs_meth_final  <- obs_meth[common_cpgs, common_samples]
pred_meth_final <- pred_meth[common_cpgs, common_samples]

stopifnot(
  "sample order mismatch after subsetting" = identical(colnames(obs_meth_final), colnames(pred_meth_final)),
  "CpG order mismatch after subsetting"    = identical(rownames(obs_meth_final), rownames(pred_meth_final))
)

## ---- phenotype coverage of the matched sample set (for reporting / later objectives) ----
pheno_matched <- DCHS_pheno[match(common_samples, DCHS_pheno$Methylation_ID), ]
cat("Phenotype rows matched to the", length(common_samples), "analytic samples:",
    sum(!is.na(pheno_matched$Methylation_ID)), "\n")
cat("CT_harm in matched sample set:\n")
print(table(pheno_matched$CT_harm, useNA = "ifany"))

## ---- save matched objects to results/ (never data/) ----
saveRDS(
  list(
    obs  = obs_meth_final,
    pred = pred_meth_final,
    samples = common_samples,
    cpgs    = common_cpgs,
    pheno_matched = pheno_matched
  ),
  file = file.path(results_dir, "obj1_dchs_matched_obs_pred.rds")
)

alignment_qc <- data.frame(
  what         = c("samples", "CpGs"),
  n_obs        = c(ncol(obs_meth),  nrow(obs_meth)),
  n_pred       = c(ncol(pred_meth), nrow(pred_meth)),
  n_common     = c(length(common_samples), length(common_cpgs)),
  dropped_obs  = c(ncol(obs_meth)  - length(common_samples), nrow(obs_meth)  - length(common_cpgs)),
  dropped_pred = c(ncol(pred_meth) - length(common_samples), nrow(pred_meth) - length(common_cpgs))
)
write.csv(alignment_qc, file.path(results_dir, "obj1_dchs_alignment_qc.csv"), row.names = FALSE)

rm(obs_meth, pred_meth); gc()

cat("\nDone. Matched object saved to:", file.path(results_dir, "obj1_dchs_matched_obs_pred.rds"), "\n")
cat("Analytic N -- samples:", length(common_samples), " | CpGs:", length(common_cpgs), "\n")

sessionInfo()
