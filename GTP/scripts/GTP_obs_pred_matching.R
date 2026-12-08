# =============================================================================
# GTP - Objective 1: match observed (ComBat-adjusted) and predicted
# methylation on samples and CpGs
#
# Inputs (data/, read-only):
#   GTP_noob_qcd_crossReactiveProbesRemoved_combat_CP.Rdata -> beta
#       observed EPIC betas, QC-passed women, ComBat chip/position, no protected variables
#   GTP_USoc_pred_meth.RData -> pred_meth
#       genotype-predicted methylation, colnames = genotyping Sentrix ID, may contain
#       duplicate colnames; values are NOT bounded to 0-1
#   GTP_phenotype.Rdata      -> GTP_pheno
#       Methylation_ID, CT_harm, Age, cell proportions, PC1-5, ancestry proportions
#   GTP_IDs.csv              -> sid; EPIC_795; GWAS_withDuplicates
#       GWAS_withDuplicates holds the genotyping Sentrix ID after "*"; empty when the
#       woman was not genotyped
#
# Outputs (results/):
#   obj1_gtp_matched_obs_pred.rds -- list(obs, pred, samples, cpgs, pheno_matched)
#   obj1_gtp_alignment_qc.csv     -- counts at every matching step
# =============================================================================

library(data.table)

data_dir    <- "/scratch/brhhay001/GTP/data"
results_dir <- "/scratch/brhhay001/GTP/results"
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

load(file.path(data_dir, "GTP_noob_qcd_crossReactiveProbesRemoved_combat_CP.Rdata")) # -> beta
load(file.path(data_dir, "GTP_USoc_pred_meth.RData"))                                 # -> pred_meth
load(file.path(data_dir, "GTP_phenotype.Rdata"))                                      # -> GTP_pheno
linker <- fread(file.path(data_dir, "GTP_IDs.csv"), sep = ";")

obs_meth      <- as.matrix(beta)
pred_meth_raw <- as.matrix(pred_meth)
rm(beta, pred_meth); gc()

stopifnot(
  !anyDuplicated(colnames(obs_meth)),
  !anyDuplicated(GTP_pheno$Methylation_ID),
  !anyDuplicated(linker$EPIC_795)
)

## ---- samples: observed -> phenotype -> linker -> genotype ID -> predicted ----
n_obs_raw <- ncol(obs_meth)
obs_meth  <- obs_meth[, colnames(obs_meth) %in% GTP_pheno$Methylation_ID, drop = FALSE]
n_obs_pheno <- ncol(obs_meth)

linker[, geno_sentrix := sub(".*\\*", "", GWAS_withDuplicates)]
lk <- linker[EPIC_795 %in% colnames(obs_meth)]
n_in_linker <- nrow(lk)

n_no_geno <- sum(is.na(lk$geno_sentrix) | lk$geno_sentrix == "")
lk <- lk[!is.na(geno_sentrix) & geno_sentrix != ""]

n_dup_geno <- sum(duplicated(lk$geno_sentrix))
lk <- lk[!duplicated(geno_sentrix)]

pred_colname_counts <- table(colnames(pred_meth_raw))
ambiguous_geno <- names(pred_colname_counts)[pred_colname_counts > 1]
n_ambiguous <- sum(lk$geno_sentrix %in% ambiguous_geno)
lk <- lk[!geno_sentrix %in% ambiguous_geno]

n_not_in_pred <- sum(!lk$geno_sentrix %in% colnames(pred_meth_raw))
linker_final  <- lk[geno_sentrix %in% colnames(pred_meth_raw)]
common_samples <- linker_final$EPIC_795

cat("Observed samples (ComBat file):", n_obs_raw,
    "| with phenotype:", n_obs_pheno,
    "| in linker:", n_in_linker,
    "| no genotype ID:", n_no_geno,
    "| duplicate genotype ID:", n_dup_geno,
    "| genotype ID ambiguous in predicted matrix:", n_ambiguous,
    "| genotype ID not in predicted matrix:", n_not_in_pred,
    "| matched:", length(common_samples), "\n")
stopifnot(length(common_samples) > 0, !anyDuplicated(common_samples))

obs_matched  <- obs_meth[, common_samples, drop = FALSE]
pred_matched <- pred_meth_raw[, linker_final$geno_sentrix, drop = FALSE]
colnames(pred_matched) <- common_samples
stopifnot(identical(colnames(obs_matched), colnames(pred_matched)))

## ---- CpGs: complete in the matched observed data, present in predicted ----
complete_cpgs <- rowSums(is.na(obs_matched)) == 0
n_obs_cpgs <- nrow(obs_matched)
obs_matched <- obs_matched[complete_cpgs, , drop = FALSE]
common_cpgs <- intersect(rownames(obs_matched), rownames(pred_matched))
cat("CpGs -- observed:", n_obs_cpgs, "| complete in matched samples:", nrow(obs_matched),
    "| predicted:", nrow(pred_matched), "| common:", length(common_cpgs), "\n")

obs_meth_final  <- obs_matched[common_cpgs, , drop = FALSE]
pred_meth_final <- pred_matched[common_cpgs, , drop = FALSE]
stopifnot(
  identical(colnames(obs_meth_final), colnames(pred_meth_final)),
  identical(rownames(obs_meth_final), rownames(pred_meth_final))
)

## ---- phenotype for the matched samples ----
pheno_matched <- GTP_pheno[match(common_samples, GTP_pheno$Methylation_ID), ]
stopifnot(identical(pheno_matched$Methylation_ID, common_samples))
model_cols <- c("CT_harm", "Age", paste0("PC", 1:5), "CD8T", "CD4T", "NK", "Bcell", "Mono")
n_complete_cov <- sum(complete.cases(pheno_matched[, model_cols]))
cat("Matched samples with complete CT_harm and covariates:", n_complete_cov, "\n")
print(table(pheno_matched$CT_harm, useNA = "ifany"))

saveRDS(
  list(
    obs  = obs_meth_final,
    pred = pred_meth_final,
    samples = common_samples,
    cpgs    = common_cpgs,
    pheno_matched = pheno_matched
  ),
  file = file.path(results_dir, "obj1_gtp_matched_obs_pred.rds")
)

alignment_qc <- data.frame(
  what = c("observed samples (QC-passed, ComBat file)",
           "observed samples with phenotype",
           "observed samples in linker",
           "excluded: no genotype ID in linker",
           "excluded: duplicate genotype ID",
           "excluded: genotype ID ambiguous in predicted matrix",
           "excluded: genotype ID not in predicted matrix",
           "final matched samples",
           "matched samples with complete CT_harm and covariates",
           "observed CpGs (ComBat file)",
           "observed CpGs complete in matched samples",
           "predicted CpGs",
           "common CpGs (final)"),
  value = c(n_obs_raw, n_obs_pheno, n_in_linker, n_no_geno, n_dup_geno, n_ambiguous, n_not_in_pred,
            length(common_samples), n_complete_cov,
            n_obs_cpgs, nrow(obs_matched), nrow(pred_matched), length(common_cpgs))
)
write.csv(alignment_qc, file.path(results_dir, "obj1_gtp_alignment_qc.csv"), row.names = FALSE)
print(alignment_qc)

rm(obs_meth, pred_meth_raw, obs_matched, pred_matched); gc()
sessionInfo()
